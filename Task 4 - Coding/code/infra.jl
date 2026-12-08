# Small utilities shared by the pipeline scripts: CSV reading and writing, SHA-256 file
# manifests, and the rule table from which every status file is written.

using SHA, Printf, Dates

# -----------------------------------------------------------------------------
# CSV (RFC 4180). Fields containing a comma, quote or newline are quoted, so text such as
# "[19, 20] ps" cannot shift the columns.
# -----------------------------------------------------------------------------

csvfield(x::AbstractString) =
    occursin(r"[,\"\n\r]", x) ? "\"" * replace(x, "\"" => "\"\"") * "\"" : String(x)
csvfield(x::Integer) = string(x)
csvfield(x::AbstractFloat) = isnan(x) ? "NaN" : @sprintf("%.6g", x)
csvfield(x::Bool) = x ? "YES" : "NO"
csvfield(x::Symbol) = csvfield(string(x))
csvfield(x::Nothing) = ""
csvfield(x) = csvfield(string(x))

csvline(fields) = join((csvfield(f) for f in fields), ",")

function write_csv(path::AbstractString, header::Vector{String}, rows)
    open(path, "w") do io
        println(io, csvline(header))
        for r in rows
            if length(r) != length(header)
                error("write_csv $(basename(path)): row has $(length(r)) fields, header $(length(header))")
            end
            println(io, csvline(r))
        end
    end
    return path
end

"Split one CSV line into fields, respecting quotes."
function parse_csvline(line::AbstractString)
    out = String[]
    buf = IOBuffer()
    inq = false
    i = firstindex(line)
    while i <= lastindex(line)
        ch = line[i]
        if inq
            if ch == '"'
                nx = nextind(line, i)
                if nx <= lastindex(line) && line[nx] == '"'
                    write(buf, '"')      # escaped quote
                    i = nx
                else
                    inq = false
                end
            else
                write(buf, ch)
            end
        elseif ch == '"'
            inq = true
        elseif ch == ','
            push!(out, String(take!(buf)))
        else
            write(buf, ch)
        end
        i = nextind(line, i)
    end
    push!(out, String(take!(buf)))
    return out
end

"""
    read_csv(path) -> (header, rows)

Read a CSV file into its header and a vector of Dicts (column name => string). Blank lines
and lines starting with `#` are skipped. Throws if any row has a different number of
fields from the header.
"""
function read_csv(path::AbstractString)
    lines = filter(l -> !isempty(strip(l)) && !startswith(l, "#"), readlines(path))
    isempty(lines) && return (String[], Dict{String,String}[])
    hdr = parse_csvline(lines[1])
    rows = Dict{String,String}[]
    for (n, l) in enumerate(lines[2:end])
        f = parse_csvline(l)
        if length(f) != length(hdr)
            error("$(basename(path)) line $(n+1): $(length(f)) fields vs header $(length(hdr)) (column shift)")
        end
        push!(rows, Dict(zip(hdr, f)))
    end
    return hdr, rows
end

# -----------------------------------------------------------------------------
# SHA-256 manifest of the code and inputs, written at the start of a run and checked at
# the end, so that a run cannot silently mix two versions of the code.
# -----------------------------------------------------------------------------

sha_file(path) = bytes2hex(open(sha256, path))

"Write `relpath<TAB>sha256` for each file in `relpaths` (relative to `root`). Returns a Dict."
function write_manifest(manifest_path, root, relpaths)
    d = Dict{String,String}()
    open(manifest_path, "w") do io
        for r in relpaths
            p = joinpath(root, r)
            h = isfile(p) ? sha_file(p) : "MISSING"
            d[r] = h
            println(io, r, "\t", h)
        end
    end
    return d
end

read_manifest(path) =
    Dict(String(split(l, '\t')[1]) => String(split(l, '\t')[2]) for l in readlines(path) if occursin('\t', l))

"Re-hash every file in a manifest. Returns (all_match, lines), one line per file."
function verify_manifest(manifest_path, root)
    exp = read_manifest(manifest_path)
    lines = String[]
    ok = true
    for r in sort(collect(keys(exp)))
        p = joinpath(root, r)
        act = isfile(p) ? sha_file(p) : "MISSING"
        same = act == exp[r]
        ok &= same
        push!(lines, @sprintf("%-36s %s expected %s… actual %s…", r, same ? "MATCH   " : "MISMATCH",
                              first(exp[r], 12), first(act, 12)))
    end
    return ok, lines
end

# -----------------------------------------------------------------------------
# Rule table. finalize.jl builds one Vector{Rule}; rule_status.csv, SUMMARY.md and the two
# LaTeX tables are all written from it, so they cannot disagree.
# -----------------------------------------------------------------------------

struct Rule
    id::String
    description::String
    measured::String
    threshold::String
    status::String          # PASS, FAIL, UNRESOLVED, BLOCKED, NOT RUN or INFO
    source::String
end

function status_line(rules)
    bad = [r.id * "=" * r.status for r in rules if r.status ∉ ("PASS", "INFO")]
    return "OVERALL STATUS: " * (isempty(bad) ? "PASS" : "NOT ALL PASS: " * join(bad, ", "))
end

texesc(s) = replace(s, "\\" => "\\textbackslash{}", "_" => "\\_", "%" => "\\%", "&" => "\\&",
                    "#" => "\\#", "—" => "---", "|" => "\$|\$", "<" => "\$<\$", ">" => "\$>\$",
                    "±" => "\$\\pm\$")

"""
    write_status_outputs(rules, outdir, latexdir; extra_summary = String[])

Write rule_status.csv and SUMMARY.md to `outdir`, and verification_table.tex and
failed_or_not_run.tex to `latexdir`. Returns the overall status line.
"""
function write_status_outputs(rules::Vector{Rule}, outdir, latexdir; extra_summary = String[])
    write_csv(joinpath(outdir, "rule_status.csv"),
              ["rule_id", "description", "measured_value", "threshold", "status", "source_file"],
              [[r.id, r.description, r.measured, r.threshold, r.status, r.source] for r in rules])
    line = status_line(rules)

    open(joinpath(outdir, "SUMMARY.md"), "w") do io
        println(io, line, "\n")
        println(io, "Auto-generated from the in-memory rule table (same table as outputs/rule_status.csv and latex/verification_table.tex).\n")
        println(io, "| Rule ID | Measured | Threshold | Status | Source |")
        println(io, "|---|---|---|---|---|")
        for r in rules
            println(io, "| `", r.id, "` | ", replace(r.measured, "|" => "\\|"), " | ",
                    replace(r.threshold, "|" => "\\|"), " | **", r.status, "** | `", r.source, "` |")
        end
        for s in extra_summary
            println(io, s)
        end
    end

    open(joinpath(latexdir, "verification_table.tex"), "w") do io
        println(io, "% auto-generated from the rule table; status words identical to outputs/rule_status.csv")
        println(io, "\\begin{tabular}{p{4.2cm}p{7.0cm}l}\n\\toprule\nCheck & Rule & Result\\\\\n\\midrule")
        for r in rules
            println(io, texesc(r.id), " & ", texesc(r.threshold), " & ", r.status, "\\\\")
        end
        println(io, "\\bottomrule\n\\end{tabular}")
    end

    open(joinpath(latexdir, "failed_or_not_run.tex"), "w") do io
        println(io, "% auto-generated from the rule table")
        println(io, "\\begin{itemize}")
        bad = filter(r -> r.status ∉ ("PASS", "INFO"), rules)
        isempty(bad) && println(io, "\\item None.")
        for r in bad
            println(io, "\\item ", texesc(r.id), ": ", r.status, ". Measured: ", texesc(r.measured),
                    ". Rule: ", texesc(r.threshold), ".")
        end
        println(io, "\\end{itemize}")
    end
    return line
end

"Read the statuses back from rule_status.csv, SUMMARY.md and verification_table.tex."
function read_back_statuses(outdir, latexdir)
    _, rows = read_csv(joinpath(outdir, "rule_status.csv"))
    csv = Dict(r["rule_id"] => r["status"] for r in rows)

    md = Dict{String,String}()
    for l in readlines(joinpath(outdir, "SUMMARY.md"))
        m = match(r"^\| `([^`]+)` \|.*\| \*\*([^*]+)\*\* \|", l)
        m === nothing || (md[m.captures[1]] = m.captures[2])
    end

    tex = Dict{String,String}()
    for l in readlines(joinpath(latexdir, "verification_table.tex"))
        m = match(r"^(.+?) & .* & ([A-Z ]+)\\\\$", l)
        m === nothing || m.captures[1] == "Check" || (tex[replace(m.captures[1], "\\_" => "_")] = m.captures[2])
    end

    first_line = readline(joinpath(outdir, "SUMMARY.md"))
    return csv, md, tex, first_line
end

"Check every file against the run-start manifest, print one line per file and throw on any mismatch."
function audit_integrity(manifest_path, root; io = stdout)
    ok, lines = verify_manifest(manifest_path, root)
    foreach(l -> println(io, "  ", l), lines)
    ok || error("Integrity audit FAILED: code/config changed since run start (see MISMATCH lines)")
    println(io, "  [PASS] all $(length(lines)) files match the run-start manifest")
    return true
end
