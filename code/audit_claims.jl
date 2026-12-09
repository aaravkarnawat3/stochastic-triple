# Last pipeline step: check that the outputs are consistent. Exits with code 1 on any mismatch.
#   1. Re-hash every file in the run-start manifest (S4_MANIFEST) and print expected and
#      actual hashes.
#   2. The statuses in rule_status.csv, SUMMARY.md and verification_table.tex must agree.
#   3. Recompute numbers from the raw CSV columns: the stage z-scores, SNR, row statuses,
#      the flip-insertion z and T − T0 = 8 ps.
# The results are written to outputs/claims_audit.csv.

include(joinpath(@__DIR__, "infra.jl"))
using Printf, Statistics

const ROOT = normpath(joinpath(@__DIR__, ".."))
const OUT = get(ENV, "S4_OUT", joinpath(ROOT, "outputs"))
const LTX = get(ENV, "S4_LATEX", joinpath(ROOT, "latex"))
num(x) = parse(Float64, x)

recs = Vector{Any}[]
const BAD = Ref(0)            # a Ref, so the functions below update the global counter

function chk!(id, src, quoted, recomputed; tol = 1e-3)
    d = abs(quoted - recomputed) / max(abs(recomputed), 1e-12)
    st = d <= tol ? "MATCH" : "MISMATCH"
    st == "MISMATCH" && (BAD[] += 1)
    push!(recs, Any[id, src, quoted, recomputed, d, st])
end

println("--- 1. integrity (run-start manifest) ---")
man = get(ENV, "S4_MANIFEST", "")
if isfile(man)
    ok, lines = verify_manifest(man, ROOT)
    foreach(l -> println("  ", l), lines)
    ok || (BAD[] += 1; println("[FAIL] integrity: files changed since run start"))
    push!(recs, Any["INTEGRITY", relpath(man, ROOT), length(lines), count(l -> occursin("MATCH   ", l), lines),
                    0.0, ok ? "MATCH" : "MISMATCH"])
else
    println("[NOTICE] no manifest given (S4_MANIFEST); integrity step skipped")
end

println("--- 2. status agreement ---")
csv, md, tex, first = read_back_statuses(OUT, LTX)
for (k, s) in csv
    same = get(md, k, "?") == s && get(tex, k, "?") == s
    same || (BAD[] += 1)
    push!(recs, Any["STATUS_" * k, "rule_status/SUMMARY/tex", s, get(md, k, "?") * "/" * get(tex, k, "?"), 0.0,
                    same ? "MATCH" : "MISMATCH"])
end
@printf("  %d rules compared; SUMMARY line: %s\n", length(csv), first)

println("--- 3. recomputation from raw columns ---")
_, sc = read_csv(joinpath(OUT, "stage_checks.csv"))
zz(a, sa, b, sb) = (a - b) / sqrt(sa^2 + sb^2)
for r in sc
    id = "$(r["stage"])/$(r["E_Vcm"])/$(r["param"])"
    f5, s5 = num(r["fd_h05"]), num(r["se_h05"])
    for (zc, ec, sc_) in (("z_flip_fd", "flip", "se_flip"), ("z_insert_fd", "insert", "se_insert"),
                          ("z_score_fd", "score", "se_score"), ("z_rb_fd", "rb", "se_rb"))
        chk!("$(zc) $id", "stage_checks.csv", num(r[zc]), zz(num(r[ec]), num(r[sc_]), f5, s5); tol = 2e-3)
    end
    chk!("z_steps $id", "stage_checks.csv", num(r["z_steps"]),
         zz(f5, s5, num(r["fd_h02"]), num(r["se_h02"])); tol = 2e-3)
    chk!("z_flip_insert $id", "stage_checks.csv", num(r["z_flip_insert"]),
         zz(num(r["flip"]), num(r["se_flip"]), num(r["insert"]), num(r["se_insert"])); tol = 2e-3)
    chk!("snr_fd $id", "stage_checks.csv", num(r["snr_fd"]), abs(f5) / s5; tol = 2e-3)

    # recompute the row status from the stored z-scores
    zmax = maximum(abs(num(r[c])) for c in ("z_flip_fd", "z_insert_fd", "z_score_fd", "z_rb_fd", "z_steps"))
    want = num(r["snr_fd"]) < 3 ? "UNRESOLVED" : (zmax <= 3 && num(r["viol"]) == 0 ? "PASS" : "FAIL")
    rowok = startswith(r["status"], want)
    rowok || (BAD[] += 1)
    push!(recs, Any["row_status $id", "stage_checks.csv", r["status"], want, 0.0, rowok ? "MATCH" : "MISMATCH"])
end

_, t0 = read_csv(joinpath(OUT, "t0_choice.csv"))
chk!("T_minus_T0", "t0_choice.csv", num(t0[1]["T_ps"]) - num(t0[1]["T0_ps"]), 8.0)

write_csv(joinpath(OUT, "claims_audit.csv"), ["claim_id", "source", "quoted", "recomputed", "rel_diff", "status"], recs)
nbad = count(r -> r[end] == "MISMATCH", recs)
nbad == BAD[] || error("audit counter inconsistent: $(BAD[]) vs $nbad recorded mismatches")
@printf("Audit: %d checks, %d mismatches → %s\n", length(recs), nbad, nbad == 0 ? "AUDIT PASS" : "AUDIT FAIL")
nbad == 0 || exit(1)
