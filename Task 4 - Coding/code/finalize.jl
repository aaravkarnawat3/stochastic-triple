# Apply the pre-registered pass/fail rules to the result CSVs and write the status files.
#
# One rule table is built here, and outputs/rule_status.csv, outputs/SUMMARY.md,
# latex/verification_table.tex, latex/failed_or_not_run.tex and outputs/README.txt are all
# written from it. The overall status line is printed last. The rule texts and item numbers
# (4.7, 4.10, ...) follow outputs/PREREGISTERED_RULES.md.

include(joinpath(@__DIR__, "infra.jl"))
include(joinpath(@__DIR__, "targets.jl"))
using Statistics, Printf

const ROOT = normpath(joinpath(@__DIR__, ".."))
const OUT = get(ENV, "S4_OUT", joinpath(ROOT, "outputs"))
const LTX = get(ENV, "S4_LATEX", joinpath(ROOT, "latex"))
mkpath(LTX)

rd(f) = read_csv(joinpath(OUT, f))[2]
num(x) = parse(Float64, x)

# Exact two-sided binomial p-value for k successes in n trials with probability p0.
function binom_p(k::Int, n::Int, p0 = 0.05)
    pmf = [exp(sum(log(n - m) - log(m + 1) for m in 0:(j-1); init = 0.0) + j * log(p0) + (n - j) * log(1 - p0))
           for j in 0:n]
    return min(1.0, sum(q for q in pmf if q <= pmf[k+1] * (1 + 1e-12)))
end

# Rule 5.1: a family of z-scores passes if no |z| exceeds 3 and the number with
# |z| ≥ 1.96 is consistent with 5 % (binomial p ≥ 0.05).
function rule51(zs)
    n = length(zs)
    n == 0 && return (false, "no resolved comparisons", 0, 0, 0.0, 1.0)
    k = count(z -> abs(z) >= 1.96, zs)
    mz = maximum(abs.(zs))
    p = binom_p(k, n)
    return (mz <= 3 && p >= 0.05, @sprintf("max |z| = %.2f; %d/%d with |z| ≥ 1.96 (binomial p = %.3f)", mz, k, n, p),
            k, n, mz, p)
end

rules = Rule[]
extra = String[]
add!(id, d, m, t, s, src) = push!(rules, Rule(id, d, m, t, s, src))

# ---- unit tests: read the summary line of the latest test log
tl = sort(filter(f -> startswith(f, "tests_") && endswith(f, ".log"), readdir(joinpath(OUT, "logs")));
          by = f -> mtime(joinpath(OUT, "logs", f)))
if isempty(tl)
    add!("UNIT_TESTS_T01_T40", "Test suite code/test/runtests.jl", "no test log", "40/40 PASS", "NOT RUN", "outputs/logs/")
else
    s = filter(l -> startswith(l, "TEST SUITE SUMMARY"), readlines(joinpath(OUT, "logs", tl[end])))
    m = isempty(s) ? nothing : match(r"(\d+)/(\d+) PASS", s[end])
    ok = m !== nothing && m.captures[1] == m.captures[2] == "40"
    add!("UNIT_TESTS_T01_T40", "Test suite code/test/runtests.jl (latest log)",
         isempty(s) ? "summary missing" : strip(s[end]), "40/40 PASS", ok ? "PASS" : "FAIL", "outputs/logs/" * tl[end])
end

# ---- averaging window T0
t0 = rd("t0_choice.csv")[1]
sel = rd("t0_selection.csv")
add!("T0_WINDOW_SELECTION", "4.9 relaxation rule (Amendment 1) over 8 runs ([001] and <111>)",
     "T0 = $(t0["T0_ps"]) ps, T = $(t0["T_ps"]) ps; per-run T0(E): " *
         join(["$(r["direction"])/$(r["E_Vcm"]): $(r["T0_ps"]) $(r["pass"])" for r in sel], "; "),
     "every 1-ps window from T0 to 20 ps: |diff| < max(0.5% m, 2 SE)", t0["rule_status"], "outputs/t0_selection.csv")

# ---- staged gradient checks. Only rows where the FD reference is resolved (SNR ≥ 3) count.
sc = rd("stage_checks.csv")
resolved(r) = num(r["snr_fd"]) >= 3
for st in ("i", "ii", "iii")
    rows = filter(r -> r["stage"] == st, sc)
    res = filter(resolved, rows)
    unr = filter(!resolved, rows)
    zs = reduce(vcat, [[num(r[c]) for c in ("z_flip_fd", "z_insert_fd", "z_score_fd", "z_rb_fd")] for r in res];
                init = Float64[])
    ok, msg = rule51(zs)
    add!("GRADCHECK_STAGE_$st",
         "4.10/5.4 stage ($st): flip, insertion, score+baseline, RB vs CRN-FD (h = 0.05), resolved rows",
         isempty(res) ? "no resolved rows" : "$(length(res)) resolved field×param rows; " * msg,
         "5.1: no |z| > 3 and misses consistent with 5 %",
         isempty(res) ? "UNRESOLVED" : (ok ? "PASS" : "FAIL"), "outputs/stage_checks.csv")
    add!("RESOLUTION_STAGE_$st", "4.10 stage ($st): rows with SNR_FD ≥ 3",
         isempty(unr) ? "all $(length(rows)) rows resolved" :
             "UNRESOLVED rows: " * join(["$(r["E_Vcm"]) V/cm $(r["param"]) (SNR $(round(num(r["snr_fd"]), digits = 2)))"
                                         for r in unr], "; "),
         "SNR_FD = |g_FD|/SE ≥ 3", isempty(unr) ? "PASS" : "UNRESOLVED", "outputs/stage_checks.csv")
end

res = filter(resolved, sc)
ok, msg = rule51([num(r["z_steps"]) for r in res])
add!("FD_STEP_AGREEMENT", "4.12 CRN-FD h = 0.05 vs h = 0.02 (resolved rows, all stages)", msg,
     "5.1 rule on z_steps", ok ? "PASS" : "FAIL", "outputs/stage_checks.csv")
ok, msg = rule51([num(r["z_flip_insert"]) for r in res])
add!("TRIPLE_EQUIVALENCE", "flip vs insertion triple, z from the two estimates and their SEs (resolved rows)", msg,
     "5.1 rule", ok ? "PASS" : "FAIL", "outputs/stage_checks.csv")

# ---- Γ* guard and energy cap, summed over every result file
fieldruns = unique([(r["stage"], r["E_Vcm"], r["viol"], r["cap"]) for r in sc])
srcs = [("stage_checks", sum(num(x[3]) for x in fieldruns), sum(num(x[4]) for x in fieldruns)),
        ("transient", sum(num(r["viol"]) for r in sel), sum(num(r["cap"]) for r in sel))]
for f in ("canali_comparison.csv", "stage1_ratio.csv", "calibration_synthetic.csv", "calibration_canali.csv")
    isfile(joinpath(OUT, f)) && push!(srcs, (f, sum(num(r["viol"]) for r in rd(f)), sum(num(r["cap"]) for r in rd(f))))
end
if isfile(joinpath(OUT, "guard_audit.csv"))
    # re-executed runs, with primal and replay candidates counted
    ga = rd("guard_audit.csv")
    push!(srcs, ("guard_audit.csv ($(length(ga)) re-executed runs incl. replays)",
                 sum(num(r["viol_total"]) for r in ga), sum(num(r["cap_total"]) for r in ga)))
end
tv = sum(x[2] for x in srcs)
tc = sum(x[3] for x in srcs)
add!("GAMMA_STAR_GUARD", "4.7 candidates with Γ_tot > Γ* (all result runs; replays via guard_audit.csv)",
     join(["$(x[1]) $(Int(x[2]))" for x in srcs], "; "), "0 in every run", tv == 0 ? "PASS" : "FAIL",
     "outputs/stage_checks.csv; t0_selection.csv; canali_comparison.csv; stage1_ratio.csv; calibration_*.csv; guard_audit.csv")
add!("ENERGY_CAP", "candidates above the energy cap (stage i: 4 eV; others 2.5 eV)",
     join(["$(x[1]) $(Int(x[3]))" for x in srcs], "; "), "0 (Amendment 1)", tc == 0 ? "PASS" : "FAIL", "same files")

# ---- stage (i) ratio
r1 = rd("stage1_ratio.csv")[1]
add!("STAGE1_RATIO_PRECISION", "stage (i) v(Ξ=9)/v(Ξ=12) at 100 V/cm, N = $(r1["N"]) each",
     "3·SE = $(round(num(r1["three_se"]), digits = 4))", "≤ 0.1778",
     num(r1["three_se"]) <= 0.1778 ? "PASS" : "FAIL", "outputs/stage1_ratio.csv")
add!("STAGE1_RATIO_AGREEMENT", "stage (i) ratio vs (12/9)²",
     @sprintf("%.4f ± %.4f vs %.4f", num(r1["ratio"]), num(r1["se_ratio"]), num(r1["target"])),
     "|ratio − target| ≤ 3 SE", abs(num(r1["ratio"]) - num(r1["target"])) <= num(r1["three_se"]) ? "PASS" : "FAIL",
     "outputs/stage1_ratio.csv")

# ---- heavy tails of the per-electron samples, at resolved rows only
dg = rd("diagnostics.csv")
rk = Set((r["stage"], r["E_Vcm"], r["param"]) for r in res)
dr = filter(r -> (r["stage"], r["E_Vcm"], r["param"]) in rk, dg)
mt = maximum(num(r["top10_share"]) for r in dr)
mk = maximum(num(r["kurtosis"]) for r in dr)
worst = dr[argmax([num(r["kurtosis"]) for r in dr])]
add!("HEAVY_TAIL_DIAGNOSTICS", "per-electron gradient samples at resolved rows",
     @sprintf("max top-10 share %.4f; max kurtosis %.1f (%s %s V/cm %s %s)", mt, mk, worst["estimator"],
              worst["E_Vcm"], worst["stage"], worst["param"]),
     "top-10 share ≤ 0.05 and kurtosis ≤ 50 (Amendment 1)", mt <= 0.05 && mk <= 50 ? "PASS" : "FAIL",
     "outputs/diagnostics.csv")

# ---- SE calibration from the replicates
rc = rd("replicate_calibration.csv")
C = [num(r["C_R"]) for r in rc]
nk = count(r -> r["ci_contains_1"] == "NO", rc)
pb = binom_p(nk, length(rc))
# bootstrap 95 % CI of the median C_R, using a fixed 64-bit LCG so it is reproducible
bt = let rng = UInt64(0x2026), med = Float64[]
    for b in 1:1000
        smp = Float64[]
        for _ in eachindex(C)
            rng = rng * 0x5851f42d4c957f2d + 0x14057b7ef767814f
            push!(smp, C[1 + Int((rng >> 33) % UInt64(length(C)))])
        end
        push!(med, median(smp))
    end
    sort!(med)
    (med[25], med[975])
end
word = bt[1] <= 1 <= bt[2] ? "consistent with calibrated SEs" : (bt[2] < 1 ? "SEs conservative" : "SEs anti-conservative")
add!("SE_CALIBRATION", "replicate s_R / mean SE, 5 estimators × 7 params, stage iii 1e4 V/cm",
     @sprintf("%d/%d CIs exclude 1 (binomial p = %.3f); median C_R %.3f, bootstrap 95%% CI [%.3f, %.3f]: %s",
              nk, length(rc), pb, median(C), bt[1], bt[2], word),
     "misses consistent with 5 % (binomial p ≥ 0.05; Amendment 2B)", pb >= 0.05 ? "PASS" : "FAIL",
     "outputs/replicate_calibration.csv")

# ---- comparison with Canali et al.
pts, valid, vmsg = Targets.load_canali()
add!("CANALI_DATA_VALID", "data/canali_300K.csv validator (≥ 6 rows, direction stated, every row traced)", vmsg,
     "VALID", valid ? "PASS" : "BLOCKED", "data/canali_300K.csv")
cc = rd("canali_comparison.csv")
inr = filter(r -> r["status"] in ("PASS", "FAIL"), cc)
add!("CANALI_VD_COMPARISON", "4.11 simulated v_d(E) along <111> vs Canali (in-range fields)",
     join(["$(r["E_Vcm"]): $(round(num(r["pct_diff"]), digits = 1)) % $(r["status"])" for r in inr], "; "),
     "|sim − exp| < max(10 % exp, 2 SE_sim) at every field",
     !valid ? "BLOCKED" : (all(r -> r["status"] == "PASS", inr) ? "PASS" : "FAIL"), "outputs/canali_comparison.csv")
for r in filter(r -> r["status"] in ("PASS", "FAIL"), rd("canali_check.csv"))
    add!("CANALI_" * uppercase(split(r["quantity"], "_")[1]), "4.11 $(r["quantity"]) (Eq. 1 fit, sim vs fit to CSV)",
         @sprintf("sim %.4g ± %.2g vs target %.4g ± %.2g (%+.1f %%); Table I stated %.4g (%+.1f %%)",
                  num(r["simulated"]), num(r["se_sim"]), num(r["target_from_csv_fit"]), num(r["se_target"]),
                  num(r["pct_diff_vs_csv_fit"]), num(r["stated_table_I"]), num(r["pct_diff_vs_table_I"])),
         "|sim − target| < max(10 %, 2 SE)", r["status"], "outputs/canali_check.csv")
end

# ---- cost (recorded only, no pass rule)
co = rd("cost.csv")
for E in unique(r["E_Vcm"] for r in co)
    s = join([@sprintf("%s %.1fs, median WNV/score %.2f", en,
                       num(first(filter(r -> r["E_Vcm"] == E && r["estimator"] == en, co))["seconds_median_7param"]),
                       median(num(r["wnv_ratio_to_score"]) for r in co if r["E_Vcm"] == E && r["estimator"] == en))
              for en in ("score", "rb", "flip", "insert", "fd_h05")], "; ")
    add!("COST_7PARAM_E$(E)", "4.8 measured 7-parameter wall-clock (median of 3) and WNV ratio to score, stage iii", s,
         "recorded (no pass rule)", "INFO", "outputs/cost.csv")
end

# ---- calibration
if isfile(joinpath(OUT, "calibration_summary.csv"))
    cs = rd("calibration_summary.csv")
    a = first(filter(r -> r["run"] == "synthetic" && r["param"] == "Xi_d", cs))
    add!("CALIBRATION_SYNTHETIC_XI", "4.14 recover Ξ_d = 9 from synthetic v_d(E), start 12, full θ free",
         @sprintf("Ξ̂_d = %.4f ± %.4f", num(a["estimate_last10_mean"]), num(a["se"])), "|Ξ̂ − 9| ≤ 3 SE (Amendment 2B)",
         a["status"], "outputs/calibration_synthetic.csv")
    b = filter(r -> r["run"] == "canali", cs)
    if any(r -> startswith(r["status"], "BLOCKED"), b)
        add!("CALIBRATION_CANALI", "4.14 fit to Canali CSV", b[1]["status"], "report whatever it converges to",
             "BLOCKED", "data/canali_300K.csv")
    else
        params_txt = join(["$(r["param"]) $(round(num(r["estimate_last10_mean"]), sigdigits = 4))" for r in b
                           if r["param"] in ("Xi_d", "DtK_g1", "DtK_g2", "DtK_g3", "DtK_f1", "DtK_f2", "DtK_f3")], "; ")
        lrow = first(filter(r -> startswith(r["param"], "L_"), b))
        add!("CALIBRATION_CANALI", "4.14 fit to Canali CSV (full θ, 8 points)",
             params_txt * "; L(θ0) → L(θ̂): " *
                 @sprintf("%.3e → %.3e", num(lrow["true_value"]), num(lrow["estimate_last10_mean"])),
             "report whatever it converges to", "INFO", "outputs/calibration_canali.csv")
    end
end

# ---- integrity of code and inputs against the run-start manifest
man = get(ENV, "S4_MANIFEST", "")
if isfile(man)
    okm, lines = verify_manifest(man, ROOT)
    add!("INTEGRITY_HASHES", "code/data/prereg SHA-256 at finalize vs run-start manifest",
         okm ? "all $(length(lines)) files MATCH" : join(filter(l -> occursin("MISMATCH", l), lines), "; "),
         "all MATCH", okm ? "PASS" : "FAIL", relpath(man, ROOT))
end

push!(extra, "\nT0 = $(t0["T0_ps"]) ps, T = $(t0["T_ps"]) ps (outputs/t0_choice.csv).")
line = write_status_outputs(rules, OUT, LTX; extra_summary = extra)

open(joinpath(OUT, "README.txt"), "w") do io
    println(io, "Outputs of the silicon EMC pipeline (written by code/finalize.jl; do not edit by hand).")
    println(io, "T0 = $(t0["T0_ps"]) ps and T = $(t0["T_ps"]) ps: window rule $(t0["rule_status"])" *
                (t0["rule_status"] == "PASS" ? " (values chosen by the rule)" :
                 " (rule failed at $(t0["failed_runs"]); these are the fallback values)") *
                ". Files: t0_choice.csv, t0_selection.csv, t0_window.csv, transient_vt.csv; figures/fig_window.pdf.")
    println(io, "stage_checks.csv / diagnostics.csv: gradient checks per stage, field and parameter (flip, insertion, score+baseline, RB, CRN-FD h=0.05/0.02).")
    println(io, "stage1_ratio.csv: stage (i) v(9)/v(12). canali_comparison.csv / canali_check.csv: simulation vs data/canali_300K.csv.")
    println(io, "cost.csv: measured 7-parameter wall-clock time and work-normalised variance. replicate_calibration.csv: SE calibration.")
    println(io, "calibration_*.csv: gradient-descent calibration (synthetic recovery and Canali fit), one row per iteration.")
    println(io, "guard_audit.csv: Γ* guard and energy-cap counts (primal + replay candidates) for re-executed runs, with reproduction checks.")
    println(io, "rule_status.csv, SUMMARY.md, ../latex/verification_table.tex: one rule table. claims_audit.csv: output of code/audit_claims.jl.")
    println(io, "logs/: run, test and digitisation logs with their SHA-256 manifests. run1_prefix_bug/: an early run with a since-fixed bug, kept for reference.")
end

for r in rules
    @printf("  %-28s %-10s %s\n", r.id, r.status, r.measured)
end
println(line)
