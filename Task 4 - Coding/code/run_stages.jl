# Main result run for the silicon simulator:
#   1. gradient checks at three build stages against CRN finite differences (Rung 3),
#   2. the stage (i) acoustic-scattering ratio check,
#   3. simulated v_d(E) along <111> compared with the Canali data,
#   4. cost (wall-clock time and work-normalised variance) of the full 7-parameter gradient,
#   5. calibration of the reported standard errors from independent replicates.
# Every CSV goes through infra.write_csv, so text fields are quoted properly.

include(joinpath(@__DIR__, "section4.jl"))
include(joinpath(@__DIR__, "infra.jl"))
include(joinpath(@__DIR__, "targets.jl"))

const OUT = get(ENV, "S4_OUT", joinpath(@__DIR__, "..", "outputs"))
mkpath(OUT)
const N_MAIN = parse(Int, get(ENV, "S4_N", "100000"))           # electrons per gradient check
const N_CAN = parse(Int, get(ENV, "S4_N_CANALI", "100000"))     # electrons per Canali field
const N_BENCH = parse(Int, get(ENV, "S4_N_BENCH", "20000"))     # electrons per timing run
const N_REP = parse(Int, get(ENV, "S4_N_REP", "10000"))         # electrons per replicate
const R_REP = parse(Int, get(ENV, "S4_R_REP", "20"))            # number of replicates
const N_RATIO = parse(Int, get(ENV, "S4_N_RATIO", "900000"))    # electrons per stage (i) ratio run
const BASE = 2026                                               # base seed

_, t0rows = read_csv(joinpath(OUT, "t0_choice.csv"))
const T0PS = parse(Float64, t0rows[1]["T0_ps"])
const TPS = parse(Float64, t0rows[1]["T_ps"])
const TW0 = T0PS * 1e-12
const TW = TPS * 1e-12
println("Stage run: T0 = $T0PS ps, T = $TPS ps (from t0_choice.csv, rule $(t0rows[1]["rule_status"])) | N = $N_MAIN | threads $(Threads.nthreads())")

# Build stages: (name, stage id, active intervalley modes, Γ*, energy cap in eV,
#                start valley (0 = random), parameters checked, fields in V/cm)
#   (i)   acoustic scattering only, every electron starts in valley 1
#   (ii)  acoustic + the g3 mode, six valleys
#   (iii) the full model
const ACT_I = ntuple(_ -> false, 6)
const ACT_II = ntuple(j -> j == 3, 6)
const STAGES = [("i", 1, ACT_I, gamma_star(ACT_I; epsmax_eV = 4.0), 4.0, 1, [1], [1e3, 3e3, 1e4]),
                ("ii", 2, ACT_II, gamma_star(ACT_II), 2.5, 0, [1, 4], [1e3, 1e4, 5e4]),
                ("iii", 3, ALL_ON, gamma_star(ALL_ON), 2.5, 0, collect(1:7), [1e3, 1e4, 5e4])]

zz(a, sa, b, sb) = (a - b) / sqrt(sa^2 + sb^2)
kurt(x) = (m = mean(x); s2 = var(x); s2 > 0 ? mean((x .- m) .^ 4) / s2^2 - 3 : 0.0)
# share of the total |x| carried by the 10 largest samples (heavy-tail check)
top10(x) = (a = abs.(x); s = sum(a); s > 0 ? sum(partialsort(a, 1:min(10, length(a)), rev = true)) / s : 0.0)

# -----------------------------------------------------------------------------
# 1. Staged gradient checks
# -----------------------------------------------------------------------------

SC_HDR = ["stage", "E_Vcm", "param", "N", "v_ms", "se_v", "fd_h05", "se_h05", "fd_h02", "se_h02",
          "score", "se_score", "rb", "se_rb", "flip", "se_flip", "insert", "se_insert",
          "z_flip_fd", "z_insert_fd", "z_score_fd", "z_rb_fd", "z_steps", "z_flip_insert",
          "snr_fd", "status", "t_score_rb_s", "t_flip_s", "t_insert_s", "t_fd05_s", "t_fd02_s",
          "Gs", "viol", "cap"]
DG_HDR = ["stage", "E_Vcm", "param", "estimator", "mean", "se", "kurtosis", "top10_share", "frac_alt", "mean_W"]
sc_rows = Vector{Any}[]
dg_rows = Vector{Any}[]
stage_runtime = Dict{String,Float64}()

for (name, sid, act, Gs, em, v0, params, fields) in STAGES
    ts = time()
    for (fi, E) in enumerate(fields)
        P = Params(E, DIR001, TW, TW0, Gs, act; epsmax = em * q0, valley0 = v0)
        # seed purposes: 1 score/RB, 2 FD h = 0.05, 3 FD h = 0.02, 4 insertion, 5 flip
        sd(pp) = stage_seed(BASE, 0, sid, fi, pp)
        rs = run_ensemble(N_MAIN, P, THETA0; seed = sd(1), mode = :none, rb = true)
        rf = run_ensemble(N_MAIN, P, THETA0; seed = sd(5), mode = :flip, rb = false, tparams = params)
        ri = run_ensemble(N_MAIN, P, THETA0; seed = sd(4), mode = :insert, rb = false, tparams = params)
        f5 = run_fd(N_MAIN, P, THETA0, 0.05; seed = sd(2), params)
        f2 = run_fd(N_MAIN, P, THETA0, 0.02; seed = sd(3), params)
        viol = rs.viol + rf.viol + ri.viol + f5.viol + f2.viol
        cap = rs.cap + rf.cap + ri.cap + f5.cap + f2.cap

        for p in params
            # each estimator against FD (h = 0.05), then FD h = 0.05 against h = 0.02
            z = (zz(rf.triple[p], rf.se_triple[p], f5.grad[p], f5.se[p]),
                 zz(ri.triple[p], ri.se_triple[p], f5.grad[p], f5.se[p]),
                 zz(rs.score[p], rs.se_score[p], f5.grad[p], f5.se[p]),
                 zz(rs.rb[p], rs.se_rb[p], f5.grad[p], f5.se[p]),
                 zz(f5.grad[p], f5.se[p], f2.grad[p], f2.se[p]))
            zfi = zz(rf.triple[p], rf.se_triple[p], ri.triple[p], ri.se_triple[p])
            snr = abs(f5.grad[p]) / f5.se[p]
            # a row is only judged when the FD reference itself is resolved (SNR ≥ 3)
            st = snr < 3 ? @sprintf("UNRESOLVED (SNR_FD = %.2f < 3)", snr) :
                 (maximum(abs.(z)) <= 3 && viol == 0 ? "PASS" : "FAIL")
            push!(sc_rows, Any[name, E, PARAM_NAMES[p], N_MAIN, rs.v, rs.se_v, f5.grad[p], f5.se[p],
                               f2.grad[p], f2.se[p], rs.score[p], rs.se_score[p], rs.rb[p], rs.se_rb[p],
                               rf.triple[p], rf.se_triple[p], ri.triple[p], ri.se_triple[p],
                               z..., zfi, snr, st, rs.seconds, rf.seconds, ri.seconds, f5.seconds,
                               f2.seconds, Gs, viol, cap])

            # per-electron diagnostics for each estimator
            for (en, x, extra) in (("score", rs.GS[p, :], nothing), ("rb", rs.GR[p, :], nothing),
                                   ("flip", rf.G[p, :], rf), ("insert", ri.G[p, :], ri),
                                   ("fd_h05", f5.D[p, :], nothing), ("fd_h02", f2.D[p, :], nothing))
                fa = extra === nothing ? NaN : mean(!isnan, extra.Y[p, :])     # share with an alternative
                mw = extra === nothing ? NaN : mean(extra.W[p, :])
                push!(dg_rows, Any[name, E, PARAM_NAMES[p], en, mean(x), se_of(x), kurt(x), top10(x), fa, mw])
            end
            @printf("  stage %-3s E %6g %-7s FD %+.3e±%.1e SNR %5.1f | z flip %+.2f ins %+.2f score %+.2f rb %+.2f steps %+.2f | %s\n",
                    name, E, PARAM_NAMES[p], f5.grad[p], f5.se[p], snr, z..., st)
        end
        @printf("  stage %-3s E %6g: v = %.4e ± %.1e m/s | times (s): score/RB %.0f flip %.0f insert %.0f fd05 %.0f fd02 %.0f | viol %d cap %d\n",
                name, E, rs.v, rs.se_v, rs.seconds, rf.seconds, ri.seconds, f5.seconds, f2.seconds, viol, cap)
        # rewrite after every field so a crash keeps the finished rows
        write_csv(joinpath(OUT, "stage_checks.csv"), SC_HDR, sc_rows)
        write_csv(joinpath(OUT, "diagnostics.csv"), DG_HDR, dg_rows)
        flush(stdout)
    end
    stage_runtime[name] = time() - ts
end
write_csv(joinpath(OUT, "stage_runtime.csv"), ["stage", "seconds"],
          [Any[k, stage_runtime[k]] for k in ("i", "ii", "iii")])

# -----------------------------------------------------------------------------
# 2. Stage (i) ratio: with acoustic scattering only, v ∝ 1/Ξ_d², so v(9)/v(12) = (12/9)².
#    One valley, 100 V/cm.
# -----------------------------------------------------------------------------

let Gs1 = STAGES[1][4]
    P = Params(1e2, DIR001, TW, TW0, Gs1, ACT_I; epsmax = 4.0q0, valley0 = 1)
    r9 = run_ensemble(N_RATIO, P, THETA0; seed = stage_seed(BASE, 0, 1, 1, 10), rb = false)
    r12 = run_ensemble(N_RATIO, P, (12.0, THETA0[2:end]...); seed = stage_seed(BASE, 0, 1, 1, 11), rb = false)
    ratio = r9.v / r12.v
    se = ratio * sqrt((r9.se_v / r9.v)^2 + (r12.se_v / r12.v)^2)
    write_csv(joinpath(OUT, "stage1_ratio.csv"),
              ["N", "v_Xi9_ms", "se9", "v_Xi12_ms", "se12", "ratio", "se_ratio", "target", "three_se", "viol", "cap"],
              [Any[N_RATIO, r9.v, r9.se_v, r12.v, r12.se_v, ratio, se, (12 / 9)^2, 3se,
                   r9.viol + r12.viol, r9.cap + r12.cap]])
    @printf("Stage (i) ratio v(9)/v(12) = %.4f ± %.4f (target %.4f)\n", ratio, se, (12 / 9)^2)
end

# -----------------------------------------------------------------------------
# 3. Simulated v_d(E) along <111> against Canali et al.
# -----------------------------------------------------------------------------

pts, valid, msg = Targets.load_canali()
println("Canali data: ", msg)
CAN_FIELDS = [1e2, 4e2, 1e3, 2e3, 5e3, 1e4, 2e4, 5e4]
sim = [run_ensemble(N_CAN, Params(E, DIR111, TW, TW0, STAGES[3][4]), THETA0; seed = stage_seed(BASE, 0, 4, j, 1), rb = false)
       for (j, E) in enumerate(CAN_FIELDS)]
vs = [100s.v for s in sim]
ses = [100s.se_v for s in sim]

# Fit Canali's Eq. (1) to the simulated curve. The fit is in log v, so it needs v > 0;
# any excluded field is listed in canali_check.csv.
pos = vs .> 0
fs = Targets.fit_eq1(CAN_FIELDS[pos], vs[pos]; w = (vs[pos] ./ ses[pos]) .^ 2 ./ mean((vs[pos] ./ ses[pos]) .^ 2))

cmp_rows = Vector{Any}[]
for (j, E) in enumerate(CAN_FIELDS)
    ve = valid ? Targets.interp_v(pts, E) : NaN
    st = !valid ? "BLOCKED" : isnan(ve) ? "OUTSIDE DATA RANGE" :
         (abs(vs[j] - ve) < max(0.10ve, 2ses[j]) ? "PASS" : "FAIL")
    push!(cmp_rows, Any[E, "<111>", N_CAN, vs[j], ses[j], ve, isnan(ve) ? NaN : 100(vs[j] - ve) / ve, st,
                        sim[j].viol, sim[j].cap])
end
write_csv(joinpath(OUT, "canali_comparison.csv"),
          ["E_Vcm", "direction", "N", "sim_v_cms", "sim_se_cms", "canali_v_cms", "pct_diff", "status", "viol", "cap"],
          cmp_rows)

# μ0 and v_sat from the fit to the simulation against the same fit to the data. Canali's
# own Table I values are recorded next to them for reference.
chk = Vector{Any}[]
if valid
    ft = Targets.fit_eq1([p.E for p in pts], [p.v for p in pts])
    for (q, s, ss, t, ts, stated) in (("mu0_cm2Vs", fs.mu, fs.se_mu, ft.mu, ft.se_mu, 1450.0),
                                      ("vsat_cms", fs.vsat, fs.se_vsat, ft.vsat, ft.se_vsat, 1.05e7))
        st = abs(s - t) < max(0.10t, 2sqrt(ss^2 + ts^2)) ? "PASS" : "FAIL"
        push!(chk, Any[q, s, ss, t, ts, 100(s - t) / t, stated, 100(s - stated) / stated, st])
    end
    push!(chk, Any["beta_eq1", fs.beta, fs.se_beta, ft.beta, ft.se_beta, 100(fs.beta - ft.beta) / ft.beta,
                   1.30, 100(fs.beta - 1.30) / 1.30, "INFO"])
    push!(chk, Any["Ec_Vcm_eq1", fs.Ec, fs.se_Ec, ft.Ec, ft.se_Ec, 100(fs.Ec - ft.Ec) / ft.Ec,
                   7240.0, 100(fs.Ec - 7240) / 7240, "INFO"])
    push!(chk, Any["fields_in_sim_fit", sum(pos), NaN, length(CAN_FIELDS), NaN, NaN, NaN, NaN,
                   all(pos) ? "INFO" : "INFO: excluded v<=0 at " * join(CAN_FIELDS[.!pos], ";")])
    push!(chk, Any["mu_100Vcm_direct_cm2Vs", vs[1] / 1e2, ses[1] / 1e2, ft.mu, ft.se_mu,
                   100(vs[1] / 1e2 - ft.mu) / ft.mu, 1450.0, 100(vs[1] / 1e2 - 1450) / 1450, "INFO"])
end
write_csv(joinpath(OUT, "canali_check.csv"),
          ["quantity", "simulated", "se_sim", "target_from_csv_fit", "se_target", "pct_diff_vs_csv_fit",
           "stated_table_I", "pct_diff_vs_table_I", "status"], chk)
println("Saved canali_comparison.csv / canali_check.csv")

# -----------------------------------------------------------------------------
# 4. Cost of the full 7-parameter gradient (stage iii, all three fields).
#    Each estimator is timed three times on N_BENCH electrons; the variance comes from the
#    main run above. WNV = seconds × variance per electron.
# -----------------------------------------------------------------------------

CO_HDR = ["stage", "E_Vcm", "estimator", "N_bench", "t_rep1", "t_rep2", "t_rep3", "seconds_median_7param",
          "param", "var_per_electron", "wnv", "wnv_ratio_to_score", "threads"]
co_rows = Vector{Any}[]
let (name, sid, act, Gs, em, v0, params, fields) = STAGES[3]
    for (fi, E) in enumerate(fields)
        P = Params(E, DIR001, TW, TW0, Gs, act)
        # three timed repeats, each with its own seeds
        function tm(f)
            ts = Float64[]
            for r in 1:3
                GC.gc()
                t = time()
                f(r)
                push!(ts, time() - t)
            end
            return ts
        end
        times = Dict("score" => tm(r -> run_ensemble(N_BENCH, P, THETA0; seed = stage_seed(BASE, r, 9, fi, 1), rb = false)),
                     "rb" => tm(r -> run_ensemble(N_BENCH, P, THETA0; seed = stage_seed(BASE, r, 9, fi, 2), rb = true)),
                     "flip" => tm(r -> run_ensemble(N_BENCH, P, THETA0; seed = stage_seed(BASE, r, 9, fi, 3), mode = :flip, rb = false)),
                     "insert" => tm(r -> run_ensemble(N_BENCH, P, THETA0; seed = stage_seed(BASE, r, 9, fi, 4), mode = :insert, rb = false)),
                     "fd_h05" => tm(r -> run_fd(N_BENCH, P, THETA0, 0.05; seed = stage_seed(BASE, r, 9, fi, 5))))
        main = filter(r -> r[1] == name && r[2] == E, sc_rows)
        for en in ("score", "rb", "flip", "insert", "fd_h05"), r in main
            # column of this estimator's SE in sc_rows
            col = Dict("score" => 12, "rb" => 14, "flip" => 16, "insert" => 18, "fd_h05" => 8)[en]
            vpe = N_MAIN * r[col]^2
            vsc = N_MAIN * r[12]^2
            t = times[en]
            tmed = median(t)
            tsc = median(times["score"])
            push!(co_rows, Any[name, E, en, N_BENCH, t..., tmed, r[3], vpe, tmed * vpe, (tmed * vpe) / (tsc * vsc),
                               Threads.nthreads()])
        end
        @printf("  cost E %g: median 7-param seconds (N=%d): score %.1f rb %.1f flip %.1f insert %.1f fd05 %.1f\n",
                E, N_BENCH, median(times["score"]), median(times["rb"]), median(times["flip"]),
                median(times["insert"]), median(times["fd_h05"]))
        write_csv(joinpath(OUT, "cost.csv"), CO_HDR, co_rows)
    end
end

# -----------------------------------------------------------------------------
# 5. SE calibration (stage iii, 1e4 V/cm): compare the spread of R_REP independent
#    replicates with the mean reported SE. C_R = 1 means the SEs are right.
# -----------------------------------------------------------------------------

RC_HDR = ["estimator", "param", "R", "N_per_rep", "sd_reps", "mean_reported_se", "C_R", "ci95_lower",
          "ci95_upper", "ci_contains_1"]
rep = Dict{Tuple{String,Int},Vector{Tuple{Float64,Float64}}}()
let (name, sid, act, Gs, em, v0, params, fields) = STAGES[3]
    P = Params(1e4, DIR001, TW, TW0, Gs, act)
    for r in 1:R_REP
        rs = run_ensemble(N_REP, P, THETA0; seed = stage_seed(BASE, r, 3, 2, 1), rb = true)
        rf = run_ensemble(N_REP, P, THETA0; seed = stage_seed(BASE, r, 3, 2, 5), mode = :flip, rb = false)
        ri = run_ensemble(N_REP, P, THETA0; seed = stage_seed(BASE, r, 3, 2, 4), mode = :insert, rb = false)
        f5 = run_fd(N_REP, P, THETA0, 0.05; seed = stage_seed(BASE, r, 3, 2, 2))
        for p in 1:7
            for (en, m, s) in (("score", rs.score[p], rs.se_score[p]), ("rb", rs.rb[p], rs.se_rb[p]),
                               ("flip", rf.triple[p], rf.se_triple[p]), ("insert", ri.triple[p], ri.se_triple[p]),
                               ("fd_h05", f5.grad[p], f5.se[p]))
                push!(get!(rep, (en, p), Tuple{Float64,Float64}[]), (m, s))
            end
        end
        @printf("  replicate %2d / %d done\n", r, R_REP)
        flush(stdout)
    end
end

rc_rows = Vector{Any}[]
for en in ("score", "rb", "flip", "insert", "fd_h05"), p in 1:7
    x = rep[(en, p)]
    sdr = std(first.(x))
    mse = mean(last.(x))
    C = sdr / mse
    # 95 % CI for C_R from the χ² distribution with R − 1 degrees of freedom. The exact
    # quantiles are used for R = 20, the Wilson-Hilferty approximation otherwise.
    k = R_REP - 1
    wh(z) = k * (1 - 2 / (9k) + z * sqrt(2 / (9k)))^3
    q975, q025 = R_REP == 20 ? (32.852, 8.907) : (wh(1.959964), wh(-1.959964))
    lo = C * sqrt(k / q975)
    hi = C * sqrt(k / q025)
    push!(rc_rows, Any[en, PARAM_NAMES[p], R_REP, N_REP, sdr, mse, C, lo, hi, lo <= 1 <= hi])
end
write_csv(joinpath(OUT, "replicate_calibration.csv"), RC_HDR, rc_rows)
println("Saved stage_checks.csv, diagnostics.csv, stage1_ratio.csv, canali_*.csv, cost.csv, replicate_calibration.csv")
