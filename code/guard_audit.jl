# Guard audit. The main run did not record the Γ* guard and energy-cap counts for every
# run, and it did not count candidates on the replayed (alternative) trajectories. This
# script re-executes those runs with the same seeds and N, counting primal and replay
# candidates, and checks that each re-run reproduces the stored CSV values (which are
# kept to 6 significant figures).
#
# Not re-run here: the FD stage runs (their primal counts are already in stage_checks.csv
# and FD has no replays), the transient study, the stage (i) ratio, the Canali v_d(E) runs
# and the calibration iterations (no replays; counts already recorded).

include(joinpath(@__DIR__, "section4.jl"))
include(joinpath(@__DIR__, "infra.jl"))
include(joinpath(@__DIR__, "calibrate.jl"))

const OUT = get(ENV, "S4_OUT", joinpath(@__DIR__, "..", "outputs"))
const SC = parse(Int, get(ENV, "S4_GA_DIV", "1"))       # divide every N by this for a quick dry run
const N_MAIN = 100_000 ÷ SC
const N_BENCH = 20_000 ÷ SC
const N_REP = 10_000 ÷ SC
const R_REP = 20
const BASE = 2026
const NV = 10_000 ÷ SC
const NT = 200_000 ÷ SC
const NF = 50_000 ÷ SC

_, t0rows = read_csv(joinpath(OUT, "t0_choice.csv"))
const TW0 = parse(Float64, t0rows[1]["T0_ps"]) * 1e-12
const TW = parse(Float64, t0rows[1]["T_ps"]) * 1e-12

# same stage table as run_stages.jl
const ACT_I = ntuple(_ -> false, 6)
const ACT_II = ntuple(j -> j == 3, 6)
const STAGES = [("i", 1, ACT_I, gamma_star(ACT_I; epsmax_eV = 4.0), 4.0, 1, [1], [1e3, 3e3, 1e4]),
                ("ii", 2, ACT_II, gamma_star(ACT_II), 2.5, 0, [1, 4], [1e3, 1e4, 5e4]),
                ("iii", 3, ALL_ON, gamma_star(ALL_ON), 2.5, 0, collect(1:7), [1e3, 1e4, 5e4])]

num(x) = parse(Float64, x)
relmax(a, b) = maximum(abs(x - y) / max(abs(y), 1e-300) for (x, y) in zip(a, b))

HDR = ["group", "stage", "E_Vcm", "estimator", "rep", "N", "seed", "viol_total", "viol_replay", "cap_total",
       "reproduction", "status"]
rows = Vector{Any}[]

# Record one re-executed run and rewrite guard_audit.csv.
function rec!(g, st, E, en, rep, N, seed, r, repro)
    viol = r.viol
    vr = hasproperty(r, :rviol) ? r.rviol : 0
    push!(rows, Any[g, st, E, en, rep, N, string(seed), viol, vr, r.cap, repro,
                    viol == 0 && r.cap == 0 ? "PASS" : "FAIL"])
    @printf("  %-11s %-3s E %-6g %-7s rep %2d: viol %d (replay %d) cap %d | %s\n", g, st, E, en, rep, viol, vr, r.cap, repro)
    write_csv(joinpath(OUT, "guard_audit.csv"), HDR, rows)
    flush(stdout)
end

println("Guard audit: T0 = $(TW0*1e12) ps, T = $(TW*1e12) ps, threads $(Threads.nthreads())")

# -----------------------------------------------------------------------------
# Main gradient-check runs (score/RB, flip, insertion) at every stage and field
# -----------------------------------------------------------------------------

_, sc = read_csv(joinpath(OUT, "stage_checks.csv"))
for (name, sid, act, Gs, em, v0, params, fields) in STAGES, (fi, E) in enumerate(fields)
    P = Params(E, DIR001, TW, TW0, Gs, act; epsmax = em * q0, valley0 = v0)
    sd(pp) = stage_seed(BASE, 0, sid, fi, pp)
    st = filter(r -> r["stage"] == name && num(r["E_Vcm"]) == E, sc)

    rs = run_ensemble(N_MAIN, P, THETA0; seed = sd(1), mode = :none, rb = true)
    rec!("stage", name, E, "score_rb", 0, N_MAIN, sd(1), rs,
         @sprintf("max rel diff vs stage_checks.csv score/rb/v: %.1e",
                  max(relmax([rs.score[p] for p in params], [num(r["score"]) for r in st]),
                      relmax([rs.rb[p] for p in params], [num(r["rb"]) for r in st]),
                      abs(rs.v - num(st[1]["v_ms"])) / num(st[1]["v_ms"]))))

    rf = run_ensemble(N_MAIN, P, THETA0; seed = sd(5), mode = :flip, rb = false, tparams = params)
    rec!("stage", name, E, "flip", 0, N_MAIN, sd(5), rf,
         @sprintf("max rel diff vs stage_checks.csv flip: %.1e",
                  relmax([rf.triple[p] for p in params], [num(r["flip"]) for r in st])))

    ri = run_ensemble(N_MAIN, P, THETA0; seed = sd(4), mode = :insert, rb = false, tparams = params)
    rec!("stage", name, E, "insert", 0, N_MAIN, sd(4), ri,
         @sprintf("max rel diff vs stage_checks.csv insert: %.1e",
                  relmax([ri.triple[p] for p in params], [num(r["insert"]) for r in st])))
end

# -----------------------------------------------------------------------------
# Cost timing runs and SE-calibration replicates (stage iii)
# -----------------------------------------------------------------------------

let (name, sid, act, Gs, em, v0, params, fields) = STAGES[3]
    for (fi, E) in enumerate(fields), r in 1:3
        P = Params(E, DIR001, TW, TW0, Gs, act)
        for (en, pp, f) in (("score", 1, s -> run_ensemble(N_BENCH, P, THETA0; seed = s, rb = false)),
                            ("rb", 2, s -> run_ensemble(N_BENCH, P, THETA0; seed = s, rb = true)),
                            ("flip", 3, s -> run_ensemble(N_BENCH, P, THETA0; seed = s, mode = :flip, rb = false)),
                            ("insert", 4, s -> run_ensemble(N_BENCH, P, THETA0; seed = s, mode = :insert, rb = false)),
                            ("fd_h05", 5, s -> run_fd(N_BENCH, P, THETA0, 0.05; seed = s)))
            s = stage_seed(BASE, r, 9, fi, pp)
            rec!("cost", name, E, en, r, N_BENCH, s, f(s), "timing run (no stored estimate)")
        end
    end

    P = Params(1e4, DIR001, TW, TW0, Gs, act)
    for r in 1:R_REP
        for (en, pp, f) in (("rb", 1, s -> run_ensemble(N_REP, P, THETA0; seed = s, rb = true)),
                            ("flip", 5, s -> run_ensemble(N_REP, P, THETA0; seed = s, mode = :flip, rb = false)),
                            ("insert", 4, s -> run_ensemble(N_REP, P, THETA0; seed = s, mode = :insert, rb = false)),
                            ("fd_h05", 2, s -> run_fd(N_REP, P, THETA0, 0.05; seed = s)))
            s = stage_seed(BASE, r, 3, 2, pp)
            rec!("replicate", name, 1e4, en, r, N_REP, s, f(s), "replicate (aggregates only stored)")
        end
    end
end

# -----------------------------------------------------------------------------
# Calibration runs. The θ values of the se_check and final_theta_hat runs are read back
# from calibration_summary.csv at 6 significant figures, so those runs are close
# replicas of the originals rather than exact re-executions.
# -----------------------------------------------------------------------------

GSC = cal_gamma_star(ALL_ON)
FS = [1e3, 5e3, 1e4, 5e4]
_, tg = read_csv(joinpath(OUT, "calibration_synthetic_target.csv"))
for (j, E) in enumerate(FS)
    s = stage_seed(2026, 0, 8, j, 9)
    r = run_ensemble(NT, Params(E, DIR111, TW, TW0, GSC), THETA0; seed = s, rb = false)
    rec!("calibration", "cal", E, "target", 0, NT, s, r,
         @sprintf("rel diff vs calibration_synthetic_target.csv v: %.1e", abs(100r.v - num(tg[j]["v_cms"])) / num(tg[j]["v_cms"])))
end

_, cs = read_csv(joinpath(OUT, "calibration_summary.csv"))
Ξs = num(first(filter(r -> r["run"] == "synthetic" && r["param"] == "Xi_d", cs))["estimate_last10_mean"])
for (j, E) in enumerate(FS)
    s = stage_seed(2026, 0, 8, j, 10)
    rec!("calibration", "cal", E, "se_check", 0, NV, s,
         run_ensemble(NV, Params(E, DIR111, TW, TW0, GSC), (Ξs, THETA0[2:end]...); seed = s),
         "θ from calibration_summary.csv (6 s.f.)")
end

_, cf = read_csv(joinpath(OUT, "calibration_canali_fit.csv"))
θh = [num(first(filter(r -> r["run"] == "canali" && r["param"] == n, cs))["estimate_last10_mean"]) for n in PARAM_NAMES]
for (j, r0) in enumerate(cf)
    E = num(r0["E_Vcm"])
    s1 = stage_seed(2026, 0, 8, 20 + j, 11)
    rec!("calibration", "cal", E, "final_theta_hat", 0, NF, s1,
         run_ensemble(NF, Params(E, DIR111, TW, TW0, GSC), θh; seed = s1, rb = false),
         "θ̂ from calibration_summary.csv (6 s.f.)")
    s2 = stage_seed(2026, 0, 8, 20 + j, 12)
    r2 = run_ensemble(NF, Params(E, DIR111, TW, TW0, GSC), THETA0; seed = s2, rb = false)
    rec!("calibration", "cal", E, "final_theta0", 0, NF, s2, r2,
         @sprintf("rel diff vs calibration_canali_fit.csv sim_v_theta0: %.1e",
                  abs(100r2.v - num(r0["sim_v_theta0_cms"])) / num(r0["sim_v_theta0_cms"])))
end

nv = sum(r[8] for r in rows)
nc = sum(r[10] for r in rows)
println("Guard audit: $(length(rows)) runs, total guard violations $nv (replay $(sum(r[9] for r in rows))), total cap counts $nc")
