# Calibration runs (paper, Sec. 4.2, "Rung 4"):
#   (A) recover a known Ξ_d = 9 eV from synthetic v_d(E) produced by the simulator itself,
#       starting from Ξ_d = 12 with all seven parameters free;
#   (B) fit the digitised Canali data and report whatever the fit converges to.
# Both use E ∥ <111>, the split-batch loss gradient and the RB score (see calibrate.jl).

include(joinpath(@__DIR__, "section4.jl"))
include(joinpath(@__DIR__, "infra.jl"))
include(joinpath(@__DIR__, "targets.jl"))
include(joinpath(@__DIR__, "calibrate.jl"))

const OUT = get(ENV, "S4_OUT", joinpath(@__DIR__, "..", "outputs"))
mkpath(OUT)
const ITERS = parse(Int, get(ENV, "S4_CAL_ITERS", "25"))
const LR = parse(Float64, get(ENV, "S4_CAL_LR", "0.4"))
const NV = parse(Int, get(ENV, "S4_CAL_N", "10000"))             # electrons per batch
const NT = parse(Int, get(ENV, "S4_CAL_NTARGET", "200000"))      # electrons per synthetic target
const NF = parse(Int, get(ENV, "S4_CAL_NFINAL", "50000"))        # electrons per final check

_, t0rows = read_csv(joinpath(OUT, "t0_choice.csv"))
const TW0 = parse(Float64, t0rows[1]["T0_ps"]) * 1e-12
const TW = parse(Float64, t0rows[1]["T_ps"]) * 1e-12
const GSC = cal_gamma_star(ALL_ON)
println("Calibration: T0 = $(TW0*1e12) ps, T = $(TW*1e12) ps, Γ*_cal = $(GSC) s^-1, iters $ITERS, lr $LR, Nv = Ng = $NV")
summary = Vector{Any}[]

# -----------------------------------------------------------------------------
# (A) synthetic recovery
# -----------------------------------------------------------------------------

FS = [1e3, 5e3, 1e4, 5e4]
tg = [run_ensemble(NT, Params(E, DIR111, TW, TW0, GSC), THETA0; seed = stage_seed(2026, 0, 8, j, 9), rb = false)
      for (j, E) in enumerate(FS)]
vm = [100r.v for r in tg]
sevm = [100r.se_v for r in tg]
write_csv(joinpath(OUT, "calibration_synthetic_target.csv"), ["E_Vcm", "v_cms", "se_cms", "N", "Xi_d_true"],
          [Any[FS[j], vm[j], sevm[j], NT, THETA0[1]] for j in eachindex(FS)])

θA = (12.0, THETA0[2:end]...)
println("(A) synthetic: start Ξ_d = 12.0, true 9.0, all 7 parameters free")
θfA, rowsA, _ = calibrate(FS, vm, θA; dir = DIR111, T = TW, T0 = TW0, Gs = GSC, iters = ITERS, lr = LR,
                          Nv = NV, Ng = NV, seed_base = 5001, lo = CAL_LO, hi = CAL_HI,
                          logpath = joinpath(OUT, "calibration_synthetic.csv"))
Ξ, se_it, ρ = final_estimate(rowsA, 1; K = 10)

# The targets are themselves noisy. Propagate their SE through the local sensitivity
# dv/dΞ_d at the estimate and add it to the SE from the iterates.
g = [100run_ensemble(NV, Params(E, DIR111, TW, TW0, GSC), (Ξ, THETA0[2:end]...);
                     seed = stage_seed(2026, 0, 8, j, 10)).rb[1] for (j, E) in enumerate(FS)]
se_t = sqrt(sum(g .^ 2 .* sevm .^ 2)) / sum(g .^ 2)
se = sqrt(se_it^2 + se_t^2)
stA = abs(Ξ - THETA0[1]) <= 3se ? "PASS" : "FAIL"
@printf("(A) Ξ̂_d = %.4f ± %.4f (iterates %.4f, ρ %.2f; target %.4f); |Ξ̂ − 9|/SE = %.2f → %s\n",
        Ξ, se, se_it, ρ, se_t, abs(Ξ - 9) / se, stA)
for p in 1:7
    m, s, r = final_estimate(rowsA, p; K = 10)
    push!(summary, Any["synthetic", PARAM_NAMES[p], THETA0[p], p == 1 ? 12.0 : THETA0[p], m,
                       p == 1 ? se : s, p == 1 ? stA : "INFO"])
end

# -----------------------------------------------------------------------------
# (B) fit to the Canali data
# -----------------------------------------------------------------------------

pts, valid, msg = Targets.load_canali()
if valid
    sel = sort(pts; by = p -> p.E)[1:5:end]          # every 5th point by field: 8 of the 38
    FC = [p.E for p in sel]
    vc = [p.v for p in sel]
    println("(B) Canali fit on $(length(sel)) points ($(join([p.id for p in sel], ","))), start θ0, all 7 parameters free")
    θfB, rowsB, _ = calibrate(FC, vc, THETA0; dir = DIR111, T = TW, T0 = TW0, Gs = GSC, iters = ITERS, lr = LR,
                              Nv = NV, Ng = NV, seed_base = 5002, lo = CAL_LO, hi = CAL_HI,
                              logpath = joinpath(OUT, "calibration_canali.csv"))
    θhat = [final_estimate(rowsB, p; K = 10)[1] for p in 1:7]
    for p in 1:7
        m, s, r = final_estimate(rowsB, p; K = 10)
        push!(summary, Any["canali", PARAM_NAMES[p], NaN, THETA0[p], m, s, "INFO"])
    end

    # compare θ̂ with θ0 on fresh, larger runs
    fin = [run_ensemble(NF, Params(E, DIR111, TW, TW0, GSC), θhat; seed = stage_seed(2026, 0, 8, 20 + j, 11), rb = false)
           for (j, E) in enumerate(FC)]
    fin0 = [run_ensemble(NF, Params(E, DIR111, TW, TW0, GSC), THETA0; seed = stage_seed(2026, 0, 8, 20 + j, 12), rb = false)
            for (j, E) in enumerate(FC)]
    write_csv(joinpath(OUT, "calibration_canali_fit.csv"),
              ["point_id", "E_Vcm", "canali_v_cms", "sim_v_theta_hat_cms", "se", "pct_diff_theta_hat",
               "sim_v_theta0_cms", "se0", "pct_diff_theta0"],
              [Any[sel[j].id, FC[j], vc[j], 100fin[j].v, 100fin[j].se_v, 100(100fin[j].v - vc[j]) / vc[j],
                   100fin0[j].v, 100fin0[j].se_v, 100(100fin0[j].v - vc[j]) / vc[j]] for j in eachindex(FC)])
    L0 = sum((100fin0[j].v - vc[j])^2 for j in eachindex(FC))
    L1 = sum((100fin[j].v - vc[j])^2 for j in eachindex(FC))
    push!(summary, Any["canali", "L_cm2s2_at_theta0_vs_theta_hat", L0, NaN, L1, NaN, "INFO"])
    @printf("(B) L(θ0) = %.4e, L(θ̂) = %.4e (cm/s)^2 with N = %d per field\n", L0, L1, NF)
else
    println("(B) BLOCKED: ", msg)
    push!(summary, Any["canali", "all", NaN, NaN, NaN, NaN, "BLOCKED: " * msg])
end

write_csv(joinpath(OUT, "calibration_summary.csv"),
          ["run", "param", "true_value", "start", "estimate_last10_mean", "se", "status"], summary)
println("Saved calibration_*.csv")
