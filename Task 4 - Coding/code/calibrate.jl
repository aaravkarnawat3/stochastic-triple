# Gradient-descent calibration of θ against measured drift velocities (paper, Sec. 3.3).
#
# The loss is L(θ) = Σ_i (v_sim(E_i; θ) − v_meas,i)². Its gradient is estimated as
# 2 (v̂_i − v_meas,i) ĝ_i, where v̂ and ĝ come from independent seed batches; with
# independent batches the product has no covariance bias. ĝ is the Rao-Blackwellised score
# with a leave-one-out baseline, which gives all seven components from one run.
#
# Each step is multiplicative (a step in log θ), scaled by the fixed constant
# L_ref = Σ v_meas², and θ is clamped to the box [lo, hi].
#
# The caller must include section4.jl and infra.jl first.

const CAL_HEADER = vcat(["iteration"], collect(PARAM_NAMES),
                        ["L_cm2s2", "L_over_Lref", "lr", "seed_base", "seed_v_field1", "seed_g_field1"],
                        ["grad_" * n for n in PARAM_NAMES], ["viol", "cap", "seconds"])

"""
    calibrate(fields, vmeas, θstart; dir, T, T0, Gs, active, valley0, iters, lr, Nv, Ng,
              seed_base, mask, lo, hi, logpath, verbose) -> (θ_final, rows, vlast)

Fields are in V/cm and velocities in cm/s. For field j at iteration `it`, the velocity batch
uses `stage_seed(seed_base, it, 7, j, 1)` and the gradient batch `stage_seed(seed_base, it, 7, j, 2)`.
Only parameters with `mask[p] == true` are updated. If `logpath` is given, the iteration
table is rewritten there after every step.
"""
function calibrate(fields, vmeas, θstart; dir, T, T0, Gs, active = ALL_ON, valley0 = 0, iters::Int,
                   lr::Float64, Nv::Int, Ng::Int, seed_base::Integer, mask = trues(7), lo, hi,
                   logpath = nothing, verbose = true)
    θ = collect(Float64, θstart)
    Lref = sum(abs2, vmeas)
    rows = Vector{Any}[]
    vlast = zeros(length(fields))

    for it in 1:iters
        L = 0.0
        g = zeros(7)
        viol = 0
        cap = 0
        t0 = time()
        for (j, E) in enumerate(fields)
            P = Params(E, dir, T, T0, Gs, active; valley0)
            rv = run_ensemble(Nv, P, θ; seed = stage_seed(seed_base, it, 7, j, 1), mode = :none, rb = false)
            rg = run_ensemble(Ng, P, θ; seed = stage_seed(seed_base, it, 7, j, 2), mode = :none, rb = true)
            vs = 100 * rv.v                       # m/s -> cm/s
            vlast[j] = vs
            L += (vs - vmeas[j])^2
            g .+= 2 * (vs - vmeas[j]) .* (100 .* rg.rb)
            viol += rv.viol + rg.viol
            cap += rv.cap + rg.cap
        end

        row = vcat(Any[it], θ, Any[L, L / Lref, lr, Int(seed_base), stage_seed(seed_base, it, 7, 1, 1),
                   stage_seed(seed_base, it, 7, 1, 2)], g, Any[viol, cap, time() - t0])
        push!(rows, row)
        if verbose
            @printf("  iter %3d  Xi_d %.4f  L/Lref %.4e  viol %d cap %d  (%.0f s)\n",
                    it, θ[1], L / Lref, viol, cap, time() - t0)
        end

        for p in 1:7
            mask[p] || continue
            θ[p] = clamp(θ[p] * exp(-lr * θ[p] * g[p] / Lref), lo[p], hi[p])
        end
        logpath === nothing || write_csv(logpath, CAL_HEADER, rows)
    end
    return θ, rows, vlast
end

"""
    final_estimate(rows, p; K = 10) -> (mean, se, ρ)

Estimate of parameter p: the mean of the last K iterates. The SE comes from the scatter of
those iterates, corrected for lag-1 autocorrelation with K_eff = K(1 − ρ)/(1 + ρ). ρ is
clamped to [0, 0.95]. (The clamp was not part of the pre-registered rule; see NOTES.md.)
"""
function final_estimate(rows, p::Int; K::Int = 10)
    K = min(K, length(rows))
    x = [Float64(r[1+p]) for r in rows[end-K+1:end]]
    m = mean(x)
    s = std(x)
    ρ = K > 3 ? clamp(cor(x[1:end-1], x[2:end]), 0.0, 0.95) : 0.0
    ρ = isnan(ρ) ? 0.0 : ρ
    Keff = K * (1 - ρ) / (1 + ρ)
    return m, s / sqrt(Keff), ρ
end

# Calibration box. Its Γ* is computed at the upper corner of the box with a 5 % margin, so
# Γ_tot ≤ Γ*/1.05 for every θ the calibration can reach, and Γ* never depends on θ.
const CAL_LO = (5.0, 0.5 * THETA0[2], 0.5 * THETA0[3], 0.5 * THETA0[4], 0.5 * THETA0[5],
                0.5 * THETA0[6], 0.5 * THETA0[7])
const CAL_HI = (15.0, 1.5 * THETA0[2], 1.5 * THETA0[3], 1.5 * THETA0[4], 1.5 * THETA0[5],
                1.5 * THETA0[6], 1.5 * THETA0[7])

cal_gamma_star(active = ALL_ON) = gamma_star(active; θmax = CAL_HI, margin = 1.05)
