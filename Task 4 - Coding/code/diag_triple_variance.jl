# Diagnostic, run after the main results (not part of the pre-registered pipeline).
# Question: why is the triple variance in silicon so much larger than that of score + baseline?
#
#   1. Break the triple W (Y − V) down per electron in the result window (T0 = 16, T = 24 ps):
#      the share of E[g²] from alternatives placed before T0, corr(Y, V), and
#      Var(Y − V) relative to Var(Y) + Var(V).
#   2. How the per-electron variances of the triple and of score + baseline, and the number
#      of candidates per electron, scale with the window (T0, T).
#   3. Check the coupling again: an alternative replayed without its event must reproduce
#      V exactly.
#
# Stage (iii), 1e4 V/cm along [001], θ = θ0. The output is a printed table.

include(joinpath(@__DIR__, "section4.jl"))
using Printf

const GS = gamma_star(ALL_ON)
const M0 = Model(THETA0)
P_of(T0, T) = Params(1e4, DIR001, T * 1e-12, T0 * 1e-12, GS)

# Per-electron W, Y, V, alternative time and gradient sample for parameter p. Also counts
# how many alternatives reproduce V exactly when replayed without their event.
function per_electron(N, P, mode, seed, p)
    W = zeros(N)
    Y = fill(NaN, N)
    V = zeros(N)
    ta = fill(NaN, N)
    g = zeros(N)
    n_id = 0
    n_alt = 0
    lk = ReentrantLock()
    Threads.@threads for i in 1:N
        rA, rB, rBp, rC, rD = streams(seed, i)
        k0, v0 = thermal_start(rA, P)
        o = electron(k0, v0, P, M0, rA, rB, copy(rBp), rC, rD; mode, rb = false, tparams = p:p)
        W[i] = o.W[p]
        V[i] = o.v
        g[i] = o.g[p]
        a = o.alt[p]
        if a !== nothing
            Y[i] = o.Y[p]
            ta[i] = a.t
            y0, _ = replay(a, P, M0, copy(rBp); insert = false)
            lock(lk) do
                n_alt += 1
                n_id += (y0 === o.v)
            end
        end
    end
    return (W = W, Y = Y, V = V, ta = ta, g = g, n_id = n_id, n_alt = n_alt)
end

println("== 1. decomposition at T0 = 16 ps, T = 24 ps (stage iii, 1e4 V/cm), N = 20000, Ξ_d and D_tK_g3 ==")
P = P_of(16.0, 24.0)
rs = run_ensemble(20_000, P, THETA0; seed = 9101, rb = true)
for (p, nm) in ((1, "Xi_d"), (4, "DtK_g3"))
    for mode in (:insert, :flip)
        d = per_electron(20_000, P, mode, mode === :insert ? 9102 : 9103, p)
        has = .!isnan.(d.Y)
        pre = has .& (d.ta .< P.T0)
        post = has .& (d.ta .>= P.T0)
        m2 = sum(abs2, d.g)
        @printf("  %-7s %-6s Var(g) %.3e | score+b Var %.3e | ratio %.1f | E[W] %.2f | alt before T0: %.0f%% of alts, %.0f%% of E[g²], mean g %.3e±%.1e | after T0: mean g %.3e±%.1e | corr(Y,V) %.3f | Var(Y−V)/(VarY+VarV) %.3f | replay identity %d/%d\n",
                nm, mode, var(d.g), var(rs.GS[p, :]), var(d.g) / var(rs.GS[p, :]), mean(d.W),
                100count(pre) / count(has), 100sum(abs2, d.g[pre]) / m2,
                sum(d.g[pre]) / 20_000, std(ifelse.(pre, d.g, 0.0)) / sqrt(20_000),
                sum(d.g[post]) / 20_000, std(ifelse.(post, d.g, 0.0)) / sqrt(20_000),
                cor(d.Y[has], d.V[has]), var(d.Y[has] .- d.V[has]) / (var(d.Y[has]) + var(d.V[has])), d.n_id, d.n_alt)
    end
end

println("\n== 2. window scaling (Ξ_d and D_tK_g3): per-electron variances and candidates per electron ==")
for (T0, T) in ((0.0, 1.0), (0.5, 2.0), (1.0, 4.0), (2.0, 10.0), (8.0, 16.0), (16.0, 24.0))
    Pw = P_of(T0, T)
    local rs = run_ensemble(10_000, Pw, THETA0; seed = 9201, rb = false)
    ri = run_ensemble(10_000, Pw, THETA0; seed = 9202, mode = :insert, rb = false, tparams = [1, 4])
    for p in (1, 4)
        vs = var(rs.GS[p, :])
        vi = var(ri.G[p, :])
        # replay cost for all 7 parameters, scaled up from the 2 replayed here
        cost_ratio = (ri.steps + ri.rsteps * 7 / 2) / rs.steps
        @printf("  T0 %4.1f T %4.1f ps | %-6s Var(score+b) %.3e  Var(insert) %.3e  var ratio %.2f  | approx 7-param cost ratio %.1f → WNV ratio %.1f\n",
                T0, T, PARAM_NAMES[p], vs, vi, vi / vs, cost_ratio, vi / vs * cost_ratio)
    end
end
