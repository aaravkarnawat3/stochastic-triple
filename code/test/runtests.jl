# Test suite, T01-T40. The tolerances and seeds were fixed before the first run (see
# outputs/PREREGISTERED_RULES.md, Amendment 2A, and NOTES.md for the few places where the
# code differs from that text).
#
# Run from the project root:
#     julia -t <n> --project=code code/test/runtests.jl
# The exit code is 1 if any test fails. Expect it to take a while: some tests simulate
# millions of toy trajectories, and T15 starts Julia twice (1 and 10 threads). 

const CODE = normpath(joinpath(@__DIR__, ".."))
const ROOT = normpath(joinpath(CODE, ".."))
include(joinpath(CODE, "section4.jl"))
include(joinpath(CODE, "toys.jl"))
include(joinpath(CODE, "infra.jl"))
include(joinpath(CODE, "calibrate.jl"))
include(joinpath(CODE, "targets.jl"))
using ForwardDiff, Printf, Statistics, Random, SHA, LinearAlgebra

# Each test is a function returning (passed::Bool, message::String).
const RESULTS = Tuple{String,Bool,String}[]
function T(f, id, desc)
    t0 = time()
    ok, msg = try
        f()
    catch e
        (false, "ERROR: " * first(sprint(showerror, e), 600))
    end
    push!(RESULTS, (id, ok, msg))
    @printf("%s %s %s | %s (%.1f s)\n", ok ? "PASS" : "FAIL", id, desc, msg, time() - t0)
    flush(stdout)
end

println("Test suite | Julia ", VERSION, " | threads ", Threads.nthreads(), " | ", Dates.now())

const ACT_I = ntuple(_ -> false, 6)
const ACT_II = ntuple(j -> j == 3, 6)
const GS1 = gamma_star(ACT_I; epsmax_eV = 4.0)
const GS2 = gamma_star(ACT_II)
const GS3 = gamma_star(ALL_ON)
const GSC = cal_gamma_star(ALL_ON)
PSi(E; T = 4e-12, T0 = 1e-12, dir = DIR001) = Params(E, dir, T, T0, GS3)
const M0 = Model(THETA0)

# θ with component p multiplied by f
pert(θ, p, f) = ntuple(i -> i == p ? θ[i] * f : θ[i], 7)

# One-sample Kolmogorov-Smirnov test against the CDF F (asymptotic p-value).
ks_p(n, D) = (l = sqrt(n) * D; l < 0.2 ? 1.0 : clamp(2sum((-1)^(j - 1) * exp(-2j^2 * l^2) for j in 1:100), 0.0, 1.0))
function ks_test(x, F)
    s = sort(x)
    n = length(s)
    D = maximum(max(i / n - F(s[i]), F(s[i]) - (i - 1) / n) for i in 1:n)
    return D, ks_p(n, D)
end

# =============================================================================
# Rates and physics
# =============================================================================

T("T01", "acoustic dΓ/dΞ_d vs ForwardDiff") do
    worst = 0.0
    θs = (THETA0, pert(THETA0, 1, 1.3), pert(THETA0, 1, 0.7), pert(THETA0, 4, 1.1))
    energies = exp.(range(log(1e-4), log(2.5), 60)) .* q0
    for θ in θs, e in energies
        ad = ForwardDiff.gradient(x -> rate_ac(e, x), collect(θ))
        all(ad[2:7] .== 0) || return (false, "nonzero AD wrt D_tK")
        worst = max(worst, abs(ad[1] - drate13(1, 1, e, θ)) / abs(ad[1]))
    end
    (worst <= 1e-12, @sprintf("max rel err %.2e over 240 points", worst))
end

T("T02", "13 rates × 7 θ vs ForwardDiff incl. ±threshold") do
    # log-spaced energies plus points just below and above every phonon energy
    grid = vcat(exp.(range(log(1e-4), log(2.5), 40)) .* q0, [h * f for h in HW for f in (1 - 1e-6, 1 + 1e-6)])
    worst = 0.0
    n = 0
    for θ in (THETA0, pert(THETA0, 5, 1.2)), j in 1:13, e in grid
        ad = ForwardDiff.gradient(x -> rate13(j, e, x), collect(θ))
        for p in 1:7
            hand = drate13(j, p, e, θ)
            n += 1
            if hand == 0
                ad[p] == 0 || return (false, "j=$j p=$p eps=$(e/q0): AD $(ad[p]) vs hand 0")
            else
                worst = max(worst, abs(ad[p] - hand) / abs(hand))
            end
        end
    end
    (worst <= 1e-12, @sprintf("%d comparisons, max rel err %.2e", n, worst))
end

T("T03", "emission rate = 0 below ħω") do
    for i in 1:6
        for e in (0.0, 0.5HW[i], HW[i] * (1 - 1e-9), HW[i])
            rate_em(i, e, THETA0) == 0 || return (false, "mode $i eps $e nonzero")
        end
        rate_em(i, HW[i] * (1 + 1e-6), THETA0) > 0 || return (false, "mode $i zero above threshold")
        c = zeros(13)
        thresholds!(c, HW[i] * (1 - 1e-9), M0)
        c[2i] == c[2i-1] || return (false, "cumulative table adds emission below threshold, mode $i")
    end
    (true, "6 modes: 0 at and below ħω, > 0 at ħω(1+1e-6)")
end

T("T04", "Kane velocity = (1/ħ)∂ε/∂k") do
    rng = Xoshiro(404)
    worst = 0.0
    for _ in 1:100, v in 1:6
        k = randn(rng, 3) .* 1e9
        ad = ForwardDiff.gradient(x -> ekin(x[1], x[2], x[3], v), k) ./ hbar
        vel = velocity(k, v)
        worst = max(worst, maximum(abs.(collect(vel) .- ad)) / maximum(abs.(ad)))
        d = normalize(randn(rng, 3))
        err = abs(vdir(k, v, ekin(k, v), d) - dot(collect(vel), d))
        err <= 1e-10 * norm(collect(vel)) || return (false, "vdir mismatch")
    end
    (worst <= 1e-10, @sprintf("600 states, max rel err %.2e", worst))
end

T("T05", "Γ_tot ≤ Γ* on the full energy grid") do
    worst = 0.0
    c = zeros(13)
    for (act, Gs, em) in ((ACT_I, GS1, 4.0), (ACT_II, GS2, 2.5), (ALL_ON, GS3, 2.5))
        # θ0 and every FD point used in the checks
        θs = [THETA0; [pert(THETA0, p, f) for p in 1:7 for f in (0.95, 1.05, 0.98, 1.02)]]
        for θ in θs
            M = Model(θ, act)
            for e in range(0, em, 4001)
                worst = max(worst, thresholds!(c, e * q0, M) / Gs)
            end
        end
    end
    Mc = Model(CAL_HI, ALL_ON)
    wc = maximum(thresholds!(c, e * q0, Mc) for e in range(0, 2.5, 4001)) / GSC
    (worst <= 1 && wc <= 1,
     @sprintf("max Γtot/Γ* = %.4f (stages, θ0 and FD points); calibration box corner %.4f", worst, wc))
end

T("T06", "Γ* and candidate clock unchanged when θ perturbed") do
    P = PSi(1e4)
    n = 0
    for i in 1:50
        rA, rB, rBp, rC, rD = streams(606, i)
        k0, v0 = thermal_start(rA, P)
        ref = nothing
        refA = nothing
        for θ in (THETA0, pert(THETA0, 1, 1.1), pert(THETA0, 4, 0.9), pert(THETA0, 5, 1.2),
                  ntuple(j -> THETA0[j] * 1.05, 7))
            a = copy(rA)
            o = electron(k0, v0, P, Model(θ), a, copy(rB), copy(rBp), copy(rC), copy(rD); rb = false)
            if ref === nothing
                ref = o.steps
                refA = a
            else
                (o.steps == ref && a == refA) || return (false, "electron $i: candidate clock changed with θ")
                n += 1
            end
        end
    end
    (gamma_star(ALL_ON) === GS3, "Γ* has no θ argument; $n perturbed runs share the candidate count and stream-A state")
end

T("T07", "f-type → perpendicular axis; g-type → opposite valley") do
    axis(v) = (v + 1) >> 1
    for v in 1:6, i in 1:6
        seen = Set{Int}()
        for u3 in range(0, 0.9999, 41)
            k = zeros(3)
            vn = iv_u!(k, v, 0.1q0, 2i - 1, 0.3, 0.7, u3)
            push!(seen, vn)
            if MODES[i].ftype
                axis(vn) != axis(v) || return (false, "f mode $i from valley $v to same axis")
            else
                (vn == OPP[v] && axis(vn) == axis(v) && vn != v) || return (false, "g mode $i from $v to $vn")
            end
        end
        MODES[i].ftype && (seen == Set(PERP[v]) || return (false, "f mode $i from $v reaches $(sort(collect(seen)))"))
    end
    (true, "6 valleys × 6 modes × 41 u3: f → 4 perpendicular valleys, g → opposite valley")
end

T("T08", "ε' = ε ± ħω at every scatter") do
    rng = Xoshiro(808)
    worst = 0.0
    nforced = 0
    ntraj = 0
    relerr(a, b) = abs(a - b) / max(abs(b), 1e-3q0)

    # forced events at random energies
    for _ in 1:200
        v = rand(rng, 1:6)
        e = (0.001 + rand(rng)) * q0
        for jc in 1:12
            i = (jc + 1) >> 1
            iseven(jc) && e <= HW[i] && continue
            k = zeros(3)
            vn = iv_u!(k, v, e, jc, rand(rng), rand(rng), rand(rng))
            worst = max(worst, relerr(ekin(k, vn), iseven(jc) ? e - HW[i] : e + HW[i]))
            nforced += 1
        end
        k = zeros(3)
        iso_u!(k, v, e, rand(rng), rand(rng))
        worst = max(worst, relerr(ekin(k, v), e))
        nforced += 1
    end

    # every real event along 200 simulated trajectories
    P = PSi(1e4)
    for n in 1:200
        rA, rB, _, _, _ = streams(808, n)
        k0, v = thermal_start(rA, P)
        k = [k0...]
        t = 0.0
        c = zeros(13)
        while true
            tn = min(t + randexp(rA) / P.Gs, P.T)
            _, ee, _ = flight!(k, v, P, t, tn)
            t = tn
            t >= P.T && break
            thresholds!(c, ee, M0)
            v, evt, jc = step_u!(k, v, ee, c, rand(rA) * P.Gs, rB)
            evt == 0 && continue
            i = (jc + 1) >> 1
            target = evt == 2 ? ee : (iseven(jc) ? ee - HW[i] : ee + HW[i])
            worst = max(worst, relerr(ekin(k, v), target))
            ntraj += 1
        end
    end
    (worst <= 1e-9, @sprintf("%d forced + %d trajectory scatters, max rel err %.2e", nforced, ntraj, worst))
end

# zero-field run shared by T09 and T10
const ZF = let P0 = Params(0.0, DIR001, 4e-12, 1e-12, GS3), N = 20_000
    ends = zeros(N)
    vs = zeros(N)
    Threads.@threads for i in 1:N
        rA, rB, rBp, rC, rD = streams(13, i)
        k0, v0 = thermal_start(rA, P0)
        o = electron(k0, v0, P0, M0, rA, rB, rBp, rC, rD; rb = false)
        ends[i] = o.eps_end
        vs[i] = o.v
    end
    (ends = ends, vs = vs)
end

T("T09", "zero-field energies KS vs Kane–Maxwell") do
    # CDF of g(ε) exp(−ε/kT) by the trapezoid rule
    e = range(0, 40kT, 40_001)
    f = gse.(e) .* exp.(-e ./ kT)
    F = cumsum(vcat(0.0, 0.5 .* (f[1:end-1] .+ f[2:end]) .* step(e)))
    F ./= F[end]
    Fx(x) = x >= e[end] ? 1.0 : (j = 1 + floor(Int, x / step(e)); F[j] + (F[j+1] - F[j]) * (x / step(e) - (j - 1)))
    D, p = ks_test(ZF.ends, Fx)
    (p > 0.05, @sprintf("N = %d, KS D = %.4f, p = %.3f", length(ZF.ends), D, p))
end

T("T10", "zero-field drift = 0 within 3 SE") do
    m = mean(ZF.vs)
    s = se_of(ZF.vs)
    (abs(m) < 3s, @sprintf("mean %.3e m/s, SE %.3e, z = %.2f", m, s, m / s))
end

T("T11", "free flight Δk = (eE/ħ)Δt·dir") do
    rng = Xoshiro(1101)
    worst = 0.0
    worstI = 0.0
    for dir in (DIR001, DIR111), _ in 1:50
        P = Params(1e4, dir, 1e-12, 0.0, GS3)
        v = rand(rng, 1:6)
        k = randn(rng, 3) .* 5e8
        k0 = copy(k)
        τ = 1e-13
        _, _, I = flight!(k, v, P, 0.0, τ)
        dk = k .- k0
        ex = [P.gk * dir[j] * τ for j in 1:3]
        worst = max(worst, maximum(abs.(dk .- ex)) / norm(ex))
        # ∫ v·dir dt against Simpson's rule on 2001 points
        s = range(0, τ, 2001)
        f = [vdir(kat(Tuple(k0), P, x), v, ekin(kat(Tuple(k0), P, x), v), dir) for x in s]
        Iq = step(s) / 3 * (f[1] + f[end] + 4sum(f[2:2:end-1]) + 2sum(f[3:2:end-2]))
        worstI = max(worstI, abs(I - Iq) / abs(Iq))
    end
    (worst <= 1e-12 && worstI <= 1e-6, @sprintf("max rel Δk err %.2e; ∫v·dir vs quadrature %.2e", worst, worstI))
end

# =============================================================================
# Random streams and coupling
# =============================================================================

T("T12", "stream B advances 3 draws per candidate (nulls included)") do
    for dir in (DIR001, DIR111), i in 1:100
        P = PSi(1e4; dir)
        rA, rB, _, _, _ = streams(40, i)
        k0, v = thermal_start(rA, P)
        rBc = copy(rB)
        k = [k0...]
        t = 0.0
        c = zeros(13)
        Mc = 0                     # number of candidates
        while true
            tn = min(t + randexp(rA) / P.Gs, P.T)
            _, ee, _ = flight!(k, v, P, t, tn)
            t = tn
            t >= P.T && break
            thresholds!(c, ee, M0)
            v, _, _ = step_u!(k, v, ee, c, rand(rA) * P.Gs, rB)
            Mc += 1
        end
        for _ in 1:(3Mc)
            rand(rBc)
        end
        rB == rBc || return (false, "electron $i: B not advanced by 3·$Mc")
    end
    (true, "200 electrons (both field directions)")
end

# Replaying an alternative without its event must give back V bit-for-bit.
function replay_identity(mode, seed)
    P = PSi(1e4)
    n = 0
    for i in 1:200
        rA, rB, rBp, rC, rD = streams(seed, i)
        k0, v0 = thermal_start(rA, P)
        o = electron(k0, v0, P, M0, rA, rB, copy(rBp), rC, rD; mode)
        for p in 1:7
            a = o.alt[p]
            a === nothing && continue
            y, _ = replay(a, P, M0, copy(rBp); insert = false)
            y === o.v || return (false, "electron $i parameter $p: replay $(y) vs V $(o.v)")
            n += 1
        end
    end
    (n >= 100, "$n alternatives over 7 parameters reproduce V bit-for-bit")
end
T(() -> replay_identity(:flip, 77), "T13", "flip replay identity, bit-for-bit")
T(() -> replay_identity(:insert, 78), "T14", "insertion replay identity, bit-for-bit")

const T15_SCRIPT = """
include(joinpath("$(escape_string(CODE))", "section4.jl")); using SHA
P = Params(1e4, DIR001, 4e-12, 1e-12, gamma_star(ALL_ON))
a = run_ensemble(300, P, THETA0; seed = 1501, mode = :flip); b = run_ensemble(300, P, THETA0; seed = 1502, mode = :insert)
f = run_fd(100, P, THETA0, 0.05; seed = 1503)
println("HASH ", bytes2hex(sha256(reinterpret(UInt8, vcat(a.V, vec(a.G), vec(a.GS), vec(a.GR), b.V, vec(b.G), vec(f.D))))))
"""
T("T15", "identical output with 1 and 10 threads") do
    path = joinpath(mktempdir(), "t15.jl")
    write(path, T15_SCRIPT)
    hs = String[]
    for nt in (1, 10)
        out = read(`$(Base.julia_cmd()) -t $nt --project=$CODE $path`, String)
        m = match(r"HASH ([0-9a-f]+)", out)
        m === nothing && return (false, "no hash from -t $nt")
        push!(hs, m.captures[1])
    end
    # and the same again in this process
    P = Params(1e4, DIR001, 4e-12, 1e-12, gamma_star(ALL_ON))
    a = run_ensemble(300, P, THETA0; seed = 1501, mode = :flip)
    b = run_ensemble(300, P, THETA0; seed = 1502, mode = :insert)
    f = run_fd(100, P, THETA0, 0.05; seed = 1503)
    hin = bytes2hex(sha256(reinterpret(UInt8, vcat(a.V, vec(a.G), vec(a.GS), vec(a.GR), b.V, vec(b.G), vec(f.D)))))
    (hs[1] == hs[2] == hin,
     "t1 $(first(hs[1], 12)) t10 $(first(hs[2], 12)) in-process(t$(Threads.nthreads())) $(first(hin, 12))")
end

T("T16", "same seed → bit-identical output") do
    P = PSi(1e4)
    runs() = (run_ensemble(400, P, THETA0; seed = 16, mode = :flip),
              run_ensemble(400, P, THETA0; seed = 17, mode = :insert),
              run_fd(100, P, THETA0, 0.02; seed = 18))
    r1 = runs()
    r2 = runs()
    same = isequal(r1[1].V, r2[1].V) && isequal(r1[1].G, r2[1].G) && isequal(r1[1].GS, r2[1].GS) &&
           isequal(r1[1].GR, r2[1].GR) && isequal(r1[2].G, r2[2].G) && isequal(r1[2].W, r2[2].W) &&
           isequal(r1[3].D, r2[3].D)
    (same, "flip, insert and FD arrays identical on repeat")
end

T("T17", "inserted-event streams do not touch the primal path") do
    P = PSi(1e4)
    for i in 1:100
        rA, rB, rBp, rC, rD = streams(17, i)
        k0, v0 = thermal_start(rA, P)
        _, _, xBp, xC, xD = streams(17 + 999, i)          # unrelated B', C and D streams
        base = electron(k0, v0, P, M0, copy(rA), copy(rB), copy(rBp), copy(rC), copy(rD); mode = :none)
        for (mode, s3, s4, s5) in ((:insert, xBp, xC, xD), (:flip, xBp, xC, xD), (:insert, rBp, rC, xD))
            o = electron(k0, v0, P, M0, copy(rA), copy(rB), copy(s3), copy(s4), copy(s5); mode)
            same = o.v === base.v && o.S == base.S && o.SRB == base.SRB && o.steps == base.steps
            same || return (false, "electron $i mode $mode")
        end
    end
    (true, "100 electrons × 3 stream substitutions: V, S, S_RB, candidates bit-identical")
end

# =============================================================================
# Toy models (Rungs 1 and 2) and the reference variance table
# =============================================================================

T("T18", "naive ForwardDiff on Rung 1 returns exactly 0") do
    d = ForwardDiff.derivative(x -> rung1_naive(x, 2.0, 4.0, 100_000), 2.0)
    (d === 0.0, "derivative = $d (exact gradient is T = 2)")
end

# Rung 1 at θ = T = 2 for five values of Γ*/θ, and Rung 2 at θ = 2, a = 3 for three.
const RATIOS = (1.05, 1.25, 2.5, 5.0, 10.0)
const R1 = Dict(r => rung1(2.0, 2.0, 2.0r, 1_000_000; seed = 100 + j) for (j, r) in enumerate(RATIOS))
const R2 = Dict(r => rung2(2.0, 3.0, 2.0r, 400_000; seed = 200 + j) for (j, r) in enumerate((1.05, 2.5, 10.0)))

# half a unit in the last printed digit of a table entry
halfunit(s) = (i = findfirst('.', s); 0.5 * 10.0^(-(i === nothing ? 0 : length(s) - i)))

# Reference per-trajectory variances (as printed, so their rounding is known).
const TAB1 = Dict(1.05 => Dict(:score => "434", :score_b => "89", :rb => "33", :flip => "20", :insertion => "0"),
                  2.5 => Dict(:score => "46", :score_b => "12", :rb => "33", :flip => "0.67", :insertion => "0"),
                  10.0 => Dict(:score => "35", :score_b => "9.5", :rb => "33", :flip => "0.11", :insertion => "0"))
const TAB2 = Dict(1.05 => Dict(:score => "75.8", :flip_summed => "25.8", :ins_pruned => "3.8", :ins_int => "2.8"),
                  2.5 => Dict(:score => "9.8", :flip_summed => "3.7", :ins_pruned => "4.1", :ins_int => "2.9"),
                  10.0 => Dict(:score => "7.7", :flip_summed => "2.9", :ins_pruned => "3.9", :ins_int => "2.8"))

T("T19", "Rung 1 means = 2 within 3 SE, all estimators") do
    msgs = String[]
    ok = true
    for r in (1.05, 2.5, 10.0), k in (:score, :score_b, :rb, :flip, :insertion)
        x = R1[r][k]
        m = mean(x)
        s = se_of(x)
        good = k == :insertion ? m == 2.0 : abs(m - 2) <= 3s
        ok &= good
        push!(msgs, @sprintf("%s@%g %.4f±%.4f", k, r, m, s))
    end
    (ok, join(msgs, "; "))
end

# Compare sample variances with the table: within 3√2 SE plus the rounding of the entry.
function table_test(D, TAB, r, keys)
    msgs = String[]
    ok = true
    for k in keys
        v, s = var_se(D[r][k])
        tab = parse(Float64, TAB[r][k])
        good = TAB[r][k] == "0" ? v == 0.0 : abs(v - tab) <= 3sqrt(2) * s + halfunit(TAB[r][k])
        ok &= good
        push!(msgs, @sprintf("%s %.4g±%.2g (table %s)%s", k, v, s, TAB[r][k], good ? "" : " MISS"))
    end
    (ok, join(msgs, "; "))
end
for (id, r) in (("T20", 1.05), ("T21", 2.5), ("T22", 10.0))
    T(() -> table_test(R1, TAB1, r, (:score, :score_b, :rb, :flip, :insertion)), id,
      "Rung 1 variances at Γ*/θ = $r vs Appendix")
end

T("T23", "Rung 1 variance laws: score 33+40/(Γ*−2), flip T/(Γ*−θ)") do
    msgs = String[]
    ok = true
    for r in RATIOS
        Gs = 2.0r
        for (k, law) in ((:score, 33 + 40 / (Gs - 2)), (:flip, 2 / (Gs - 2)))
            v, s = var_se(R1[r][k])
            good = abs(v - law) <= 3s
            ok &= good
            push!(msgs, @sprintf("%s@%g %.4g vs %.4g (z %+.2f)", k, r, v, law, (v - law) / s))
        end
    end
    (ok, join(msgs, "; "))
end

T("T24", "insertion triple = T on every Rung 1 trajectory") do
    n = sum(length(R1[r][:insertion]) for r in RATIOS)
    (all(all(==(2.0), R1[r][:insertion]) for r in RATIOS), "$n trajectories, all exactly 2.0")
end

T("T25", "Rung 2 means = −0.75 within 3 SE") do
    msgs = String[]
    ok = true
    for r in (1.05, 2.5, 10.0), k in (:score, :rb, :flip_pruned, :flip_summed, :ins_pruned, :ins_int)
        x = R2[r][k]
        m = mean(x)
        s = se_of(x)
        good = abs(m + 0.75) <= 3s
        ok &= good
        push!(msgs, @sprintf("%s@%g %+.4f (z %+.2f)", k, r, m, (m + 0.75) / s))
    end
    (ok, join(msgs, "; "))
end

T("T26", "Rung 2 variances vs Appendix") do
    out = [table_test(R2, TAB2, r, (:score, :flip_summed, :ins_pruned, :ins_int)) for r in (1.05, 2.5, 10.0)]
    # the pruned flip is not in the table; report it next to its exact variance
    pr = join([@sprintf("flip_pruned@%g %.4g (law %.4g)", r, var_se(R2[r][:flip_pruned])[1],
                        rung2_exact_var(2.0, 3.0, 2.0r)[:flip_pruned]) for r in (1.05, 2.5, 10.0)], "; ")
    (all(first.(out)), join(last.(out), " | ") * " | info: " * pr)
end

T("T27", "score-only optimal Γ* = 3.56") do
    # Var(score) = K + C/(Γ* − θ) and cost ∝ Γ*, so Γ*_opt = θ + sqrt(Cθ/K)
    θ = 2.0
    an = θ + sqrt(40θ / 33)
    G = [2.0r for r in RATIOS]
    vs = [var_se(R1[r][:score]) for r in RATIOS]
    X = hcat(ones(5), 1 ./ (G .- θ))
    w = 1 ./ last.(vs) .^ 2
    Wm = Diagonal(w)
    C = inv(X' * Wm * X)
    β = C * X' * Wm * first.(vs)
    f(b) = θ + sqrt(b[2] * θ / b[1])
    gr = ForwardDiff.gradient(f, β)
    se = sqrt(gr' * C * gr)
    ok = round(an, digits = 2) == 3.56 && abs(f(β) - 3.56) <= 3se + 0.005
    (ok, @sprintf("analytic %.4f; MC fit K = %.2f, C = %.2f → Γ*_opt = %.3f ± %.3f", an, β[1], β[2], f(β), se))
end

# =============================================================================
# Silicon estimators, FD and calibration
# =============================================================================

const SI_INS = run_ensemble(20_000, PSi(1e4), THETA0; seed = 2801, mode = :insert)
T("T28", "mean insertion weight W = ∫Γ'_tot dt within 3 SE") do
    msgs = String[]
    ok = true
    for p in 1:7
        d = SI_INS.W[p, :] .- (2 / THETA0[p]) .* SI_INS.I[p, :]
        z = mean(d) / se_of(d)
        ok &= abs(z) <= 3
        push!(msgs, @sprintf("%s z %+.2f", PARAM_NAMES[p], z))
    end
    (ok, join(msgs, "; "))
end

T("T29", "insertion times KS (probability-integral transform)") do
    # Map each chosen insertion to a uniform via its position in the cumulative weight.
    P = PSi(1e4)
    urng = Xoshiro(29011)
    u = Float64[]
    for i in 1:5000
        rA, rB, rBp, rC, rD = streams(2901, i)
        k0, v0 = thermal_start(rA, P)
        tr = Tuple{Float64,Float64}[]
        o = electron(k0, v0, P, M0, rA, rB, rBp, rC, rD; mode = :insert, rb = false, tparams = 1:1, trace = tr)
        a = o.alt[1]
        a === nothing && continue
        j = findfirst(x -> x[1] == a.t, tr)
        W = sum(last, tr)
        push!(u, (sum(last, tr[1:j-1]; init = 0.0) + rand(urng) * tr[j][2]) / W)
    end
    D, p = ks_test(u, identity)
    (p > 0.01, @sprintf("%d chosen insertions, KS D = %.4f, p = %.3f", length(u), D, p))
end

const SI_FLIP = run_ensemble(20_000, PSi(1e4), THETA0; seed = 3001, mode = :flip)
const SI_INS2 = run_ensemble(20_000, PSi(1e4), THETA0; seed = 3002, mode = :insert)
T("T30", "flip and insertion triples agree within 3 SE") do
    msgs = String[]
    ok = true
    for p in 1:7
        z = (SI_FLIP.triple[p] - SI_INS2.triple[p]) / sqrt(SI_FLIP.se_triple[p]^2 + SI_INS2.se_triple[p]^2)
        ok &= abs(z) <= 3
        push!(msgs, @sprintf("%s z %+.2f", PARAM_NAMES[p], z))
    end
    (ok, join(msgs, "; "))
end

T("T31", "RB and score same mean on Rung 1") do
    msgs = String[]
    ok = true
    for r in RATIOS
        d = R1[r][:score] .- R1[r][:rb]
        z = mean(d) / se_of(d)
        ok &= abs(z) <= 3
        push!(msgs, @sprintf("Γ*/θ=%g z %+.2f", r, z))
    end
    (ok, join(msgs, "; "))
end

T("T32", "split-batch loss gradient unbiased (toy)") do
    # Loss (E[N] − vm)² on Rung 1. Using v̂ and ĝ from independent batches is unbiased;
    # using the same batch is not (reported for information).
    θ, Tt, Gs, vm, m, R = 2.0, 2.0, 5.0, 3.0, 4, 200_000
    rng = Xoshiro(3201)
    rngC = Xoshiro(3202)
    gs = zeros(R)
    gsame = zeros(R)
    batch() = (x = [rung1_traj(θ, Tt, Gs, rng, rngC) for _ in 1:m]; (mean(first.(x)), mean(xi[1] * xi[3] for xi in x)))
    for i in 1:R
        vA, gA = batch()
        vB, gB = batch()
        gs[i] = 2(vA - vm) * gB
        gsame[i] = 2(vA - vm) * gA
    end
    ex = 2(θ * Tt - vm) * Tt
    z = (mean(gs) - ex) / se_of(gs)
    zs = (mean(gsame) - ex) / se_of(gsame)
    (abs(z) <= 3,
     @sprintf("exact %.3f; split %.4f (z %+.2f); same-batch %.4f (z %+.2f, info)", ex, mean(gs), z, mean(gsame), zs))
end

T("T33", "FD at two step sizes agree within SE") do
    f5 = run_fd(5000, PSi(1e4), THETA0, 0.05; seed = 3301)
    f2 = run_fd(5000, PSi(1e4), THETA0, 0.02; seed = 3302)
    msgs = String[]
    ok = true
    for p in 1:7
        z = (f5.grad[p] - f2.grad[p]) / sqrt(f5.se[p]^2 + f2.se[p]^2)
        ok &= abs(z) <= 3
        push!(msgs, @sprintf("%s z %+.2f", PARAM_NAMES[p], z))
    end
    (ok, join(msgs, "; "))
end

T("T34", "a perturbation before T0 still changes v after T0") do
    P = Params(1e4, DIR001, 4e-12, 2e-12, GS3)
    msgs = String[]
    ok = true
    for (mode, seed) in ((:flip, 3401), (:insert, 3402))
        n = 0
        nch = 0
        for i in 1:2000
            rA, rB, rBp, rC, rD = streams(seed, i)
            k0, v0 = thermal_start(rA, P)
            o = electron(k0, v0, P, M0, rA, rB, rBp, rC, rD; mode, rb = false)
            for p in 1:7
                a = o.alt[p]
                (a === nothing || a.t >= P.T0) && continue
                n += 1
                nch += o.Y[p] != o.v
            end
        end
        ok &= n >= 50 && nch / n >= 0.5
        push!(msgs, @sprintf("%s: %d alternatives before T0, %.1f %% change V", mode, n, 100nch / max(n, 1)))
    end
    (ok, join(msgs, "; "))
end

T("T35", "CRN-FD uses identical streams for +h and −h") do
    P = PSi(1e4)
    Mp = Model(pert(THETA0, 1, 1.05))
    Mm = Model(pert(THETA0, 1, 0.95))
    for i in 1:200
        rA, rB, rBp, rC, rD = streams(35, i)
        k0, v0 = thermal_start(rA, P)
        a, b = fd_pair(k0, v0, P, M0, M0, rA, rB, rBp, rC, rD)
        (a.v === b.v && a.steps == b.steps) || return (false, "h = 0 pair differs, electron $i")
        c, d = fd_pair(k0, v0, P, Mp, Mm, rA, rB, rBp, rC, rD)
        c.steps == d.steps || return (false, "±h candidate counts differ, electron $i")
    end
    (true, "200 electrons: h = 0 pairs bit-identical; ±h pairs share the candidate clock")
end

# =============================================================================
# Pipeline: CSV files, hashes, status files, Canali data and calibration
# =============================================================================

T("T36", "output CSVs round-trip with no column shift") do
    tmp = mktempdir()
    p = joinpath(tmp, "x.csv")
    rows = [Any["[19, 20] ps", 1.5, "say \"hi\"", 3], Any["a,b,c", -2.25e-7, "", 0]]
    write_csv(p, ["w", "x", "y", "z"], rows)
    h, back = read_csv(p)
    good = h == ["w", "x", "y", "z"] && back[1]["w"] == "[19, 20] ps" && back[1]["y"] == "say \"hi\"" &&
           back[2]["w"] == "a,b,c"

    # every CSV in outputs/ and data/ must also parse with Python's csv module
    files = filter(f -> endswith(f, ".csv"), readdir(joinpath(ROOT, "outputs"); join = true))
    push!(files, p)
    append!(files, filter(f -> endswith(f, ".csv"), readdir(joinpath(ROOT, "data"); join = true)))
    py = """
import csv, sys
bad = []
for f in sys.argv[1:]:
    rows = [r for r in csv.reader(l for l in open(f, newline='') if l.strip() and not l.startswith('#'))]
    n = len(rows[0])
    bad += [f + ':' + str(i + 1) for i, r in enumerate(rows) if len(r) != n]
print('BAD' if bad else 'OK', len(sys.argv) - 1, ';'.join(bad[:5]))
"""
    out = strip(read(`python3 -I -c $py $files`, String))
    for f in files
        read_csv(f)
    end
    (good && startswith(out, "OK"), "synthetic round-trip ok=$good; python csv: $out")
end

T("T37", "hash check FAILS when a code file is modified") do
    tmp = mktempdir()
    mkpath(joinpath(tmp, "code"))
    f = joinpath(tmp, "code", "section4.jl")
    cp(joinpath(CODE, "section4.jl"), f)
    man = joinpath(tmp, "manifest.txt")
    write_manifest(man, tmp, ["code/section4.jl"])
    ok1, _ = verify_manifest(man, tmp)
    open(f, "a") do io
        write(io, " ")
    end
    ok2, lines = verify_manifest(man, tmp)
    threw = try
        audit_integrity(man, tmp; io = devnull)
        false
    catch
        true
    end
    m = match(r"expected ([0-9a-f]+)… actual ([0-9a-f]+)…", lines[1])
    (ok1 && !ok2 && threw && m !== nothing && m.captures[1] != m.captures[2],
     "unmodified: pass; modified: " * strip(lines[1]))
end

T("T38", "SUMMARY, rule_status, LaTeX and status line agree") do
    rules = [Rule("A_RULE", "d", "m, with comma", "t", "PASS", "s"), Rule("B_RULE", "d", "x | y", "≤ 3", "FAIL", "s"),
             Rule("C_RULE", "d", "—", "t", "UNRESOLVED", "s"), Rule("D_RULE", "d", "m", "t", "BLOCKED", "s")]
    o = mktempdir()
    l = mktempdir()
    line = write_status_outputs(rules, o, l)
    csv, md, tex, first = read_back_statuses(o, l)
    good = all(csv[r.id] == md[r.id] == tex[r.id] == r.status for r in rules) && first == line == status_line(rules)
    msg = "synthetic table agrees=$good"

    # the real outputs, and the status line at the end of the latest run log
    if isfile(joinpath(ROOT, "outputs", "rule_status.csv"))
        c2, m2, t2, f2 = read_back_statuses(joinpath(ROOT, "outputs"), joinpath(ROOT, "latex"))
        real = all(c2[k] == get(m2, k, "") == get(t2, k, "") for k in keys(c2))
        logdir = joinpath(ROOT, "outputs", "logs")
        logs = sort(filter(f -> startswith(f, "run_") && endswith(f, ".log"), readdir(logdir)))
        logline = f2
        if !isempty(logs)
            ll = filter(x -> startswith(x, "OVERALL STATUS"), readlines(joinpath(logdir, logs[end])))
            logline = isempty(ll) ? "" : ll[end]
        end
        real &= logline == f2
        good &= real
        msg *= "; real outputs agree=$real ($(length(c2)) rules)"
    end
    (good, msg)
end

T("T39", "Canali validator rejects bad CSVs; every row traces to its source") do
    real = joinpath(ROOT, "data", "canali_300K.csv")
    lines = readlines(real)
    tmp = mktempdir()
    mk(name, ls) = (p = joinpath(tmp, name); write(p, join(ls, "\n") * "\n"); p)
    cases = ["header-only" => mk("a.csv", lines[1:1]),
             "column-shift" => mk("b.csv", vcat(lines[1:1],
                                                [replace(l, "Fig. 1(a) 300 K electrons" => "Fig. 1(a), 300 K electrons")
                                                 for l in lines[2:end]])),
             "5 rows" => mk("c.csv", lines[1:6]),
             "direction UNKNOWN" => mk("d.csv", vcat(lines[1:1], [replace(l, "<111>" => "UNKNOWN") for l in lines[2:end]])),
             "untraceable row" => mk("e.csv", vcat(lines[1:1],
                                                   [replace(lines[2], r"^(C01,[^,]+,)([^,]+)" => s"\g<1>9.999e+09")],
                                                   lines[3:end]))]
    res = String[]
    for (nm, p) in cases
        _, ok, msg = Targets.load_canali(p)
        ok && return (false, "accepted bad file: $nm")
        push!(res, "$nm rejected")
    end
    pts, ok, msg = Targets.load_canali(real)
    (ok && length(pts) >= 6, join(res, "; ") * "; real file: " * msg)
end

T("T40", "calibration recovers a known synthetic Ξ_d within its SE") do
    # small version of the synthetic calibration: stage (i), one valley, three fields
    fields = [1e3, 2e3, 3e3]
    mk(E) = Params(E, DIR001, 4e-12, 1e-12, GS1, ACT_I; valley0 = 1, epsmax = 4.0q0)
    tg = [run_ensemble(20_000, mk(E), THETA0; seed = stage_seed(4001, 0, 7, j, 9), rb = false)
          for (j, E) in enumerate(fields)]
    vm = [100r.v for r in tg]
    sevm = [100r.se_v for r in tg]
    θs = pert(THETA0, 1, 12 / 9)
    θf, rows, _ = calibrate(fields, vm, θs; dir = DIR001, T = 4e-12, T0 = 1e-12, Gs = GS1, active = ACT_I,
                            valley0 = 1, iters = 20, lr = 0.06, Nv = 2000, Ng = 2000, seed_base = 4002,
                            lo = CAL_LO, hi = CAL_HI, verbose = false)
    Ξ, se_it, ρ = final_estimate(rows, 1; K = 10)
    g = [100run_ensemble(5000, mk(E), pert(THETA0, 1, Ξ / 9); seed = stage_seed(4003, 0, 7, j, 9)).rb[1]
         for (j, E) in enumerate(fields)]
    se_t = sqrt(sum(g .^ 2 .* sevm .^ 2)) / sum(g .^ 2)
    se = sqrt(se_it^2 + se_t^2)
    (abs(Ξ - 9) <= 3se,
     @sprintf("start 12.0 → Ξ̂ = %.4f ± %.4f (iterates %.4f, ρ %.2f; target %.4f); |Ξ̂−9|/SE = %.2f",
              Ξ, se, se_it, ρ, se_t, abs(Ξ - 9) / se))
end

# =============================================================================
# Summary
# =============================================================================

npass = count(r -> r[2], RESULTS)
println("\nTEST SUITE SUMMARY: $npass/$(length(RESULTS)) PASS (threads = $(Threads.nthreads()))")
for r in RESULTS
    r[2] || println("  FAILED: ", r[1], " | ", r[3])
end
npass == length(RESULTS) || exit(1)
