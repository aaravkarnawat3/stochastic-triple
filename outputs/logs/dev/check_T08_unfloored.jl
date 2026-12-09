# Development check, not a result run.
# T08 as worded in Amendment 2A ("ε' = ε ± ħω ... rel <= 1e-9"): the plain relative error
# |ε' − target| / |target|, without the 1 meV floor on the denominator that the suite's T08 uses.
# Same seeds, forced processes and trajectories as T08 in code/test/runtests.jl; both metrics are printed.
#
# Usage (from the project folder): julia --project=code outputs/logs/dev/check_T08_unfloored.jl
const CODE = joinpath(pwd(), "code"); include(joinpath(CODE, "section4.jl")); using Printf, Random, SHA
println("check_T08_unfloored | ", Base.Libc.strftime("%Y-%m-%dT%H:%M:%SZ", time()), " | script sha256 ", bytes2hex(open(sha256, @__FILE__)))
const GS3 = gamma_star(ALL_ON); PSi(E; T = 4e-12, T0 = 1e-12, dir = DIR001) = Params(E, dir, T, T0, GS3); const M0 = Model(THETA0)
let rng = Xoshiro(808), wf = 0.0, wp = 0.0, nforced = 0, ntraj = 0
    upd(a, b) = (wf = max(wf, abs(a - b) / max(abs(b), 1e-3q0)); wp = max(wp, abs(a - b) / abs(b)))
    for _ in 1:200
        v = rand(rng, 1:6); e = (0.001 + rand(rng)) * q0
        for jc in 1:12
            i = (jc + 1) >> 1
            iseven(jc) && e <= HW[i] && continue
            k = zeros(3); vn = iv_u!(k, v, e, jc, rand(rng), rand(rng), rand(rng))
            upd(ekin(k, vn), iseven(jc) ? e - HW[i] : e + HW[i]); nforced += 1
        end
        k = zeros(3); iso_u!(k, v, e, rand(rng), rand(rng)); upd(ekin(k, v), e); nforced += 1
    end
    P = PSi(1e4)
    for n in 1:200
        rA, rB, _, _, _ = streams(808, n); k0, v = thermal_start(rA, P); k = [k0...]; t = 0.0; c = zeros(13)
        while true
            tn = min(t + randexp(rA) / P.Gs, P.T); _, ee, _ = flight!(k, v, P, t, tn); t = tn
            t >= P.T && break
            thresholds!(c, ee, M0)
            v, evt, jc = step_u!(k, v, ee, c, rand(rA) * P.Gs, rB)
            evt == 0 && continue
            i = (jc + 1) >> 1
            upd(ekin(k, v), evt == 2 ? ee : (iseven(jc) ? ee - HW[i] : ee + HW[i])); ntraj += 1
        end
    end
    @printf("%s T08 (2A literal, pure relative error) | %d forced + %d trajectory scatters; max pure rel err %.2e (rule ≤ 1e-9); suite metric (1-meV floor) %.2e\n",
            wp <= 1e-9 ? "PASS" : "FAIL", nforced, ntraj, wp, wf)
end
