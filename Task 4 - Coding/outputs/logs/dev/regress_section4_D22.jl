# Development check, not a result run.
# Regression test for a refactor of code/section4.jl: hashes every per-electron output of a
# flip, an insertion and a CRN-FD ensemble. Run it on the old and the new file; equal hashes
# mean bit-identical results.
# The old file is commit 402c5f0 (SHA-256 57979b8a…, the code of result run 20261008_075700).
#
# Usage: julia --project=code outputs/logs/dev/regress_section4_D22.jl <path to section4.jl>
include(abspath(ARGS[1])); using SHA
P = Params(1e4, DIR001, 6e-12, 2e-12, gamma_star(ALL_ON))
a = run_ensemble(3000, P, THETA0; seed = 77, mode = :flip); b = run_ensemble(3000, P, THETA0; seed = 78, mode = :insert)
f = run_fd(300, P, THETA0, 0.05; seed = 79)
println("HASH ", bytes2hex(sha256(reinterpret(UInt8, vcat(a.V, vec(a.G), vec(a.GS), vec(a.GR), vec(a.W), b.V, vec(b.G), vec(b.W), vec(f.D))))), " viol ", a.viol, " ", b.viol, " rsteps ", a.rsteps, " ", b.rsteps)
