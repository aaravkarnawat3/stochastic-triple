# Development check, not a result run.
# Runs T19-T22, T24, T27 and T31 exactly as worded in Amendment 2A of
# outputs/PREREGISTERED_RULES.md (section 10), in the places where the test suite differs:
#   T19-T22, T24, T31: M = 10^6 at Γ*/θ = 1.05, 2.5, 10 with seeds 101, 102, 103
#                      (the suite uses seeds 101, 103, 105);
#   T24: "all 3·10^6" trajectories (the suite has 5·10^6);
#   T27: |Γ*_opt − 3.56| <= 3 SE (the suite allows 3 SE + 0.005), on the T23 runs (seeds 101-105).
# Pass rules, tolerances and the Appendix table are copied from runtests.jl and the amendment.
#
# Usage (from the project folder): julia --project=code outputs/logs/dev/check_2A_literal.jl
const CODE = joinpath(pwd(), "code")
include(joinpath(CODE, "section4.jl")); include(joinpath(CODE, "toys.jl"))
using ForwardDiff, Printf, Statistics, LinearAlgebra, SHA
println("check_2A_literal | ", Base.Libc.strftime("%Y-%m-%dT%H:%M:%SZ", time()), " | PREREGISTERED_RULES.md sha256 ",
        bytes2hex(open(sha256, "outputs/PREREGISTERED_RULES.md")), " | script sha256 ", bytes2hex(open(sha256, @__FILE__)))
halfunit(s) = (i = findfirst('.', s); 0.5 * 10.0^(-(i === nothing ? 0 : length(s) - i)))
const TAB1 = Dict(1.05 => Dict(:score => "434", :score_b => "89", :rb => "33", :flip => "20", :insertion => "0"),
                  2.5 => Dict(:score => "46", :score_b => "12", :rb => "33", :flip => "0.67", :insertion => "0"),
                  10.0 => Dict(:score => "35", :score_b => "9.5", :rb => "33", :flip => "0.11", :insertion => "0"))
R = Dict(r => rung1(2.0, 2.0, 2.0r, 1_000_000; seed = s) for (r, s) in ((1.05, 101), (2.5, 102), (10.0, 103)))
res = Tuple{String,Bool,String}[]
let msgs = String[], ok = true
    for r in (1.05, 2.5, 10.0), k in (:score, :score_b, :rb, :flip, :insertion)
        x = R[r][k]; m = mean(x); s = se_of(x); good = k == :insertion ? m == 2.0 : abs(m - 2) <= 3s
        ok &= good; push!(msgs, @sprintf("%s@%g %.4f±%.4f", k, r, m, s))
    end
    push!(res, ("T19", ok, join(msgs, "; ")))
end
for (id, r) in (("T20", 1.05), ("T21", 2.5), ("T22", 10.0))
    msgs = String[]; ok = true
    for k in (:score, :score_b, :rb, :flip, :insertion)
        v, s = var_se(R[r][k]); tab = parse(Float64, TAB1[r][k])
        good = TAB1[r][k] == "0" ? v == 0.0 : abs(v - tab) <= 3sqrt(2) * s + halfunit(TAB1[r][k])
        ok &= good; push!(msgs, @sprintf("%s %.4g±%.2g (table %s)%s", k, v, s, TAB1[r][k], good ? "" : " MISS"))
    end
    push!(res, (id, ok, join(msgs, "; ")))
end
let n = sum(length(R[r][:insertion]) for r in keys(R))
    push!(res, ("T24", n == 3_000_000 && all(all(==(2.0), R[r][:insertion]) for r in keys(R)), "$n trajectories, all exactly 2.0"))
end
let msgs = String[], ok = true
    for r in (1.05, 2.5, 10.0)
        d = R[r][:score] .- R[r][:rb]; z = mean(d) / se_of(d); ok &= abs(z) <= 3; push!(msgs, @sprintf("Γ*/θ=%g z %+.2f", r, z))
    end
    push!(res, ("T31", ok, join(msgs, "; ")))
end
let RATIOS = (1.05, 1.25, 2.5, 5.0, 10.0), θ = 2.0
    R23 = Dict(r => rung1(2.0, 2.0, 2.0r, 1_000_000; seed = 100 + j) for (j, r) in enumerate(RATIOS))
    an = θ + sqrt(40θ / 33); G = [2.0r for r in RATIOS]; vs = [var_se(R23[r][:score]) for r in RATIOS]
    X = hcat(ones(5), 1 ./ (G .- θ)); w = 1 ./ last.(vs) .^ 2; Wm = Diagonal(w)
    C = inv(X' * Wm * X); β = C * X' * Wm * first.(vs)
    f(b) = θ + sqrt(b[2] * θ / b[1]); gr = ForwardDiff.gradient(f, β); se = sqrt(gr' * C * gr)
    push!(res, ("T27", round(an, digits = 2) == 3.56 && abs(f(β) - 3.56) <= 3se,
                @sprintf("analytic %.4f; MC fit K = %.2f, C = %.2f → Γ*_opt = %.4f ± %.4f; |Γ*_opt − 3.56| = %.4f vs 3 SE = %.4f",
                         an, β[1], β[2], f(β), se, abs(f(β) - 3.56), 3se)))
end
for (id, ok, m) in res; println(ok ? "PASS " : "FAIL ", id, " (2A literal) | ", m); end
println("2A-LITERAL SUMMARY: ", count(x -> x[2], res), "/", length(res), " PASS")
