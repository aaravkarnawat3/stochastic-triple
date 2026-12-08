# Experimental drift velocities of Canali et al. (1975), electrons at 300 K, digitised from
# Fig. 1(a) of the paper (see data/canali_sources.md and code/digitise_canali.py).
#
# load_canali refuses the data unless the CSV is complete: at least 6 rows, a stated field
# direction, and every row traceable to data/canali_digitisation_log.csv (or quoted in
# data/canali_sources.md).

module Targets

using Printf, ForwardDiff, Statistics, LinearAlgebra
include(joinpath(@__DIR__, "infra.jl"))

const DATA = joinpath(@__DIR__, "..", "data")
const HEADER = ["point_id", "E_Vcm", "v_cms", "direction", "figure_or_table", "page", "digitised_by",
                "date", "method"]

struct Point
    id::String
    E::Float64
    v::Float64
    direction::String
end

"""
    load_canali(path; log_path, sources_path) -> (points, ok, message)

Read and validate the Canali CSV. On any problem `points` is empty, `ok` is false and
`message` says what is wrong.
"""
function load_canali(path = joinpath(DATA, "canali_300K.csv");
                     log_path = joinpath(DATA, "canali_digitisation_log.csv"),
                     sources_path = joinpath(DATA, "canali_sources.md"))
    isfile(path) || return (Point[], false, "missing file $(basename(path))")
    hdr, rows = try
        read_csv(path)
    catch e
        return (Point[], false, "malformed CSV: " * sprint(showerror, e))
    end
    hdr == HEADER || return (Point[], false, "header mismatch: $(join(hdr, ","))")
    length(rows) >= 6 || return (Point[], false, "only $(length(rows)) rows (need >= 6)")

    # (E, v) of every point recorded by the digitiser
    logpts = Dict{String,Tuple{String,String}}()
    if isfile(log_path)
        _, lrows = read_csv(log_path)
        for r in lrows
            r["record"] == "point" && (logpts[r["key"]] = (r["E_Vcm"], r["v_cms"]))
        end
    end
    src = isfile(sources_path) ? read(sources_path, String) : ""

    pts = Point[]
    for r in rows
        id = r["point_id"]
        E = tryparse(Float64, r["E_Vcm"])
        v = tryparse(Float64, r["v_cms"])
        if E === nothing || v === nothing || !(E > 0) || !(v > 0)
            return (Point[], false, "non-numeric or non-positive value in row $id")
        end
        dir = strip(r["direction"])
        if isempty(dir) || uppercase(dir) == "UNKNOWN"
            return (Point[], false, "direction not stated (row $id)")
        end
        isempty(strip(r["digitised_by"])) && return (Point[], false, "digitised_by empty (row $id)")
        occursin(r"^\d{4}-\d{2}-\d{2}$", r["date"]) || return (Point[], false, "date not ISO (row $id)")
        pg = tryparse(Int, r["page"])
        if pg === nothing || !(1045 <= pg <= 1047)
            return (Point[], false, "page not in 1045-1047 (row $id)")
        end
        traced = haskey(logpts, id) && logpts[id] == (r["E_Vcm"], r["v_cms"])
        traced |= occursin(r["E_Vcm"], src) && occursin(r["v_cms"], src)
        if !traced
            return (Point[], false, "row $id does not trace to the digitisation log or canali_sources.md")
        end
        push!(pts, Point(id, E, v, dir))
    end
    length(unique(p.direction for p in pts)) == 1 || return (Point[], false, "mixed directions")
    return (pts, true, "VALID ($(length(pts)) rows, direction $(pts[1].direction))")
end

"Canali's Eq. (1): v = μE / [1 + (E/Ec)^β]^(1/β)."
eq1(E, μ, Ec, β) = μ * E / (1 + (E / Ec)^β)^(1 / β)

"""
    fit_eq1(E, v; w = ones(length(E)))

Weighted least-squares fit of Eq. (1) in log v, by Levenberg-Marquardt on (log μ, log Ec,
log β). Returns μ, Ec, β, v_sat = μ Ec, their standard errors and the rms relative residual.
"""
function fit_eq1(E::Vector{Float64}, v::Vector{Float64}; w = ones(length(E)))
    all(>(0), v) && all(>(0), E) || error("fit_eq1: non-positive E or v (log-space fit)")

    # log v = log μ + log E − softplus(β log(E/Ec)) / β, which does not overflow for any β
    softplus(x) = x > 0 ? x + log1p(exp(-x)) : log1p(exp(x))
    logeq1(Ei, q) = (β = exp(q[3]); q[1] + log(Ei) - softplus(β * (log(Ei) - q[2])) / β)
    res(q) = [sqrt(w[i]) * (logeq1(E[i], q) - log(v[i])) for i in eachindex(E)]

    # start from the low-field mobility and the largest velocity in the data
    i0 = argmin(E)
    q = [log(v[i0] / E[i0]), log(maximum(v) / (v[i0] / E[i0])), log(1.0)]
    λ = 1e-3
    r = res(q)
    cost = sum(abs2, r)
    for it in 1:500
        J = ForwardDiff.jacobian(res, q)
        A = J' * J
        g = J' * r
        step = -(A + λ * Diagonal(diag(A) .+ 1e-12)) \ g
        qn = q .+ step
        qn[3] = clamp(qn[3], log(0.1), log(20.0))         # keep β in [0.1, 20]
        rn = res(qn)
        cn = sum(abs2, rn)
        if isfinite(cn) && cn < cost
            q, r = qn, rn
            λ = max(λ / 10, 1e-12)
            abs(cost - cn) < 1e-14 * max(cost, 1e-300) && (cost = cn; break)
            cost = cn
        else
            λ *= 10
            λ > 1e12 && break
        end
    end

    J = ForwardDiff.jacobian(res, q)
    n = length(E)
    s2 = sum(abs2, r) / max(n - 3, 1)
    C = s2 * inv(J' * J)                                  # covariance of the log-parameters
    μ, Ec, β = exp.(q)
    gμ = [1.0, 0, 0]                                      # gradient of log μ
    gvs = [1.0, 1.0, 0]                                   # gradient of log(μ Ec)
    return (mu = μ, Ec = Ec, beta = β, vsat = μ * Ec,
            se_mu = μ * sqrt(gμ' * C * gμ), se_vsat = μ * Ec * sqrt(gvs' * C * gvs),
            se_Ec = Ec * sqrt(C[2, 2]), se_beta = β * sqrt(C[3, 3]), rms_rel = sqrt(mean(abs2, r)))
end

"Log-log interpolation of the digitised data at field E. NaN outside the data range."
function interp_v(pts::Vector{Point}, E::Float64)
    s = sort(pts; by = p -> p.E)
    (E < s[1].E || E > s[end].E) && return NaN
    for i in 1:(length(s) - 1)
        if s[i].E <= E <= s[i+1].E
            t = s[i+1].E == s[i].E ? 0.0 : (log(E) - log(s[i].E)) / (log(s[i+1].E) - log(s[i].E))
            return exp(log(s[i].v) + t * (log(s[i+1].v) - log(s[i].v)))
        end
    end
    return NaN
end

end # module Targets
