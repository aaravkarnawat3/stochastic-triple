# Toy models used to validate the estimators against exact gradients (paper, Sec. 3.4).
# Both use literal thinning: candidates arrive at rate Γ* and are accepted if U < θ/Γ*.
#
#   Rung 1 (counting):  Γ_tot = θ on [0, T], observable N, exact gradient T.
#   Rung 2 (transport): the electron starts at rest with acceleration a, observable
#                       V = a τ at the first real event τ, exact gradient −a/θ².

using Random, Statistics

"""
    rung1_traj(θ, T, Gs, rng, rngC)

One Rung-1 trajectory. Returns (N, score, RB score, flip triple, insertion triple). The
score + baseline estimator needs the ensemble, so it is formed in `rung1`.
"""
function rung1_traj(θ::Float64, T::Float64, Gs::Float64, rng, rngC)
    d = Gs - θ
    t = 0.0
    nr = 0                     # real events
    nn = 0                     # nulls
    W = 0.0
    picked = false
    while true
        t += randexp(rng) / Gs
        t >= T && break
        if rand(rng) < θ / Gs
            nr += 1
        else
            nn += 1
            w = 1 / d                                 # flip weight Γ'/(Γ* − Γ_tot) with Γ' = 1
            W += w
            rand(rngC) < w / W && (picked = true)     # reservoir: keep one flip
        end
    end
    S = nr / θ - nn / d                               # Γ'/Γ = 1/θ per real event, −Γ'/(Γ* − Γ) per null
    Srb = nr / θ - T                                  # RB: Σ Γ'/Γ − ∫ Γ' dt
    Yflip = picked ? nr + 1 : nr                      # the flipped null becomes a real event
    flip = picked ? W * (Yflip - nr) : 0.0
    Wins = T                                          # insertion: W = ∫ Γ' dt = T, t* ~ U(0, T)
    tstar = T * rand(rngC)
    Yins = nr + (tstar < T ? 1 : 0)                   # the inserted event adds one count
    ins = Wins * (Yins - nr)
    return nr, S, Srb, flip, ins
end

"""
    rung1(θ, T, Gs, M; seed = 1)

`M` Rung-1 trajectories. Returns a Dict with the per-trajectory samples of each estimator.
"""
function rung1(θ, T, Gs, M; seed = 1)
    rng = Xoshiro(seed)
    rngC = Xoshiro(seed + 1_000_003)
    N = zeros(M)
    S = zeros(M)
    R = zeros(M)
    F = zeros(M)
    I = zeros(M)
    for i in 1:M
        N[i], S[i], R[i], F[i], I[i] = rung1_traj(θ, T, Gs, rng, rngC)
    end
    b = (sum(N) .- N) ./ (M - 1)                      # leave-one-out baseline
    return Dict(:score => N .* S, :score_b => (N .- b) .* S, :rb => N .* R, :flip => F,
                :insertion => I)
end

# Exact per-trajectory variances of the Rung-1 estimators.
rung1_exact_var(θ, T, Gs) = (d = Gs - θ;
    Dict(:score => θ*T^3 + 4T^2 + T/θ + θ*T^2*(θ*T + 1)/d,
         :score_b => T/θ + 2T^2 + θ*T^2/d,
         :rb => θ*T^3 + 4T^2 + T/θ,
         :flip => T/d,
         :insertion => 0.0))

"""
    rung1_naive(θ, T, Gs, M; seed = 7)

Mean Rung-1 count written as a plain function of θ, through the comparison U < θ/Γ*.
Differentiating this with ForwardDiff gives exactly 0, which is the failure of naive
pathwise AD described in the paper.
"""
function rung1_naive(θ, T, Gs, M; seed = 7)
    rng = Xoshiro(seed)
    s = zero(θ)
    for i in 1:M
        t = 0.0
        while true
            t += randexp(rng) / Gs
            t >= T && break
            s += rand(rng) < θ / Gs ? one(θ) : zero(θ)
        end
    end
    return s / M
end

"""
    rung2(θ, a, Gs, M; seed = 2)

`M` Rung-2 trajectories. Returns a Dict with the per-trajectory samples of the score, RB
score, pruned and summed flip triples, and pruned and integrated insertion triples.
"""
function rung2(θ, a, Gs, M; seed = 2)
    rng = Xoshiro(seed)
    rngC = Xoshiro(seed + 1_000_003)
    d = Gs - θ
    tn = Float64[]
    out = Dict(k => zeros(M) for k in (:score, :rb, :flip_pruned, :flip_summed, :ins_pruned, :ins_int))
    for i in 1:M
        empty!(tn)
        t = 0.0
        while true
            t += randexp(rng) / Gs
            rand(rng) < θ / Gs && break
            push!(tn, t)                              # nulls before the first real event
        end
        T1 = t
        V = a * T1
        n = length(tn)
        out[:score][i] = V * (1 / θ - n / d)
        out[:rb][i] = V * (1 / θ - T1)

        # pruned flip: reservoir over the nulls (all weights are 1/d)
        W = 0.0
        J = 0
        for j in 1:n
            W += 1 / d
            rand(rngC) < (1 / d) / W && (J = j)
        end
        out[:flip_pruned][i] = J > 0 ? W * (a * tn[J] - V) : 0.0
        out[:flip_summed][i] = sum((a * x - V) / d for x in tn; init = 0.0)

        # insertion: W = ∫_0^T1 Γ' dt = T1 and t* = U T1
        out[:ins_pruned][i] = T1 * (a * rand(rngC) * T1 - V)
        out[:ins_int][i] = -a * T1^2 / 2                  # same, with U integrated out
    end
    return out
end

# Exact per-trajectory variances of the Rung-2 estimators.
rung2_exact_var(θ, a, Gs) = (d = Gs - θ;
    Dict(:score => a^2*(13/θ^4 + 6/(θ^3*d)),
         :rb => 13a^2/θ^4,
         :flip_pruned => a^2*(7/θ^4 + 2/(θ^3*d)),
         :flip_summed => a^2*(5/θ^4 + 2/(θ^3*d)),
         :ins_pruned => 7a^2/θ^4,
         :ins_int => 5a^2/θ^4))

"""
    var_se(x)

Sample variance of `x` and its asymptotic standard error sqrt((m4 − s⁴)/M).
"""
function var_se(x)
    M = length(x)
    m = mean(x)
    c = x .- m
    s2 = sum(abs2, c) / (M - 1)
    m4 = sum(z -> z^4, c) / M
    return s2, sqrt(max(m4 - s2^2, 0.0) / M)
end
