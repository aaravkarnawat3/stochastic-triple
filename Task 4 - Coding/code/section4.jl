# Ensemble Monte Carlo (EMC) for electrons in bulk silicon at 300 K, with gradients of the
# drift velocity with respect to the seven phonon parameters
#
#     θ = (Ξ_d, DtK_g1, DtK_g2, DtK_g3, DtK_f1, DtK_f2, DtK_f3).
#
# Scattering uses Rees' self-scattering method with a fixed total rate Γ*. The gradient
# estimators (paper, Sec. 3.2) are:
#
#   - flip triple: one null candidate is turned into a real event, weight from Eq. (2)
#   - insertion triple: one extra event is inserted at rate Γ'_tot, Eq. (3)
#   - score function with a leave-one-out baseline ("score + b")
#   - Rao-Blackwellised score, where the null term is replaced by ∫Γ'_tot dt ("RB + b")
#   - central finite differences with common random numbers (`run_fd`)
#
# Units are SI internally. Ξ_d is given in eV, the coupling constants DtK in 1e8 eV/cm,
# and fields are passed in V/cm. Material constants are those of Table 1 in the paper
# (Jacoboni & Reggiani 1983, Tables IV and VI).

using Random, Statistics

# -----------------------------------------------------------------------------
# Seeding
# -----------------------------------------------------------------------------

# SplitMix64 finaliser. Integer-only, so seeds are the same on every machine.
@inline function splitmix64(x::UInt64)::UInt64
    z = x + 0x9e3779b97f4a7c15
    z = (z ⊻ (z >> 30)) * 0xbf58476d1ce4e5b9
    z = (z ⊻ (z >> 27)) * 0x94d049bb133111eb
    return z ⊻ (z >> 31)
end

"""
    stage_seed(base, rep, stage_id, field_idx, purpose_id)

Seed for one ensemble run. Each argument is packed into its own bit range before hashing,
so every (replicate, stage, field, purpose) combination gets its own seed.
"""
function stage_seed(base::Integer, rep::Integer, stage_id::Integer, field_idx::Integer,
                    purpose_id::Integer)::UInt64
    x = UInt64(base) ⊻ (UInt64(rep) << 48) ⊻ (UInt64(stage_id) << 32) ⊻
        (UInt64(field_idx) << 16) ⊻ UInt64(purpose_id)
    return splitmix64(x)
end

# Five independent random streams for electron i:
#   A  - flight times and the accept/reject draw
#   B  - three post-scattering draws per candidate
#   B' - post-scattering draws of the flipped or inserted event
#   C  - reservoir sampling of the kept alternative
#   D  - proposal times of the insertion triple
# Because every electron has its own streams, results do not depend on the thread count.
function streams(seed::Integer, i::Integer)
    base = splitmix64(UInt64(seed)) ⊻ (UInt64(i) * 0x9e3779b97f4a7c15)
    return ntuple(s -> Xoshiro(splitmix64(base ⊻ (UInt64(s) << 32))), 5)
end

# -----------------------------------------------------------------------------
# Physical constants (CODATA 2018) and silicon parameters (paper, Table 1)
# -----------------------------------------------------------------------------

const q0 = 1.602176634e-19
const m0 = 9.1093837015e-31
const hbar = 1.054571817e-34
const kB = 1.380649e-23
const Tlat = 300.0
const kT = kB * Tlat
const rho = 2330.0                    # density, 2.33 g/cm^3
const ul = 9.0e3                      # longitudinal sound velocity, 9.0e5 cm/s
const alpha = 0.5 / q0                # non-parabolicity, 0.5 1/eV
const ml = 0.98m0
const mt = 0.19m0
const md = cbrt(ml * mt^2)            # density-of-states mass
const DUNIT = 1e10 * q0               # 1e8 eV/cm expressed in J/m

# Intervalley phonon modes. g-type modes send the electron to the opposite valley (Z = 1),
# f-type modes to one of the four perpendicular valleys (Z = 4).
struct Mode
    name::Symbol
    ftype::Bool        # true for f-type, false for g-type
    thetaK::Float64    # phonon temperature (K); ħω = k_B θ_K
    Z::Int             # number of final valleys
end

const MODES = (Mode(:g1, false, 140.0, 1), Mode(:g2, false, 215.0, 1), Mode(:g3, false, 720.0, 1),
               Mode(:f1, true, 220.0, 4), Mode(:f2, true, 550.0, 4), Mode(:f3, true, 685.0, 4))
const HW = map(m -> kB * m.thetaK, MODES)                     # phonon energies (J)
const NQ = map(h -> 1 / expm1(h / kT), HW)                    # Bose occupations
const PARAM_NAMES = ("Xi_d", "DtK_g1", "DtK_g2", "DtK_g3", "DtK_f1", "DtK_f2", "DtK_f3")
const THETA0 = (9.0, 0.5, 0.8, 11.0, 0.3, 2.0, 2.0)          # literature values θ0
const CDOS = sqrt(2) * md^1.5 / (2pi^2 * hbar^3)              # density of states, spin excluded
const CAC = 2pi * kT / (hbar * rho * ul^2)
const CIV = map((m, h) -> pi * m.Z / (rho * (h / hbar)), MODES, HW)
const ALL_ON = ntuple(_ -> true, 6)
const DIR001 = (0.0, 0.0, 1.0)
const DIR111 = (1 / sqrt(3), 1 / sqrt(3), 1 / sqrt(3))

# -----------------------------------------------------------------------------
# Scattering rates
#
# There are 13 processes: j = 1 is acoustic, j = 2i is absorption and j = 2i + 1 is
# emission of intervalley mode i (i = 1..6, in the order of MODES). The functions are
# generic in θ so that ForwardDiff can check the hand-written derivatives in the tests.
# -----------------------------------------------------------------------------

# Density of states without spin, g(ε) = CDOS sqrt(ε(1 + αε)) (1 + 2αε)
gse(eps::Real) = eps <= 0 ? zero(eps) : CDOS * sqrt(eps * (1 + alpha * eps)) * (1 + 2alpha * eps)

rate_ac(eps::Real, θ) = CAC * (θ[1] * q0)^2 * gse(eps)

rate_abs(i::Int, eps::Real, θ) = CIV[i] * (θ[1+i] * DUNIT)^2 * NQ[i] * gse(eps + HW[i])

# Emission is only possible above the phonon energy.
function rate_em(i::Int, eps::Real, θ)
    if eps > HW[i]
        return CIV[i] * (θ[1+i] * DUNIT)^2 * (NQ[i] + 1) * gse(eps - HW[i])
    else
        return zero(CIV[i] * θ[1+i] * eps)
    end
end

# Parameter that drives process j.
const PAR13 = (1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7)

function rate13(j::Int, eps::Real, θ)
    j == 1 && return rate_ac(eps, θ)
    return iseven(j) ? rate_abs(j >> 1, eps, θ) : rate_em(j >> 1, eps, θ)
end

# Every rate is quadratic in its own parameter, so dΓ_j/dθ_p = 2Γ_j/θ_p (paper, Eq. 1).
drate13(j::Int, p::Int, eps::Real, θ) =
    p == PAR13[j] ? 2 * rate13(j, eps, θ) / θ[p] : zero(rate13(j, eps, θ))

gamma_tot(eps::Real, θ; active = ALL_ON) =
    rate_ac(eps, θ) +
    sum(active[i] ? rate_abs(i, eps, θ) + rate_em(i, eps, θ) : zero(rate_ac(eps, θ)) for i in 1:6)

# -----------------------------------------------------------------------------
# Model: rate prefactors precomputed for one fixed θ
# -----------------------------------------------------------------------------

struct Model
    θ::NTuple{7,Float64}
    pac::Float64                 # acoustic prefactor
    pab::NTuple{6,Float64}       # absorption prefactors
    pem::NTuple{6,Float64}       # emission prefactors
    active::NTuple{6,Bool}       # which intervalley modes are switched on
end

function Model(θ, active::NTuple{6,Bool} = ALL_ON)
    t = ntuple(i -> Float64(θ[i]), 7)
    pab = ntuple(i -> active[i] ? CIV[i] * (t[1+i] * DUNIT)^2 * NQ[i] : 0.0, 6)
    pem = ntuple(i -> active[i] ? CIV[i] * (t[1+i] * DUNIT)^2 * (NQ[i] + 1) : 0.0, 6)
    return Model(t, CAC * (t[1] * q0)^2, pab, pem, active)
end

# Fill the cumulative rate table c at energy eps and return Γ_tot.
# c[2i-1] is the running sum up to and including absorption by mode i, c[2i] up to and
# including emission by mode i. The acoustic rate is added last, so c[13] = Γ_tot.
@inline function thresholds!(c::Vector{Float64}, eps::Float64, M::Model)
    s = 0.0
    @inbounds for i in 1:6
        if M.active[i]
            s += M.pab[i] * gse(eps + HW[i])
        end
        c[2i-1] = s
        if M.active[i] && eps > HW[i]
            s += M.pem[i] * gse(eps - HW[i])
        end
        c[2i] = s
    end
    tot = s + M.pac * gse(eps)
    @inbounds c[13] = tot
    return tot
end

# Total rate of the processes driven by parameter p, read off the cumulative table.
# Its derivative is Γ'_p = 2Γ_p/θ_p.
@inline group_rate(c, p::Int) =
    @inbounds p == 1 ? c[13] - c[12] : c[2(p-1)] - (p == 2 ? 0.0 : c[2(p-1)-2])

# Γ* is fixed for each build stage and never depends on the current θ. It is set to
# `margin` times the largest Γ_tot over [0, epsmax_eV], evaluated at the fixed vector θmax.
const THETA_GSTAR = (15.0, 0.5, 0.8, 11.0, 0.3, 2.0, 2.0)

function gamma_star(active::NTuple{6,Bool}; θmax = THETA_GSTAR, epsmax_eV = 2.5, margin = 1.25)
    M = Model(θmax, active)
    c = zeros(13)
    return margin * maximum(thresholds!(c, x * q0, M) for x in range(0, epsmax_eV, 2001))
end

# -----------------------------------------------------------------------------
# Band structure: six ellipsoidal Δ valleys with Kane non-parabolicity
# -----------------------------------------------------------------------------

# Inverse effective masses along x, y, z for each valley (pairs share an axis).
const MINV = ((1/ml, 1/mt, 1/mt), (1/ml, 1/mt, 1/mt), (1/mt, 1/ml, 1/mt),
              (1/mt, 1/ml, 1/mt), (1/mt, 1/mt, 1/ml), (1/mt, 1/mt, 1/ml))
const OPP  = (2, 1, 4, 3, 6, 5)                                   # g-type target
const PERP = ((3, 4, 5, 6), (3, 4, 5, 6), (1, 2, 5, 6),           # f-type targets
              (1, 2, 5, 6), (1, 2, 3, 4), (1, 2, 3, 4))

# Kinetic energy from ε(1 + αε) = ħ²/2 Σ k_i²/m_i.
@inline function ekin(k1, k2, k3, v::Int)
    a, b, c = MINV[v]
    g = 0.5hbar^2 * (k1^2 * a + k2^2 * b + k3^2 * c)
    return (sqrt(1 + 4alpha * g) - 1) / (2alpha)
end
ekin(k, v::Int) = ekin(k[1], k[2], k[3], v)

# Group velocity v_i = ħ k_i / (m_i (1 + 2αε)), projected on the unit vector d.
@inline function vdir(k, v::Int, eps, d)
    a, b, c = MINV[v]
    return hbar * (k[1] * a * d[1] + k[2] * b * d[2] + k[3] * c * d[3]) / (1 + 2alpha * eps)
end

velocity(k, v::Int) =
    (eps = ekin(k, v); ntuple(i -> hbar * k[i] * MINV[v][i] / (1 + 2alpha * eps), 3))

# -----------------------------------------------------------------------------
# Run parameters
# -----------------------------------------------------------------------------

struct Params
    E::Float64                  # field magnitude (V/m); electrons are accelerated along +dir
    dir::NTuple{3,Float64}      # unit vector of the drift direction
    gk::Float64                 # q0 E / ħ, so that dk/dt = gk * dir
    T::Float64                  # end of the run (s)
    T0::Float64                 # start of the averaging window (s)
    Gs::Float64                 # self-scattering rate Γ*
    epsmax::Float64             # energy cap (J); candidates above it are counted, not removed
    active::NTuple{6,Bool}      # intervalley modes switched on (used for the staged build)
    valley0::Int                # 0: random start valley; v > 0: every electron starts in valley v
    lam::Float64                # rate Λ0 of the insertion proposals (stream D)
end

Params(Ecm::Real, dir, T, T0, Gs, active = ALL_ON; epsmax = 2.5q0, valley0 = 0, lamfrac = 0.5) =
    Params(100.0 * Ecm, Tuple(Float64.(dir)), q0 * 100.0 * Ecm / hbar, T, T0, Gs, epsmax, active,
           valley0, lamfrac * Gs)

# -----------------------------------------------------------------------------
# Free flight
# -----------------------------------------------------------------------------

# Move k over the flight [t, tn] in place. Returns the energies at the start and end of the
# flight and ∫ v·dir dt over the part of the flight that lies inside the window [T0, T].
# With a field the integral is exact: dε/dt = qE v·dir, so ∫ v·dir dt = Δε / (qE).
@inline function flight!(k::Vector{Float64}, v::Int, P::Params, t::Float64, tn::Float64)
    es = ekin(k, v)
    if P.E == 0.0
        I = tn > P.T0 ? vdir(k, v, es, P.dir) * (tn - max(t, P.T0)) : 0.0
        return es, es, I
    end
    τ = tn - t
    g = P.gk
    d = P.dir
    k1 = k[1] + g * d[1] * τ
    k2 = k[2] + g * d[2] * τ
    k3 = k[3] + g * d[3] * τ
    ee = ekin(k1, k2, k3, v)
    I = 0.0
    if tn > P.T0
        if t >= P.T0
            ea = es
        else
            s = P.T0 - t
            ea = ekin(k[1] + g * d[1] * s, k[2] + g * d[2] * s, k[3] + g * d[3] * s, v)
        end
        I = (ee - ea) / (q0 * P.E)
    end
    k[1] = k1
    k[2] = k2
    k[3] = k3
    return es, ee, I
end

# Wave vector a time s into a flight that started at k.
@inline kat(k, P::Params, s) =
    (k[1] + P.gk * P.dir[1] * s, k[2] + P.gk * P.dir[2] * s, k[3] + P.gk * P.dir[3] * s)

# -----------------------------------------------------------------------------
# Scattering
# -----------------------------------------------------------------------------

# New wave vector with energy eps and a uniformly random direction (u1, u2 uniform).
@inline function iso_u!(k, v::Int, eps, u1, u2)
    g = eps * (1 + alpha * eps)
    a, b, c = MINV[v]
    ct = 2u1 - 1
    st = sqrt(max(0.0, 1 - ct^2))
    ph = 2pi * u2
    k[1] = sqrt(2g / (hbar^2 * a)) * st * cos(ph)
    k[2] = sqrt(2g / (hbar^2 * b)) * st * sin(ph)
    k[3] = sqrt(2g / (hbar^2 * c)) * ct
    return k
end

isotropic!(k, v::Int, eps, rng) = iso_u!(k, v, eps, rand(rng), rand(rng))

# Intervalley event with cumulative index jc (1..12): odd jc is absorption and even jc is
# emission of mode (jc + 1) >> 1. u3 picks the final valley of an f-type event.
# Returns the new valley.
@inline function iv_u!(k, v::Int, eps, jc::Int, u1, u2, u3)
    i = (jc + 1) >> 1
    ef = iseven(jc) ? eps - HW[i] : eps + HW[i]
    vn = MODES[i].ftype ? PERP[v][min(4, 1 + floor(Int, 4u3))] : OPP[v]
    iso_u!(k, vn, max(ef, 0.0), u1, u2)
    return vn
end

# One candidate event. u is uniform on [0, Γ*) and is compared with the cumulative table c.
# Three draws are taken from stream B for every candidate, nulls included, so turning a
# null into a real event does not shift the later draws.
# Returns (new valley, event type, jc) with event type 0 = null, 1 = intervalley,
# 2 = acoustic.
@inline function step_u!(k, v::Int, ee, c, u, rB)
    u1 = rand(rB)
    u2 = rand(rB)
    u3 = rand(rB)
    @inbounds if u < c[12]
        jc = searchsortedfirst(c, u)
        return iv_u!(k, v, ee, jc, u1, u2, u3), 1, jc
    elseif u < c[13]
        iso_u!(k, v, ee, u1, u2)
        return v, 2, 13
    end
    return v, 0, 0
end

# Parameter that drives a real event of the given type.
@inline proc_param(evt::Int, jc::Int) = evt == 2 ? 1 : 1 + ((jc + 1) >> 1)

# Mechanism of a flipped or inserted event for parameter p at energy eps, chosen in
# proportion to Γ'_j. u0 is the first draw of the electron's B' stream. It is fixed before
# the run starts, so reading it here does not use up a random number.
@inline function mechanism(eps, p::Int, M::Model, u0)
    p == 1 && return 13
    i = p - 1
    ga = M.pab[i] * gse(eps + HW[i])
    ge = eps > HW[i] ? M.pem[i] * gse(eps - HW[i]) : 0.0      # no emission below threshold
    return u0 * (ga + ge) < ga ? 2i - 1 : 2i
end

# Apply the stored event of alternative a at energy eps. The post-scattering randomness
# comes from stream B' (always four draws; the first one is u0).
function apply_event!(k, v::Int, eps, a, rBp)
    u0 = rand(rBp)
    u1 = rand(rBp)
    u2 = rand(rBp)
    u3 = rand(rBp)
    if a.jc == 13
        iso_u!(k, v, eps, u1, u2)
        return v
    end
    return iv_u!(k, v, eps, a.jc, u1, u2, u3)
end

# -----------------------------------------------------------------------------
# Accumulators
# -----------------------------------------------------------------------------

# The one alternative kept (by reservoir sampling) for a parameter: where to restart the
# trajectory and what event to apply there.
struct Alt
    t::Float64                   # flip time, or insertion time s
    k::NTuple{3,Float64}         # wave vector at t
    v::Int                       # valley at t
    tn::Float64                  # end of the primal flight containing t (equal to t for a flip)
    k_end::NTuple{3,Float64}     # primal wave vector at tn
    rA::Xoshiro                  # snapshot of stream A
    rB::Xoshiro                  # snapshot of stream B
    prefix::Float64              # primal ∫ v·dir dt over [T0, t]
    prefix_tn::Float64           # primal ∫ v·dir dt over [T0, tn]
    is_insert::Bool
    p::Int                       # parameter this alternative belongs to
    jc::Int                      # mechanism: 13 = acoustic, 1..12 = intervalley
end

# Triple state of one electron: its observable V, the total weight W_p and the kept
# alternative for each parameter.
mutable struct TripleAcc
    value::Float64
    W::Vector{Float64}
    alt::Vector{Union{Nothing,Alt}}
end
TripleAcc() = TripleAcc(NaN, zeros(7), Union{Nothing,Alt}[nothing for _ in 1:7])

# Score-function state of one electron.
mutable struct ScoreAcc
    S::Vector{Float64}           # full score: +2/θ_p per real event, −Γ'_p/(Γ*−Γ_tot) per null
    Sev::Vector{Float64}         # real-event part only
    Iint::Vector{Float64}        # ∫_0^T Γ_p dt; the RB term is (2/θ_p) times this
end
ScoreAcc() = ScoreAcc(zeros(7), zeros(7), zeros(7))

# -----------------------------------------------------------------------------
# ∫ Γ_p dt over one flight, for the Rao-Blackwellised score
#
# Simpson's rule on each piece between emission-threshold crossings. During a flight
# γ(t) = ε(1 + αε) is quadratic in t, so the crossings can be found exactly and the kink in
# an emission rate never falls inside a Simpson panel.
# -----------------------------------------------------------------------------

# Scratch buffers, allocated once per electron.
struct Work
    c2::Vector{Float64}
    gm::Vector{Float64}
    gL::Vector{Float64}
    gR::Vector{Float64}
    roots::Vector{Float64}
end
Work() = Work(zeros(13), zeros(7), zeros(7), zeros(7), zeros(14))

# Add ∫ Γ_p dt over a flight of length τ starting at k0 to I7. gA and gB hold the group
# rates at the start and end of the flight.
function flight_rate_integral!(I7, k0::NTuple{3,Float64}, v::Int, P::Params, M::Model, τ::Float64,
                               gA::Vector{Float64}, gB::Vector{Float64}, w::Work)
    τ <= 0 && return
    c = w.c2
    nr = 0
    if P.E != 0.0
        # γ(s) = a0 + a1 s + a2 s²; find where it crosses ħω_i(1 + αħω_i)
        a, b, cc = MINV[v]
        d = P.dir
        g = P.gk
        a0 = 0.5hbar^2 * (k0[1]^2 * a + k0[2]^2 * b + k0[3]^2 * cc)
        a1 = hbar^2 * g * (k0[1] * d[1] * a + k0[2] * d[2] * b + k0[3] * d[3] * cc)
        a2 = 0.5hbar^2 * g^2 * (d[1]^2 * a + d[2]^2 * b + d[3]^2 * cc)
        @inbounds for i in 1:6
            M.active[i] || continue
            γth = HW[i] * (1 + alpha * HW[i])
            disc = a1^2 - 4a2 * (a0 - γth)
            disc <= 0 && continue
            sq = sqrt(disc)
            s1 = (-a1 - sq) / (2a2)
            s2 = (-a1 + sq) / (2a2)
            if 0.0 < s1 < τ
                nr += 1
                w.roots[nr] = s1
            end
            if 0.0 < s2 < τ
                nr += 1
                w.roots[nr] = s2
            end
        end
    end

    if nr > 0
        sort!(view(w.roots, 1:nr))
        nr += 1
        w.roots[nr] = τ
        gL = w.gL
        gR = w.gR
        gL .= gA
        s0 = 0.0
        for n in 1:nr
            s1 = w.roots[n]
            if n == nr
                gR .= gB
            else
                thresholds!(c, ekin(kat(k0, P, s1), v), M)
                for p in 1:7
                    gR[p] = group_rate(c, p)
                end
            end
            thresholds!(c, ekin(kat(k0, P, 0.5(s0 + s1)), v), M)
            for p in 1:7
                I7[p] += (s1 - s0) / 6 * (gL[p] + 4group_rate(c, p) + gR[p])
            end
            gL .= gR
            s0 = s1
        end
        return
    end

    # no threshold crossed: a single Simpson panel
    thresholds!(c, ekin(kat(k0, P, 0.5τ), v), M)
    @inbounds for p in 1:7
        I7[p] += τ / 6 * (gA[p] + 4group_rate(c, p) + gB[p])
    end
    return
end

# -----------------------------------------------------------------------------
# One electron
# -----------------------------------------------------------------------------

"""
    electron(k0, v0, P, M, rA, rB, rBp, rC, rD; mode = :none, rb = true, tparams = 1:7, trace = nothing)

Simulate one electron from wave vector `k0` in valley `v0` up to time `P.T`.

`mode = :none` runs the primal path and accumulates the score terms. `mode = :flip` or
`:insert` also keeps one alternative per parameter in `tparams` and replays it at the end
to get the triple estimate W (Y − V). `rb = false` skips the ∫Γ_p dt integral (the RB
score is then meaningless). `trace`, if given, collects (s, w) for every insertion
proposal of parameter 1 and is only used by the tests.
"""
function electron(k0::NTuple{3,Float64}, v0::Int, P::Params, M::Model, rA, rB, rBp, rC, rD;
                  mode::Symbol = :none, rb::Bool = true, tparams = 1:7, trace = nothing)
    k = [k0...]
    v = v0
    t = 0.0
    c = zeros(13)
    wk = Work()
    c2 = wk.c2
    θ = M.θ
    Gs = P.Gs
    sc = ScoreAcc()
    tr = TripleAcc()
    gA = zeros(7)              # group rates at the start of the current flight
    gB = zeros(7)              # ... and at its end
    Vint = 0.0
    nviol = 0                  # candidates with Γ_tot > Γ*
    ncap = 0                   # candidates above the energy cap
    nsteps = 0
    ee = ekin(k, v)
    gA_valid = false
    u0 = mode === :none ? 0.0 : rand(copy(rBp))     # first B' draw; B' itself is not advanced
    s_next = mode === :insert ? randexp(rD) / P.lam : Inf

    while true
        tn = min(t + randexp(rA) / Gs, P.T)
        ks = (k[1], k[2], k[3])
        Vbefore = Vint
        es, ee, I = flight!(k, v, P, t, tn)
        Vint += I
        tot = thresholds!(c, ee, M)                 # rates at the candidate energy

        if rb
            if !gA_valid
                thresholds!(c2, es, M)
                for p in 1:7
                    gA[p] = group_rate(c2, p)
                end
            end
            for p in 1:7
                gB[p] = group_rate(c, p)
            end
            flight_rate_integral!(sc.Iint, ks, v, P, M, tn - t, gA, gB, wk)
        end

        if mode === :insert
            # insertion proposals from the independent Poisson stream D (rate Λ0)
            while s_next < tn
                s = s_next
                if s < P.T
                    kss = kat(ks, P, s - t)
                    eps_s = ekin(kss, v)
                    thresholds!(c2, eps_s, M)
                    Is = 0.0                        # ∫ v·dir dt from the flight start to s
                    if s > P.T0
                        if P.E == 0.0
                            Is = vdir(ks, v, es, P.dir) * (s - max(t, P.T0))
                        else
                            ea = t >= P.T0 ? es : ekin(kat(ks, P, P.T0 - t), v)
                            Is = (eps_s - ea) / (q0 * P.E)
                        end
                    end
                    for p in tparams
                        Gp = group_rate(c2, p)
                        Gp > 0.0 || continue
                        w = 2Gp / θ[p] / P.lam      # Γ'_p(ε_s) / Λ0
                        trace === nothing || p != 1 || push!(trace, (s, w))
                        tr.W[p] += w
                        if rand(rC) < w / tr.W[p]
                            tr.alt[p] = Alt(s, kss, v, tn, (k[1], k[2], k[3]), copy(rA), copy(rB),
                                            Vbefore + Is, Vint, true, p, mechanism(eps_s, p, M, u0))
                        end
                    end
                end
                s_next += randexp(rD) / P.lam
            end
        end

        t = tn
        t >= P.T && break
        nsteps += 1
        tot > Gs && (nviol += 1)
        ee > P.epsmax && (ncap += 1)
        u = rand(rA) * Gs
        v, evt, jc = step_u!(k, v, ee, c, u, rB)

        if evt != 0
            # real event: score term Γ'_j/Γ_j = 2/θ_p
            p = proc_param(evt, jc)
            sc.S[p] += 2 / θ[p]
            sc.Sev[p] += 2 / θ[p]
            if rb
                # acoustic scattering is elastic, so the rates at the new start are known
                gA_valid = evt == 2
                gA_valid && (gA .= gB)
            end
        else
            # null event: score term −Γ'_p/(Γ* − Γ_tot), which is also the flip weight w_c
            den = Gs - tot
            for p in 1:7
                Gp = group_rate(c, p)
                Gp > 0.0 || continue
                w = 2Gp / θ[p] / den
                sc.S[p] -= w
                if mode === :flip && p in tparams
                    tr.W[p] += w
                    if rand(rC) < w / tr.W[p]
                        kk = (k[1], k[2], k[3])
                        tr.alt[p] = Alt(t, kk, v, t, kk, copy(rA), copy(rB), Vint, Vint, false, p,
                                        mechanism(ee, p, M, u0))
                    end
                end
            end
            if rb
                gA_valid = true
                gA .= gB
            end
        end
    end

    V = Vint / (P.T - P.T0)
    tr.value = V
    Y = fill(NaN, 7)
    g = zeros(7)
    rsteps = 0
    rviol = 0
    rcap = 0
    if mode !== :none
        for p in tparams
            a = tr.alt[p]
            a === nothing && continue
            Y[p], n, nv, nc = replay(a, P, M, copy(rBp); insert = true)
            rsteps += n
            rviol += nv
            rcap += nc
            g[p] = tr.W[p] * (Y[p] - V)
        end
    end
    SRB = [sc.Sev[p] - 2 / θ[p] * sc.Iint[p] for p in 1:7]      # Σ Γ'_j/Γ_j − ∫ Γ'_p dt
    return (v = V, S = copy(sc.S), SRB = SRB, Iint = copy(sc.Iint), g = g, Y = Y, W = copy(tr.W),
            alt = tr.alt, viol = nviol + rviol, cap = ncap + rcap, rviol = rviol, rcap = rcap,
            eps_end = ee, steps = nsteps, rsteps = rsteps, value = tr.value)
end

# Continue a trajectory from (k, v, t) with streams rA and rB until T.
# Returns (∫ v·dir dt, candidates, guard violations, cap counts).
function continue_flights!(k, v::Int, t::Float64, Vint::Float64, rA, rB, P::Params, M::Model, c)
    n = 0
    nv = 0
    nc = 0
    while true
        tn = min(t + randexp(rA) / P.Gs, P.T)
        _, ee, I = flight!(k, v, P, t, tn)
        Vint += I
        t = tn
        t >= P.T && break
        n += 1
        thresholds!(c, ee, M) > P.Gs && (nv += 1)      # guard is checked on alternatives too
        ee > P.epsmax && (nc += 1)
        u = rand(rA) * P.Gs
        v, _, _ = step_u!(k, v, ee, c, u, rB)
    end
    return Vint, n, nv, nc
end

"""
    replay(a, P, M, rBp; insert = true)

Run the alternative trajectory of `a` to the end and return (Y, candidates, guard
violations, cap counts). With `insert = false` the stored event is not applied, so the
replay must reproduce the primal V exactly; the tests use this to check the coupling.
"""
function replay(a::Alt, P::Params, M::Model, rBp; insert::Bool = true)
    k = [a.k...]
    v = a.v
    rA = copy(a.rA)
    rB = copy(a.rB)
    c = zeros(13)

    if !a.is_insert
        insert && (v = apply_event!(k, v, ekin(k, v), a, rBp))
        Vint, n, nv, nc = continue_flights!(k, v, a.t, a.prefix, rA, rB, P, M, c)
        return Vint / (P.T - P.T0), n, nv, nc
    end

    if insert
        v = apply_event!(k, v, ekin(k, v), a, rBp)
        # same candidate clock: the next candidate is still at tn
        _, ee, I = flight!(k, v, P, a.t, a.tn)
        Vint = a.prefix + I
    else
        k[1], k[2], k[3] = a.k_end
        ee = ekin(k, v)
        Vint = a.prefix_tn
    end
    t = a.tn
    n = 0
    nv = 0
    nc = 0
    if t < P.T
        n += 1
        thresholds!(c, ee, M) > P.Gs && (nv += 1)
        ee > P.epsmax && (nc += 1)
        u = rand(rA) * P.Gs
        v, _, _ = step_u!(k, v, ee, c, u, rB)
        Vint, n2, nv2, nc2 = continue_flights!(k, v, t, Vint, rA, rB, P, M, c)
        n += n2
        nv += nv2
        nc += nc2
    end
    return Vint / (P.T - P.T0), n, nv, nc
end

# -----------------------------------------------------------------------------
# Initial state and ensemble drivers
# -----------------------------------------------------------------------------

# Start from a 300 K Maxwellian (parabolic-band energy distribution) in a random valley.
function thermal_start(rA, P::Params)
    v = rand(rA, 1:6)
    eps = kT * (randexp(rA) + 0.5randn(rA)^2)
    P.valley0 > 0 && (v = P.valley0)
    k = isotropic!(zeros(3), v, eps, rA)
    return (k[1], k[2], k[3]), v
end

se_of(x) = std(x) / sqrt(length(x))

"""
    run_ensemble(N, P, θ; seed, mode = :none, rb = true, tparams = 1:7)

Simulate `N` independent electrons and return the mean drift velocity together with the
7-component gradients of the score (+ baseline), the RB score (+ baseline) and, if `mode`
is `:flip` or `:insert`, the corresponding triple. Both baselines are leave-one-out means.
Each electron has its own seeded streams, so the result does not depend on the number of
threads. The per-electron samples are returned as well (`V`, `GS`, `GR`, `G`, `W`, `Y`, `I`).
"""
function run_ensemble(N::Int, P::Params, θ; seed::Integer, mode::Symbol = :none, rb::Bool = true,
                      tparams = 1:7)
    M = Model(θ, P.active)
    V = zeros(N)
    S = zeros(7, N)
    SR = zeros(7, N)
    G = zeros(7, N)
    W = zeros(7, N)
    Y = fill(NaN, 7, N)
    I = zeros(7, N)
    steps = zeros(Int, N)
    rsteps = zeros(Int, N)
    viol = zeros(Int, N)
    cap = zeros(Int, N)
    rviol = zeros(Int, N)

    t0 = time()
    Threads.@threads for i in 1:N
        rA, rB, rBp, rC, rD = streams(seed, i)
        k0, v0 = thermal_start(rA, P)
        o = electron(k0, v0, P, M, rA, rB, rBp, rC, rD; mode, rb, tparams)
        V[i] = o.v
        S[:, i] .= o.S
        SR[:, i] .= o.SRB
        G[:, i] .= o.g
        W[:, i] .= o.W
        Y[:, i] .= o.Y
        I[:, i] .= o.Iint
        steps[i] = o.steps
        rsteps[i] = o.rsteps
        viol[i] = o.viol
        cap[i] = o.cap
        rviol[i] = o.rviol
    end
    secs = time() - t0

    b = (sum(V) .- V) ./ (N - 1)                   # leave-one-out baseline
    GS = (V .- b)' .* S
    GR = (V .- b)' .* SR
    return (v = mean(V), se_v = se_of(V), N = N, seconds = secs, mode = mode,
            score = vec(mean(GS; dims = 2)), se_score = [se_of(GS[p, :]) for p in 1:7],
            rb = vec(mean(GR; dims = 2)), se_rb = [se_of(GR[p, :]) for p in 1:7],
            triple = vec(mean(G; dims = 2)), se_triple = [se_of(G[p, :]) for p in 1:7],
            viol = sum(viol), cap = sum(cap), rviol = sum(rviol), steps = sum(steps),
            rsteps = sum(rsteps),
            V = V, GS = GS, GR = GR, G = G, W = W, Y = Y, I = I)
end

"Run the +h and −h electrons of a CRN pair, each with identical copies of every stream."
function fd_pair(k0, v0, P::Params, Mp::Model, Mm::Model, rA, rB, rBp, rC, rD)
    op = electron(k0, v0, P, Mp, copy(rA), copy(rB), copy(rBp), copy(rC), copy(rD); rb = false)
    om = electron(k0, v0, P, Mm, copy(rA), copy(rB), copy(rBp), copy(rC), copy(rD); rb = false)
    return op, om
end

"""
    run_fd(N, P, θ, hrel; seed, params = 1:7)

Central finite differences with common random numbers: for each parameter p in `params`,
V(θ + h e_p) and V(θ − h e_p) are simulated with the same streams, h = hrel · θ_p.
"""
function run_fd(N::Int, P::Params, θ, hrel::Float64; seed::Integer, params = 1:7)
    θv = collect(Float64, θ)
    h = hrel .* θv
    Mp = [Model(θv .+ h[p] .* (1:7 .== p), P.active) for p in 1:7]
    Mm = [Model(θv .- h[p] .* (1:7 .== p), P.active) for p in 1:7]
    D = zeros(7, N)
    nz = zeros(Int, 7, N)
    viol = zeros(Int, N)
    cap = zeros(Int, N)

    t0 = time()
    Threads.@threads for i in 1:N
        rA, rB, rBp, rC, rD = streams(seed, i)
        k0, v0 = thermal_start(rA, P)
        for p in params
            op, om = fd_pair(k0, v0, P, Mp[p], Mm[p], rA, rB, rBp, rC, rD)
            D[p, i] = (op.v - om.v) / (2h[p])
            nz[p, i] = op.v != om.v
            viol[i] += op.viol + om.viol
            cap[i] += op.cap + om.cap
        end
    end
    secs = time() - t0

    return (grad = vec(mean(D; dims = 2)), se = [se_of(D[p, :]) for p in 1:7], h = h, seconds = secs,
            nonzero_frac = vec(mean(nz; dims = 2)), viol = sum(viol), cap = sum(cap), D = D)
end
