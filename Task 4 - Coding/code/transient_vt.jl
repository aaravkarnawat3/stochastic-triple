# Transient drift velocity v(t) and the choice of the averaging window [T0, T].
#
# Rule (fixed before the run, outputs/PREREGISTERED_RULES.md §9.B):
#   - the late mean m is the average of v over [20, 40] ps;
#   - candidate T0 values are 1, 2, ..., 16 ps;
#   - T0 passes if every 1-ps window from T0 to 20 ps has |mean(v_W − m)| < max(0.5 % |m|,
#     2 SE_diff), with the SE taken across electrons;
#   - T0(E) is the smallest passing candidate, and the global T0 is the largest T0(E);
#   - if any run fails, the fallback T0 = 16 ps is used. In all cases T = T0 + 8 ps.
#
# Fields 1e3, 5e3, 1e4 and 5e4 V/cm, along [001] and along <111> (the Canali direction).

include(joinpath(@__DIR__, "section4.jl"))
include(joinpath(@__DIR__, "infra.jl"))

const OUT = get(ENV, "S4_OUT", joinpath(@__DIR__, "..", "outputs"))
mkpath(OUT)
const T_MAX = 40e-12
const NBINS = 400
const DT_BIN = T_MAX / NBINS                       # 0.1 ps
const FIELDS = [1e3, 5e3, 1e4, 5e4]
const DIRS = [("001", DIR001), ("111", DIR111)]
const N_EL = parse(Int, get(ENV, "S4_N_TRANSIENT", "100000"))

println("Transient study: T_MAX = 40 ps, 0.1-ps bins, N = $N_EL per run, threads = $(Threads.nthreads())")
# These are read inside the hot loop, so they must be const (non-const globals made the
# first attempt about five times slower).
const Gs = gamma_star(ALL_ON)
const M = Model(THETA0, ALL_ON)

# Simulate N_EL electrons from t = 0 to T_MAX and return the mean velocity of each electron
# in each 0.1-ps bin (NBINS × N_EL), plus the guard and cap counts.
function binned_run(E, dir, seed)
    P = Params(E, dir, T_MAX, 0.0, Gs, ALL_ON)
    vel = zeros(NBINS, N_EL)
    viol = Threads.Atomic{Int}(0)
    cap = Threads.Atomic{Int}(0)
    Threads.@threads for i in 1:N_EL
        rA, rB, rBp, rC, rD = streams(seed, i)
        k0, v0 = thermal_start(rA, P)
        k = [k0...]
        v = v0
        t = 0.0
        c = zeros(13)
        nv = 0
        nc = 0
        while t < T_MAX
            tn = min(t + randexp(rA) / Gs, T_MAX)
            ks = (k[1], k[2], k[3])
            _, ee, _ = flight!(k, v, P, t, tn)
            # split the flight over the bins it touches; within a bin ∫ v dt = Δε / (qE)
            b0 = max(1, 1 + floor(Int, t / DT_BIN))
            b1 = min(NBINS, 1 + floor(Int, tn / DT_BIN))
            for b in b0:b1
                tl = max(t, (b - 1) * DT_BIN)
                th = min(tn, b * DT_BIN)
                th > tl || continue
                vel[b, i] += (ekin(kat(ks, P, th - t), v) - ekin(kat(ks, P, tl - t), v)) / (q0 * P.E) / DT_BIN
            end
            t = tn
            t >= T_MAX && break
            tot = thresholds!(c, ee, M)
            tot > Gs && (nv += 1)
            ee > P.epsmax && (nc += 1)
            v, _, _ = step_u!(k, v, ee, c, rand(rA) * Gs, rB)
        end
        Threads.atomic_add!(viol, nv)
        Threads.atomic_add!(cap, nc)
    end
    return vel, viol[], cap[]
end

runs = []
trans_cols = Dict{String,Tuple{Vector{Float64},Vector{Float64}}}()
window_rows = []
sel_rows = []

for (d_idx, (dname, dir)) in enumerate(DIRS), (f_idx, E) in enumerate(FIELDS)
    seed = stage_seed(2026, 0, 0, f_idx + 16 * (d_idx - 1), 1)   # the [001] seeds are those of the original rule
    t0 = time()
    vel, viol, cap = binned_run(E, dir, seed)
    bm = vec(mean(vel; dims = 2))
    bs = vec(std(vel; dims = 2)) ./ sqrt(N_EL)
    tag = "$(dname)_$(Int(E))"
    trans_cols[tag] = (100 .* bm, 100 .* bs)

    # 1-ps window means ± SE (for figures/fig_window.pdf)
    for w in 0:39
        x = vec(mean(view(vel, 10w+1:10w+10, :); dims = 1))
        push!(window_rows, Any[dname, E, w, w + 1, 100mean(x), 100std(x) / sqrt(N_EL)])
    end

    # late mean per electron over [20, 40] ps
    m_el = vec(mean(view(vel, 201:400, :); dims = 1))
    m = mean(m_el)

    rec = nothing
    for cand in 1:16
        allpass = true
        worst = (z = -1.0, win = "", diff = 0.0, se = 0.0, thr = 0.0)
        for w in cand:19
            d = vec(mean(view(vel, 10w+1:10w+10, :); dims = 1)) .- m_el
            diff = mean(d)
            se = std(d) / sqrt(N_EL)
            thr = max(0.005abs(m), 2se)
            z = abs(diff) / se
            abs(diff) >= thr && (allpass = false)
            z > worst.z && (worst = (z = z, win = "$(w)-$(w+1) ps", diff = diff, se = se, thr = thr))
        end
        if allpass || cand == 16
            pk = argmax(bm)
            rec = Any[dname, E, allpass ? Float64(cand) : 16.0, worst.win, 100worst.diff, 100worst.se, worst.z,
                      100worst.thr, allpass ? "PASS" : "FAIL", (pk - 0.5) * DT_BIN * 1e12, 100bm[pk], 100bs[pk],
                      100m, viol, cap]
            break
        end
    end
    push!(sel_rows, rec)
    @printf("  [%s] E = %-6g V/cm: T0(E) = %.0f ps %s | worst window %s z = %.2f | late mean %.4e cm/s | viol %d cap %d | %.0f s\n",
            dname, E, rec[3], rec[9], rec[4], rec[7], rec[13], viol, cap, time() - t0)
end

allpass = all(r[9] == "PASS" for r in sel_rows)
T0ps = allpass ? maximum(r[3] for r in sel_rows) : 16.0
failed = [string(r[1], "/", Int(r[2])) for r in sel_rows if r[9] != "PASS"]
println(allpass ? "T0 rule: PASS at all runs; global T0 = $(T0ps) ps, T = $(T0ps + 8) ps" :
                  "T0 rule: FAIL at $(join(failed, "; ")); fallback T0 = 16 ps, T = 24 ps")

hdr = ["t_ps"]
tags = sort(collect(keys(trans_cols)))
for tg in tags
    push!(hdr, "v_cms_" * tg, "se_cms_" * tg)
end
write_csv(joinpath(OUT, "transient_vt.csv"), hdr,
          [vcat(Any[round((b - 0.5) * DT_BIN * 1e12, digits = 2)],
                reduce(vcat, [[trans_cols[tg][1][b], trans_cols[tg][2][b]] for tg in tags])) for b in 1:NBINS])
write_csv(joinpath(OUT, "t0_window.csv"),
          ["direction", "E_Vcm", "window_start_ps", "window_end_ps", "mean_cms", "se_cms"], window_rows)
write_csv(joinpath(OUT, "t0_selection.csv"),
          ["direction", "E_Vcm", "T0_ps", "worst_window", "worst_diff_cms", "worst_se_diff_cms", "worst_z",
           "thresh_cms", "pass", "peak_time_ps", "peak_v_cms", "peak_se_cms", "late_mean_cms", "viol", "cap"],
          sel_rows)
write_csv(joinpath(OUT, "t0_choice.csv"), ["T0_ps", "T_ps", "rule_status", "failed_runs", "n_runs", "N_per_run"],
          [Any[T0ps, T0ps + 8, allpass ? "PASS" : "FAIL", join(failed, "; "), length(sel_rows), N_EL]])
println("Saved transient_vt.csv, t0_window.csv, t0_selection.csv, t0_choice.csv")
