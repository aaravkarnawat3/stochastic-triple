"""Plot the running average of the transient drift velocity v(t) for each field and direction:
v(t) in 0.1-ps bins, a centred sliding average over 11 bins (1.1 ps), the cumulative
average (1/t) ∫_0^t v dt', the late mean over [20, 40] ps, the per-run T0(E) and the T0
used downstream.

This only plots the stored CSVs (outputs/transient_vt.csv, t0_selection.csv and
t0_choice.csv); it does not change any number. Writes figures/fig_running_average.pdf.

Usage: python3 -I code/plot_running_average.py [project root]
"""
import csv
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

root = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), ".."))


def read(name):
    with open(os.path.join(root, "outputs", name), newline="") as f:
        return list(csv.DictReader(f))


tv = read("transient_vt.csv")
sel = read("t0_selection.csv")
choice = read("t0_choice.csv")[0]
t = [float(r["t_ps"]) for r in tv]
T0 = float(choice["T0_ps"])
fallback = choice["rule_status"] != "PASS"

fig, axes = plt.subplots(2, 4, figsize=(14, 6.5), sharex=True)
for ax, s in zip(axes.flat, sel):
    d, E = s["direction"], s["E_Vcm"]
    v = [float(r[f"v_cms_{d}_{E}"]) for r in tv]

    # centred sliding average over 11 bins (shorter at the ends)
    mov = [sum(v[max(0, i - 5):i + 6]) / len(v[max(0, i - 5):i + 6]) for i in range(len(v))]

    # cumulative average
    cum, acc = [], 0.0
    for i, x in enumerate(v):
        acc += x
        cum.append(acc / (i + 1))

    ax.plot(t, v, color="0.75", lw=0.6, label="v(t), 0.1-ps bins")
    ax.plot(t, mov, color="#08519c", lw=1.2, label="running average, 1.1-ps sliding (11 bins)")
    ax.plot(t, cum, color="#31a354", lw=1.2, ls="--", label="cumulative running average")
    ax.axhline(float(s["late_mean_cms"]), color="0.3", ls=":", lw=1, label="late mean [20,40] ps")
    ax.axvline(float(s["T0_ps"]), color="#e6550d", ls="--", lw=1, label=f"T0(E) = {float(s['T0_ps']):g} ps ({s['pass']})")
    ax.axvline(T0, color="#a50f15", lw=1.5, label=f"T0 used = {T0:g} ps" + (" (fallback)" if fallback else ""))
    ax.set_title(f"[{d}]  E = {float(E):g} V/cm", fontsize=9)
    ax.set_xlabel("t (ps)")
    ax.set_ylabel("v (cm/s)")
    ax.legend(fontsize=5.5, loc="lower right")

title = (f"Running average of v(t) (N per run = {choice['N_per_run']}); "
         f"T0 = {T0:g} ps, T = {float(choice['T_ps']):g} ps")
if fallback:
    title += f" (window rule failed at {choice['failed_runs']}; fallback values)"
fig.suptitle(title, fontsize=10)
fig.tight_layout()
os.makedirs(os.path.join(root, "figures"), exist_ok=True)
fig.savefig(os.path.join(root, "figures", "fig_running_average.pdf"))
print("saved figures/fig_running_average.pdf")
