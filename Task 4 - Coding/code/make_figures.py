"""Plot the 1-ps window means of the transient drift velocity v(t), with their standard
errors, for each field and direction. The late mean, the per-run T0(E) and the T0 used
downstream are marked.

Reads outputs/t0_window.csv, t0_selection.csv and t0_choice.csv and writes
figures/fig_window.pdf.

Usage: python3 -I code/make_figures.py [project root] [outputs dir] [figures dir]
"""
import csv
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

root = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), ".."))
out = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else os.path.join(root, "outputs")
figdir = os.path.abspath(sys.argv[3]) if len(sys.argv) > 3 else os.path.join(root, "figures")


def read(name):
    with open(os.path.join(out, name), newline="") as f:
        return list(csv.DictReader(f))


win = read("t0_window.csv")
sel = read("t0_selection.csv")
choice = read("t0_choice.csv")[0]
T0 = float(choice["T0_ps"])
fallback = choice["rule_status"] != "PASS"
runs = [(r["direction"], r["E_Vcm"]) for r in sel]

fig, axes = plt.subplots(2, 4, figsize=(14, 6.5), sharex=True)
for ax, (d, E) in zip(axes.flat, runs):
    w = [r for r in win if r["direction"] == d and r["E_Vcm"] == E]
    t = [0.5 * (float(r["window_start_ps"]) + float(r["window_end_ps"])) for r in w]
    m = [float(r["mean_cms"]) for r in w]
    s = [float(r["se_cms"]) for r in w]
    ax.fill_between(t, [a - b for a, b in zip(m, s)], [a + b for a, b in zip(m, s)], color="#9ecae1", label="± SE")
    ax.plot(t, m, color="#08519c", lw=1.2, label="1-ps window mean")

    srow = next(r for r in sel if r["direction"] == d and r["E_Vcm"] == E)
    ax.axhline(float(srow["late_mean_cms"]), color="0.4", ls=":", lw=1, label="late mean [20,40] ps")
    ax.axvline(float(srow["T0_ps"]), color="#e6550d", ls="--", lw=1,
               label=f"T0(E) = {float(srow['T0_ps']):g} ps ({srow['pass']})")
    ax.axvline(T0, color="#a50f15", lw=1.5, label=f"T0 used = {T0:g} ps" + (" (fallback)" if fallback else ""))
    ax.set_title(f"[{d}]  E = {float(E):g} V/cm", fontsize=9)
    ax.set_xlabel("t (ps)")
    ax.set_ylabel("v (cm/s)")
    ax.legend(fontsize=6, loc="lower right")

fig.suptitle(f"Window means of v(t) ± SE (N per run = {choice['N_per_run']}); "
             f"T0 = {T0:g} ps, T = {float(choice['T_ps']):g} ps", fontsize=11)
fig.tight_layout()
os.makedirs(figdir, exist_ok=True)
fig.savefig(os.path.join(figdir, "fig_window.pdf"))
print("saved figures/fig_window.pdf")
