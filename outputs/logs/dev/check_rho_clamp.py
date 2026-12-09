"""Development check, not a result run.

code/calibrate.jl clamps the lag-1 autocorrelation rho to [0, 0.95], but Amendment 2B
(outputs/PREREGISTERED_RULES.md) defines K_eff = K (1 - rho) / (1 + rho) without a clamp.
This recomputes the synthetic-calibration z with and without the clamp from the stored files.

Usage (from the project folder): python3 -I outputs/logs/dev/check_rho_clamp.py
"""
import csv, statistics as st
rows = list(csv.DictReader(open("outputs/calibration_synthetic.csv")))
x = [float(r["Xi_d"]) for r in rows[-10:]]                       # rows 17-26 = iterations 16-25
summ = {(r["run"], r["param"]): r for r in csv.DictReader(open("outputs/calibration_summary.csv"))}
m_rep, se_rep = float(summ[("synthetic", "Xi_d")]["estimate_last10_mean"]), float(summ[("synthetic", "Xi_d")]["se"])
m, s = st.mean(x), st.stdev(x)
a, b = x[:-1], x[1:]; ma, mb = st.mean(a), st.mean(b)
rho = sum((u - ma) * (v - mb) for u, v in zip(a, b)) / (sum((u - ma) ** 2 for u in a) * sum((v - mb) ** 2 for v in b)) ** 0.5
def se_it(r): K = 10; return s / (K * (1 - r) / (1 + r)) ** 0.5
se_t = (se_rep ** 2 - se_it(0.95) ** 2) ** 0.5                     # target-SE term implied by the stored SE
for label, r in (("clamped rho = 0.95 (as run)", 0.95), (f"unclamped rho = {rho:.4f}", rho)):
    se = (se_it(r) ** 2 + se_t ** 2) ** 0.5
    print(f"{label}: mean {m:.5f} (stored {m_rep}), SE {se:.5f}, |Xi - 9|/SE = {abs(m - 9) / se:.2f} -> {'PASS' if abs(m - 9) <= 3 * se else 'FAIL'}")
print(f"implied target-SE term {se_t:.5f}; stored SE {se_rep}")
