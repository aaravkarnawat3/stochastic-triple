Outputs of the silicon EMC pipeline (written by code/finalize.jl; do not edit by hand).
T0 = 16 ps and T = 24 ps: window rule FAIL (rule failed at 111/5000; these are the fallback values). Files: t0_choice.csv, t0_selection.csv, t0_window.csv, transient_vt.csv; figures/fig_window.pdf.
stage_checks.csv / diagnostics.csv: gradient checks per stage, field and parameter (flip, insertion, score+baseline, RB, CRN-FD h=0.05/0.02).
stage1_ratio.csv: stage (i) v(9)/v(12). canali_comparison.csv / canali_check.csv: simulation vs data/canali_300K.csv.
cost.csv: measured 7-parameter wall-clock time and work-normalised variance. replicate_calibration.csv: SE calibration.
calibration_*.csv: gradient-descent calibration (synthetic recovery and Canali fit), one row per iteration.
guard_audit.csv: Γ* guard and energy-cap counts (primal + replay candidates) for re-executed runs, with reproduction checks.
rule_status.csv, SUMMARY.md, ../latex/verification_table.tex: one rule table. claims_audit.csv: output of code/audit_claims.jl.
logs/: run, test and digitisation logs with their SHA-256 manifests. run1_prefix_bug/: an early run with a since-fixed bug, kept for reference.
