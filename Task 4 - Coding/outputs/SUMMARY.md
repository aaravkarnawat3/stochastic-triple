OVERALL STATUS: NOT ALL PASS: T0_WINDOW_SELECTION=FAIL, RESOLUTION_STAGE_iii=UNRESOLVED, CANALI_VD_COMPARISON=FAIL

Auto-generated from the in-memory rule table (same table as outputs/rule_status.csv and latex/verification_table.tex).

| Rule ID | Measured | Threshold | Status | Source |
|---|---|---|---|---|
| `UNIT_TESTS_T01_T40` | TEST SUITE SUMMARY: 40/40 PASS (threads = 4) | 40/40 PASS | **PASS** | `outputs/logs/tests_20261008_125915_t4.log` |
| `T0_WINDOW_SELECTION` | T0 = 16 ps, T = 24 ps; per-run T0(E): 001/1000: 1 PASS; 001/5000: 2 PASS; 001/10000: 2 PASS; 001/50000: 1 PASS; 111/1000: 12 PASS; 111/5000: 16 FAIL; 111/10000: 1 PASS; 111/50000: 1 PASS | every 1-ps window from T0 to 20 ps: \|diff\| < max(0.5% m, 2 SE) | **FAIL** | `outputs/t0_selection.csv` |
| `GRADCHECK_STAGE_i` | 3 resolved field×param rows; max \|z\| = 2.65; 1/12 with \|z\| ≥ 1.96 (binomial p = 0.460) | 5.1: no \|z\| > 3 and misses consistent with 5 % | **PASS** | `outputs/stage_checks.csv` |
| `RESOLUTION_STAGE_i` | all 3 rows resolved | SNR_FD = \|g_FD\|/SE ≥ 3 | **PASS** | `outputs/stage_checks.csv` |
| `GRADCHECK_STAGE_ii` | 6 resolved field×param rows; max \|z\| = 1.45; 0/24 with \|z\| ≥ 1.96 (binomial p = 0.631) | 5.1: no \|z\| > 3 and misses consistent with 5 % | **PASS** | `outputs/stage_checks.csv` |
| `RESOLUTION_STAGE_ii` | all 6 rows resolved | SNR_FD = \|g_FD\|/SE ≥ 3 | **PASS** | `outputs/stage_checks.csv` |
| `GRADCHECK_STAGE_iii` | 13 resolved field×param rows; max \|z\| = 2.28; 1/52 with \|z\| ≥ 1.96 (binomial p = 0.521) | 5.1: no \|z\| > 3 and misses consistent with 5 % | **PASS** | `outputs/stage_checks.csv` |
| `RESOLUTION_STAGE_iii` | UNRESOLVED rows: 1000 V/cm DtK_g1 (SNR 0.77); 1000 V/cm DtK_g2 (SNR 0.22); 1000 V/cm DtK_f1 (SNR 2.3); 1000 V/cm DtK_f3 (SNR 0.9); 10000 V/cm DtK_f1 (SNR 1.08); 10000 V/cm DtK_f2 (SNR 2.7); 10000 V/cm DtK_f3 (SNR 1.0); 50000 V/cm DtK_f1 (SNR 0.37) | SNR_FD = \|g_FD\|/SE ≥ 3 | **UNRESOLVED** | `outputs/stage_checks.csv` |
| `FD_STEP_AGREEMENT` | max \|z\| = 2.25; 1/22 with \|z\| ≥ 1.96 (binomial p = 1.000) | 5.1 rule on z_steps | **PASS** | `outputs/stage_checks.csv` |
| `TRIPLE_EQUIVALENCE` | max \|z\| = 1.53; 0/22 with \|z\| ≥ 1.96 (binomial p = 0.625) | 5.1 rule | **PASS** | `outputs/stage_checks.csv` |
| `GAMMA_STAR_GUARD` | stage_checks 0; transient 0; canali_comparison.csv 0; stage1_ratio.csv 0; calibration_synthetic.csv 0; calibration_canali.csv 0; guard_audit.csv (176 re-executed runs incl. replays) 0 | 0 in every run | **PASS** | `outputs/stage_checks.csv; t0_selection.csv; canali_comparison.csv; stage1_ratio.csv; calibration_*.csv; guard_audit.csv` |
| `ENERGY_CAP` | stage_checks 0; transient 0; canali_comparison.csv 0; stage1_ratio.csv 0; calibration_synthetic.csv 0; calibration_canali.csv 0; guard_audit.csv (176 re-executed runs incl. replays) 0 | 0 (Amendment 1) | **PASS** | `same files` |
| `STAGE1_RATIO_PRECISION` | 3·SE = 0.1201 | ≤ 0.1778 | **PASS** | `outputs/stage1_ratio.csv` |
| `STAGE1_RATIO_AGREEMENT` | 1.7602 ± 0.0400 vs 1.7778 | \|ratio − target\| ≤ 3 SE | **PASS** | `outputs/stage1_ratio.csv` |
| `HEAVY_TAIL_DIAGNOSTICS` | max top-10 share 0.0035; max kurtosis 25.4 (insert 10000 V/cm i Xi_d) | top-10 share ≤ 0.05 and kurtosis ≤ 50 (Amendment 1) | **PASS** | `outputs/diagnostics.csv` |
| `SE_CALIBRATION` | 3/35 CIs exclude 1 (binomial p = 0.254); median C_R 0.997, bootstrap 95% CI [0.952, 1.095]: consistent with calibrated SEs | misses consistent with 5 % (binomial p ≥ 0.05; Amendment 2B) | **PASS** | `outputs/replicate_calibration.csv` |
| `CANALI_DATA_VALID` | VALID (38 rows, direction <111>) | VALID | **PASS** | `data/canali_300K.csv` |
| `CANALI_VD_COMPARISON` | 400: -5.0 % PASS; 1000: -10.2 % FAIL; 2000: -7.5 % PASS; 5000: -2.4 % PASS; 10000: 1.3 % PASS; 20000: 6.2 % PASS; 50000: 5.8 % PASS | \|sim − exp\| < max(10 % exp, 2 SE_sim) at every field | **FAIL** | `outputs/canali_comparison.csv` |
| `CANALI_MU0` | sim 1357 ± 39 vs target 1491 ± 18 (-8.9 %); Table I stated 1450 (-6.4 %) | \|sim − target\| < max(10 %, 2 SE) | **PASS** | `outputs/canali_check.csv` |
| `CANALI_VSAT` | sim 1.137e+07 ± 9.9e+04 vs target 1.047e+07 ± 2.3e+05 (+8.6 %); Table I stated 1.05e+07 (+8.3 %) | \|sim − target\| < max(10 %, 2 SE) | **PASS** | `outputs/canali_check.csv` |
| `COST_7PARAM_E1000` | score 6.9s, median WNV/score 1.00; rb 13.1s, median WNV/score 1.90; flip 29.0s, median WNV/score 11.48; insert 31.9s, median WNV/score 12.62; fd_h05 99.4s, median WNV/score 36.94 | recorded (no pass rule) | **INFO** | `outputs/cost.csv` |
| `COST_7PARAM_E10000` | score 7.3s, median WNV/score 1.00; rb 13.9s, median WNV/score 1.90; flip 30.4s, median WNV/score 19.85; insert 32.9s, median WNV/score 21.56; fd_h05 100.6s, median WNV/score 31.25 | recorded (no pass rule) | **INFO** | `outputs/cost.csv` |
| `COST_7PARAM_E50000` | score 7.2s, median WNV/score 1.00; rb 14.8s, median WNV/score 2.04; flip 31.6s, median WNV/score 39.56; insert 34.9s, median WNV/score 43.72; fd_h05 104.6s, median WNV/score 9.18 | recorded (no pass rule) | **INFO** | `outputs/cost.csv` |
| `CALIBRATION_SYNTHETIC_XI` | Ξ̂_d = 9.0831 ± 0.0510 | \|Ξ̂ − 9\| ≤ 3 SE (Amendment 2B) | **PASS** | `outputs/calibration_synthetic.csv` |
| `CALIBRATION_CANALI` | Xi_d 9.611; DtK_g1 0.5028; DtK_g2 0.803; DtK_g3 9.585; DtK_f1 0.3007; DtK_f2 1.987; DtK_f3 1.963; L(θ0) → L(θ̂): 1.226e+12 → 4.678e+11 | report whatever it converges to | **INFO** | `outputs/calibration_canali.csv` |
| `INTEGRITY_HASHES` | all 21 files MATCH | all MATCH | **PASS** | `outputs/logs/manifest_20261008_130101.txt` |

T0 = 16 ps, T = 24 ps (outputs/t0_choice.csv).
