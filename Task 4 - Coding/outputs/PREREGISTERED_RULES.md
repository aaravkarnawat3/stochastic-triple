# Preregistered Verification Rules and Protocols

**Date:** 2026-10-05  
**Project:** Bulk Silicon Ensemble Monte Carlo Gradient Estimation (Section 4)  
**Status:** Pre-registered before execution of primary runs

---

## 1. Governance and Execution Rules (Part 0)

1. **No Number Quoting Without Provenance:**
   No numerical result may appear in the LaTeX write-up (`latex/section4.tex`), console summaries, or report documents unless computed dynamically from an output CSV generated during that run. All claims in the write-up are audited against `outputs/claims_audit.csv`.
2. **Strict Pre-Registration:**
   All rules, thresholds, sample sizes, seeds, and predictions are frozen in this document prior to running the pipeline. Its SHA-256 hash is computed and logged at the start of execution.
3. **Run Once, Report Everything:**
   Simulations are run once according to the pre-registered protocol. No seed hunting or rerunning to achieve passing status is permitted. Failed checks are reported as failed alongside their exact metrics.
4. **Preservation of Artifacts:**
   Prior execution artifacts are archived in `outputs/archive_20261005/`. The initial prefix bug record is preserved in `outputs/run1_prefix_bug/`.
5. **Physics Invariance:**
   Physical constants, Kane nonparabolic dispersion, scattering rates, intervalley phonon coupling constants, random number stream alignment (3 stream-B draws per candidate), and leave-one-out baselines are invariant.

---

## 2. Seed Generation and Environment (Part 1)

All random seeds are constructed using deterministic 64-bit integer arithmetic via `splitmix64`:
$$\text{seed} = \text{splitmix64}\Big(\text{UInt64}(\text{base}) \oplus (\text{UInt64}(\text{rep}) \ll 48) \oplus (\text{UInt64}(\text{stage\_id}) \ll 32) \oplus (\text{UInt64}(\text{field\_idx}) \ll 16) \oplus \text{UInt64}(\text{purpose\_id})\Big)$$
where:
- $\text{base} = 2026$
- $\text{stage\_id} \in \{1: \text{Stage (i)}, 2: \text{Stage (ii)}, 3: \text{Stage (iii)}, 4: \text{Stage (iv)}\}$
- $\text{field\_idx} \in \{1, 2, \dots, K\}$ corresponds to the sorted field list for the stage.
- $\text{purpose\_id} \in \{1: \text{Primal/Score/Flip}, 2: \text{FD } (h=0.05), 3: \text{FD } (h=0.02), 4: \text{Insertion Triple}, 5: \text{Timing}\}$
- `rep` $\in \{0: \text{Main Run}, 1\dots 20: \text{Replicates}\}$.

No `hash(...)` calls on strings, symbols, or compound objects are permitted.

Environment logging:
- Julia version: 1.13.1
- Thread count: `Threads.nthreads()` (10 threads)
- SHA-256 hashes of `Project.toml`, `Manifest.toml`, and all `code/*.jl` files are recorded at runtime.

---

## 3. Experimental Targets (Part 2)

Single source of truth: `data/canali_300K.csv`. [2026-10-08 WITHDRAWN: the original text here quoted a μ0 target of 1446 cm²/Vs, a v_sat of 1.020e7 cm/s, a page "2268" and a <100> direction with no source; the received data file was an empty template. The original wording is preserved verbatim in `outputs/archive_20261008/PREREGISTERED_RULES.md`. Targets are now computed from the digitised file — see Amendment 2.]
- **Interpolation:** Log-log linear interpolation of digitized experimental data at simulated field points. Discrepancies are reported as percent differences: $100 \times (v_{\text{sim}} - v_{\text{exp}}) / v_{\text{exp}}$.

---

## 4. Transient Analysis and Window Selection (Part 3)

- **Transient Simulation:** $T_{\text{MAX}} = 20\text{ ps}$, bin width $\Delta t = 0.1\text{ ps}$ ($N_{\text{bins}} = 200$).
- **Fields:** $E \in \{10^3, 5\times 10^3, 10^4, 5\times 10^4\}\text{ V/cm}$ with $N = 100{,}000$ electrons per field. ($100\text{ V/cm}$ dropped from the $T_0$ study due to high stochastic noise at feasible $N$).
- **Displacement Tracking:** Individual electron displacements $\Delta z_i[b]$ are accumulated across bins so across-electron covariance is preserved.
- **$T_0$ Selection Rule:**
  1. Compute the late mean velocity $m$ over $[10, 20]\text{ ps}$ (bins 101–200).
  2. For candidate $T_0 \in \{1, 2, 3, 4, 5, 6, 7, 8\}\text{ ps}$, evaluate consecutive $1\text{ ps}$ windows $W = [t, t+1\text{ ps}]$ from $T_0$ to $10\text{ ps}$.
  3. Condition: $|\bar{v}_W - m| < \max(0.5\% \cdot m, 2 \cdot \text{SE}_{\text{diff}})$, where $\text{SE}_{\text{diff}}$ is the across-electron standard error of $(v_{i, W} - m_i)$.
  4. $T_0(E)$ is the smallest candidate satisfying the condition for all windows up to $10\text{ ps}$.
  5. Global $T_0 = \max_E T_0(E)$.
  6. Subsequent simulation window: $T_{W0} = T_0$, $T_W = T_0 + 8.0\text{ ps}$.

---

## 5. Diagnostic Metrics and Heavy-Tail Flagging (Part 4)

In `outputs/diagnostics.csv`, for each stage, field, and estimator:
- Mean, Standard Error ($\text{SE} = \text{SD}/\sqrt{N}$), Kurtosis $\kappa = \frac{\mathbb{E}[(x-\mu)^4]}{\sigma^4} - 3$, Top-10 Share $\sum_{k=1}^{10} |x_{(k)}| / \sum |x_i|$, Maximum Share $\max |x_i| / \sum |x_i|$.
- For Triples (Flip & Insertion): Fraction of electrons with alternative $\rho_{\text{alt}}$, mean total weight $\bar{W}$, correlation $\text{corr}(Y, V)$, $\text{Var}(Y - V)$, and $\text{Var}(Y) + \text{Var}(V)$.
- For FD: Nonzero contribution fraction $\rho_{\text{nz}} = \frac{1}{N}\sum \mathbf{1}(p.v \ne m.v)$.

**Heavy-Tail Rule:**
If Top-10 share $> 0.05$ or kurtosis $> 50$ for any estimator at a resolved field, flag row as `HEAVY-TAILED` in the CSV and report it explicitly in the write-up. Trimming or winsorizing is strictly prohibited.

---

## 6. Replicate Calibration and Verification Rules (Part 5)

$R = 20$ independent replicates per stage and field.

### A. SE Calibration Check
For each estimator, compute:
- Sample standard deviation of the $R$ point estimates: $s_R = \sqrt{\frac{1}{R-1}\sum_{r=1}^R (\hat{g}_r - \bar{g})^2}$.
- Mean of the reported standard errors: $\bar{\text{SE}} = \frac{1}{R}\sum_{r=1}^R \text{SE}_r$.
- Calibration ratio: $C_R = s_R / \bar{\text{SE}}$.
- $95\%$ Confidence Interval for $C_R$ based on $\chi^2_{R-1}$ distribution with $R-1 = 19$ degrees of freedom:
  $$\left[ C_R \sqrt{\frac{19}{\chi^2_{0.975, 19}}}, \; C_R \sqrt{\frac{19}{\chi^2_{0.025, 19}}} \right] = \left[ C_R \sqrt{\frac{19}{32.852}}, \; C_R \sqrt{\frac{19}{8.907}} \right] = [0.760 \, C_R, \; 1.460 \, C_R]$$
- **Rule:** The $95\%$ CI must contain $1.0$ at all resolved fields. If $1.0 \notin \text{CI}$, flag as `SE MISCALIBRATED`.

### B. Hypothesis Testing and Agreement Families
Evaluate $z$-scores against reference estimators across 3 independent families:
1. **Family 1 (Triple vs FD):** $z = (\hat{g}_{\text{triple}} - \hat{g}_{\text{FD}}) / \sqrt{\text{SE}_{\text{triple}}^2 + \text{SE}_{\text{FD}}^2}$
2. **Family 2 (Score vs FD):** $z = (\hat{g}_{\text{score}} - \hat{g}_{\text{FD}}) / \sqrt{\text{SE}_{\text{score}}^2 + \text{SE}_{\text{FD}}^2}$ (RB is reported alongside; $\text{corr}(z_{\text{score}}, z_{\text{RB}})$ recorded).
3. **Family 3 (FD Step Size):** $z = (\hat{g}_{\text{FD}, 0.05} - \hat{g}_{\text{FD}, 0.02}) / \sqrt{\text{SE}_{0.05}^2 + \text{SE}_{0.02}^2}$

**Pass Criterion:**
- At resolved fields, the proportion of $|z| \ge 1.96$ must be statistically consistent with the nominal $5\%$ false-positive rate under a two-sided binomial test ($\alpha = 0.05, R = 20$).
- No test may exhibit $|z| \ge 3.0$ at any resolved field.

---

## 7. Resolution and Low-Field Gradient Noise Policy (Part 6)

- Signal-to-Noise Ratio: $\text{SNR} = |\hat{g}| / \text{SE}$.
- **Resolved Field Criterion:** A field row is classified as `RESOLVED` if and only if:
  1. $\text{SNR}_{\text{FD}} \ge 3.0$ in the main run, AND
  2. $\text{SNR}_{\text{FD}} \ge 3.0$ in at least $80\%$ of replicates ($\ge 16/20$).
- Fields below $10^3\text{ V/cm}$ (e.g. $100\text{ V/cm}$ in Stage iii) where thermal drift scatter dominates gradient signal are classified as `UNRESOLVED (|g|/SE < 3); validation not claimed.`
- No pass/fail claims are asserted on noise.

---

## 8. Efficiency, Work-Normalized Variance, and Predictions (Part 7)

- Wall-clock seconds $T_{\text{wall}}$ measured with amortized runtime (median of 3 repeats on timing runs).
- Work-normalized variance: $\text{WNV} = T_{\text{wall}} \times \text{Var}(\hat{g}) = T_{\text{wall}} \times N \times \text{SE}^2$.
- Relative efficiency: $\text{Eff}_{\text{rel}} = \text{WNV} / \text{WNV}_{\text{score}}$.

**Pre-registered Theoretical Prediction (at resolved fields, e.g. $10^4\text{ V/cm}$):**
$$\text{WNV}_{\text{Score}} \approx \text{WNV}_{\text{RB}} < \text{WNV}_{\text{FD}} \ll \text{WNV}_{\text{Insertion Triple}} \le \text{WNV}_{\text{Flip Triple}}$$
Specifically:
1. In bulk silicon, the Triple estimator exhibits $6\times$ to $11\times$ higher standard error than the Score function (a variance penalty of $35\times$ to $120\times$), reversing the one-dimensional toy model result due to 3D phase-space trajectory divergence following momentum randomization.
2. The continuous insertion triple achieves equivalent expectation to the discrete flip triple ($\Delta / \text{SE}_{\Delta} < 3$), with bounded weights $w \le 1.0$, reducing extreme tail events compared to the unbounded discrete flip ratio $w = \Gamma' / (\Gamma^* - \Gamma_{\text{tot}})$.

---

## 9. Amendment 1 (2026-10-06): Revisions and Extensions

Pre-registered amendments enacted prior to execution on 2026-10-06:

### A. Provenance and Integrity Enforcement
1. **Startup & End-of-Run Hashing:** All source files (`code/*.jl`, `code/Project.toml`, `code/Manifest.toml`, `data/canali_300K.csv`, `outputs/PREREGISTERED_RULES.md`) must be hashed with SHA-256 and printed at the beginning of `outputs/run_<timestamp>.log`. At completion, timestamps and SHA-256 hashes of all output CSV files are appended to the log.
2. **Zero Modification Invariance:** No `code/*.jl` file may be modified after execution begins. `code/audit_claims.jl` explicitly verifies that current hashes match those logged at startup.
3. **Automated Rule Status Tracking:** All rules and amendments are recorded in `outputs/rule_status.csv` with measured value, threshold, PASS/FAIL/NOT RUN status, and source file. `outputs/SUMMARY.md` and the LaTeX verification table are generated directly from this CSV.

### B. Transient Analysis Extension and T0 Selection (Part 2)
1. **Extended Horizon:** The transient simulation duration is doubled to $T_{\\text{MAX}} = 40.0\\text{ ps}$ ($\\Delta t = 0.1\\text{ ps}$, $N_{\\text{bins}} = 400$).
2. **Late Mean Reference:** Late mean drift velocity $m$ is evaluated over $[20, 40]\\text{ ps}$ (bins 201–400).
3. **Window Rule:** For candidate $T_0 \\in \\{1, 2, \\dots, 16\\}\\text{ ps}$, consecutive $1\\text{ ps}$ windows $W = [t, t+1\\text{ ps}]$ up to $20\\text{ ps}$ are evaluated against $m$ using across-electron covariance:
   $$|\\bar{v}_W - m| < \\max(0.5\\% \\cdot |m|, 2 \\cdot \\text{SE}_{\\text{diff}})$$
4. **Resolution Protocol:**
   - If every evaluated field ($10^3, 5\\times 10^3, 10^4, 5\\times 10^4\\text{ V/cm}$) passes, global $T_0 = \\max_E T_0(E)$, and downstream duration $T = T_0 + 8.0\\text{ ps}$.
   - If any field fails, the failure is reported explicitly in `rule_status.csv`, `SUMMARY.md`, and the PDF with the failing field and worst $z$-score. A stated fallback $T_0 = 16.0\\text{ ps}$ ($T = 24.0\\text{ ps}$) is utilized, and downstream results are explicitly flagged as "computed with fallback T0."
5. **Overshoot Metrics:** Overshoot peak time $t_{\\text{peak}}$ and peak height $v_{\\text{peak}} \\pm \\text{SE}$ are extracted from `transient_vt.csv` with across-electron SE and recorded in `t0_selection.csv`.

### C. Resolution and SNR Classification (Part 3)
1. **Strict Resolution Rule:** A stage/field row is classified as `RESOLVED` if and only if:
   - $\\text{SNR}_{\\text{FD}} \\ge 3.0$ in the main run, AND
   - $\\text{SNR}_{\\text{FD}} \\ge 3.0$ in $\\ge 16/20$ independent replicates, AND
   - Field strength $E \\ge 1000\\text{ V/cm}$.
2. **Standardized Status Strings:**
   - `EXCLUDED (E < 1000 V/cm, pre-registered field cut; SNR_FD = x.x)`
   - `UNRESOLVED (SNR_FD < 3 in main run)`
   - `UNRESOLVED (SNR_FD >= 3 in only k/20 replicates)`
   - `PASS` or `PASS (miss < 3.0)` or `FAIL` for resolved fields.
3. **SE Calibration Audit:**
   - Evaluated across resolved rows only. Any resolved estimator whose $95\\%$ CI on $C_R$ excludes $1.0$ is classified as `SE MISCALIBRATED`.
   - The SE calibration rule is FAILED overall if any resolved row is miscalibrated; all miscalibrated rows are enumerated in `SUMMARY.md` and the PDF.
   - Median calibration ratio across all resolved rows is reported with a 1000-resample bootstrap $95\\%$ CI; conservatism (median $< 1.0$) is evaluated.
4. **Agreement Family Testing:**
   - Binomial test and max $|z|$ evaluated over resolved rows only, reported separately for:
     - Family 1: Flip & Insert Triples vs FD
     - Family 2: Score vs FD
     - Family 3: FD Step size ($h=0.05$ vs $h=0.02$)
     - Overall combined agreement.

### D. Experimental Data Provenance and Targets (Part 4)
1. **Template Quarantine:** `data/canali_300K.csv` is maintained as a blank template (`E_Vcm, v_cms, direction, figure_or_table, page, digitised_by, date, method`) pending student digitization from Canali et al. (1975) pp. 1045–1047.
2. **Enforcement Gate:** `targets.jl` refuses comparison unless `digitised_by`, `page` (within 1045–1047), and `direction` are filled. Unfilled data is reported as `"NOT RUN — experimental data not yet digitised"`, and the rule is recorded as `NOT RUN` without penalizing simulation physics.
3. **Pass Criterion (when digitised):** $|\\text{sim} - \\text{exp}| < \\max(10\\% \\cdot \\text{exp}, 2 \\cdot \\text{SE}_{\\text{sim}})$.
4. **Target Precision:** $\\mu_0$ and all $v_d$ reported with standard error ($\\text{SE}_{\\mu_0} = \\text{SE}_v / E$).

### E. Stage (i) Precision Guarantee (Part 5)
1. **Sample Size:** Stage (i) acoustic ratio check $v_d(\\Xi=9.0) / v_d(\\Xi=12.0)$ is evaluated at $N = 900{,}000$ electrons per parameter (using `triple = :none`) to satisfy the pre-registered precision requirement:
   $$3 \\cdot \\text{SE}_{\\text{ratio}} \\le 0.10 \\times \\text{target} = 0.1778$$
2. **Pass Rule:** $|\\hat{R} - 1.7778| \\le 3 \\cdot \\text{SE}_{\\hat{R}}$. If precision condition is unmet, rule is marked "Not run at the pre-registered precision."

### F. Multi-Field Cost and Scaling Benchmark (Part 6)
1. **Comprehensive Evaluation:** Timing and work-normalized variance are measured across all 6 resolved fields ($10^3, 10^4\\text{ V/cm}$ in Stage ii; $10^3, 5\\times 10^3, 10^4, 5\\times 10^4\\text{ V/cm}$ in Stage iii).
2. **Five Estimators:** Primal only, Primal+Score+RB, Primal+Flip Triple, Primal+Insertion Triple, CRN-FD ($h=0.05$).
3. **Protocol:** 3 repeats per configuration, recording all 3 in `cost.csv` and using median runtime.
4. **Full 7-Parameter Scaling Metric:**
   - Score / RB: 1 run (all parameters evaluated concurrently).
   - CRN-FD: $7\\times$ single-parameter cost.
   - Triple: 7 replay simulations.
   - Parameter break-even count where Score beats CRN-FD is explicitly computed.

---

## 10. Amendment 2A (2026-10-08): Task-4 test suite `code/test/runtests.jl` — rules fixed before the first run

Scope: 7-parameter code (θ = Ξ_d, D_tK g1,g2,g3,f1,f2,f3), checklist 4.1–4.14. Constants: checklist 1.9 (DECISIONS D3).
All seeds are fixed constants in `runtests.jl` (listed per test); they are never changed to obtain a pass.
z-rule = |ĝ − g_ref| / sqrt(SE² + SE_ref²) ≤ 3. "SE" of a variance = delta-method sqrt((m4 − s⁴)/M) (distribution-free,
asymptotically equal to the bootstrap SE). Table comparisons allow the table's own MC noise (same M → SE_tab = SE) and
its rounding: |v̂ − table| ≤ 3·sqrt(2)·SE + ½·(last printed digit).

| Test | Rule (pass if) | Settings |
|---|---|---|
| T01 | ForwardDiff dΓ_ac/dΞ_d equals 2Γ_ac/Ξ_d, rel. err ≤ 1e-12 | 60 energies 1e-4–2.5 eV, θ0 and 3 perturbed θ |
| T02 | ForwardDiff ∇_θ of each of the 13 rates equals the hand derivative for all 7 θ (rel ≤ 1e-12 where nonzero; exactly 0 otherwise) | energy grid + ħω_i(1 ± 1e-6) for all 6 modes |
| T03 | emission rate == 0 for ε ≤ ħω_i; > 0 at ε = ħω_i(1+1e-6) | all 6 modes |
| T04 | Kane velocity = (1/ħ)∂ε/∂k (ForwardDiff), rel ≤ 1e-10 | 600 random k, all 6 valleys |
| T05 | max Γ_tot/Γ* ≤ 1 on 4001-point grid to the cap | each stage Γ*, θ0 and every FD point θ ± 5 % e_p; calibration Γ* at the box corner |
| T06 | candidate clock (number and times of candidates) identical for θ and perturbed θ, same seed | 50 electrons, 4 perturbations |
| T07 | f-type → perpendicular axis (all 4 valleys reachable); g-type → opposite valley, same axis | all valleys × modes × u3 grid |
| T08 | ε' = ε ± ħω (intervalley) or ε' = ε (acoustic) at every scatter, rel ≤ 1e-9 | every process forced + 200 trajectories |
| T09 | zero-field final energies: KS p > 0.05 vs Kane–Maxwell g(ε)e^(−ε/kT) | N = 20 000, T = 4 ps, seed 13 |
| T10 | zero-field drift |mean| < 3 SE | same run as T09 |
| T11 | free flight Δk = (eE/ħ)Δt·dir, rel ≤ 1e-12; ∫v·dir dt from ε-difference equals 2000-point quadrature, rel ≤ 1e-6 | both directions |
| T12 | stream B advanced by exactly 3 draws per candidate (nulls included) | 200 electrons |
| T13 | flip replay with no flip reproduces V bit-for-bit, every parameter | 200 electrons, ≥ 100 alternatives |
| T14 | insertion replay with no insertion reproduces V bit-for-bit, every parameter | 200 electrons, ≥ 100 alternatives |
| T15 | identical output hash with 1 and 10 threads (subprocesses) and in-process | fixed seed |
| T16 | same seed → bit-identical output | flip, insert, FD |
| T17 | changing streams B′, C, D leaves V, S, S_RB and candidate count bit-identical | 100 electrons |
| T18 | naive ForwardDiff through Rung 1 thinning == 0 exactly | M = 10⁵ |
| T19 | Rung 1 (θ = T = 2) means within 3 SE of 2 for score, score+baseline, RB, flip; insertion exactly 2 | M = 10⁶ at Γ*/θ = 1.05, 2.5, 10; seeds 101, 102, 103 |
| T20–T22 | Rung 1 variances vs Appendix table (table rule above); insertion variance exactly 0 | same runs as T19 |
| T23 | |v̂ − law| ≤ 3 SE: score 33 + 40/(Γ*−2), flip T/(Γ*−θ) | Γ*/θ ∈ {1.05,1.25,2.5,5,10}; seeds 101–105 |
| T24 | insertion triple == T on every Rung 1 trajectory | all 3·10⁶ |
| T25 | Rung 2 (a = 3, θ = 2) means within 3 SE of −0.75, all 6 estimators | M = 4·10⁵ at 1.05, 2.5, 10; seeds 201–203 |
| T26 | Rung 2 variances vs Appendix (score; flip = summed flips, D4; insertion pruned; insertion integrated) | same runs |
| T27 | analytic θ + sqrt(Cθ/K) with C = 40, K = 33 rounds to 3.56; MC-fitted (K, C) give Γ*_opt within 3 SE of 3.56 | T23 runs |
| T28 | per parameter, mean(W_pruned − ∫Γ'_p dt) within 3 SE of 0 | Si stage iii, 10⁴ V/cm [001], T = 4 ps, T0 = 1 ps, N = 20 000, seed 2801 |
| T29 | PIT of the chosen insertion proposal (cumulative weight, randomised) KS p > 0.01 vs U(0,1) | Ξ_d, 5 000 electrons, seed 2901 |
| T30 | flip vs insertion triple |z| ≤ 3, each of 7 parameters | as T28, flip seed 3001, insert seed 3002 |
| T31 | Rung 1 mean(score) − mean(RB) within 3 SE (paired) | T19 runs |
| T32 | split-batch 2(v̂_A − v_m)ĝ_B mean within 3 SE of exact 2(θT − v_m)T | Rung 1, batches of 4, 2·10⁵ repeats, seed 3201 |
| T33 | FD h = 0.05 vs h = 0.02 (independent seeds) |z| ≤ 3, every parameter with nonzero FD | Si as T28, N = 5 000, seeds 3301/3302 |
| T34 | ≥ 50 alternatives at t < T0 and ≥ 50 % of them give Y ≠ V | Si 10⁴ V/cm, T = 4 ps, T0 = 2 ps, N = 2 000, flip and insert |
| T35 | CRN: with Mp == Mm the ± runs are bit-identical; with h > 0 the candidate counts of ± runs are equal | 200 electrons |
| T36 | every outputs/*.csv parses (Python csv and infra.read_csv) with field count == header; synthetic quoted CSV round-trips exactly | — |
| T37 | manifest check passes on an unmodified copy and FAILS after a one-byte change, showing both hashes | temp copy of code/section4.jl |
| T38 | rule_status.csv, SUMMARY.md, verification_table.tex and the status line give identical statuses | synthetic table; real outputs if present |
| T39 | validator rejects: header-only, column-shifted, < 6 rows, direction UNKNOWN, untraceable row; accepts data/canali_300K.csv | — |
| T40 | synthetic Ξ_d recovered: |Ξ̂ − 9| ≤ 3·SE, SE² = SE_iterates² + SE_target² | stage-(i) model, fields 1e3, 2e3, 3e3 V/cm, T = 4 ps, T0 = 1 ps, start Ξ = 12, 20 iterations, lr 0.06, Nv = Ng = 2 000, target N = 20 000, seeds 4001/4002 |

Final gate: the full suite passes 3 consecutive times — once with 1, once with 4 and once with 10 threads — with no code change in between.

---

## 11. Amendment 2B (2026-10-08): Task-4 result runs — settings and pass rules fixed before the run

Pipeline: `run_section4.command` (steps transient → stages → calibration → finalize → audit); one log `outputs/logs/run_<ts>.log`,
one SHA-256 manifest `outputs/logs/manifest_<ts>.txt` written at run start (includes this file). Threads: 4. Each result is run once;
a rerun only to fix a bug, with old outputs archived. Seeds: `stage_seed(base, rep, stage_id, field_idx, purpose)` (§2), values below.
Model: 7-parameter code, constants checklist 1.9 (D3); θ0 = (9.0, 0.5, 0.8, 11.0, 0.3, 2.0, 2.0); u_l; Γ* = 1.25·max Γ_tot(ε ≤ cap; Ξ = 15, D_tK = θ0) per stage.

**A. 4.9 T0 (transient_vt.jl).** Rule = Amendment 1 §9.B unchanged. Runs: E ∈ {1e3, 5e3, 1e4, 5e4} V/cm along [001] (seeds base 2026, stage 0, field 1–4, purpose 1 — as Amendment 1) and along ⟨111⟩ (field index 17–20). N = 100 000 per run, T_MAX = 40 ps, 0.1-ps bins. Global T0 = max over all 8 runs if all pass, else fallback 16 ps. T = T0 + 8 ps. Figure `figures/fig_window.pdf`.

**B. 4.10 / 5.4 staged gradient checks (run_stages.jl).** Field ∥ [001]. N = 100 000 per estimator per field.
- stage (i): one valley (start valley 1), acoustic only, Γ* to 4 eV, cap 4 eV, fields {1e3, 3e3, 1e4} V/cm (no saturation exists without inelastic loss; dev probe outputs/logs/dev/devstage_*.log); parameter Ξ_d.
- stage (ii): + g3 mode (absorption and emission), six valleys, fields {1e3, 1e4, 5e4}; parameters Ξ_d, D_tK_g3.
- stage (iii): all six valleys and 12 processes, fields {1e3, 1e4, 5e4}; all 7 parameters.
- seeds purpose: 1 score/RB, 2 FD h = 0.05, 3 FD h = 0.02, 4 insertion, 5 flip (rep 0, stage_id 1/2/3, field 1–3).
- Row (field × parameter) RESOLVED iff SNR_FD = |g_FD,0.05|/SE ≥ 3; otherwise UNRESOLVED (never PASS). Row PASS iff resolved, every |z| ≤ 3 (flip, insertion, score+baseline, RB vs FD 0.05; FD 0.05 vs 0.02) and 0 guard violations.
- Stage rule (5.1): over resolved rows, no |z| > 3 and the count of |z| ≥ 1.96 consistent with 5 % (exact two-sided binomial p ≥ 0.05). Same rule for FD step agreement (4.12, z_steps) and flip-vs-insertion equivalence (z from the two estimates).
- Guard: candidates with Γ_tot > Γ* = 0 in every result run (4.7); energy-cap count = 0 (Amendment 1).
- Heavy tails (Amendment 1): at resolved rows top-10 share ≤ 0.05 and kurtosis ≤ 50.
- Stage (i) ratio (Amendment 1 E, now one valley): 100 V/cm, N = 900 000 per Ξ ∈ {9, 12}, seeds purpose 10/11; pass |ratio − (12/9)²| ≤ 3 SE and 3 SE ≤ 0.1778.

**C. 4.11 simulator check.** Field ∥ ⟨111⟩ (paper p. 1045). Fields {1e2, 4e2, 1e3, 2e3, 5e3, 1e4, 2e4, 5e4} V/cm, N = 100 000, seeds stage_id 4, field 1–8. Targets computed from `data/canali_300K.csv`: μ0 and v_sat = μE_c from a log-space least-squares fit of the paper's Eq. (1); Table I stated values (1450 cm²/Vs, 1.05e7 cm/s) reported alongside. Simulated μ0, v_sat from the same Eq. (1) fit to the simulated v_d(E) (weights ∝ (v/SE)²). Pass rule (Amendment 1 D.3): per in-range field |sim − exp| < max(10 % exp, 2 SE_sim) with exp = log-log interpolation of the digitised points; μ0 and v_sat: |sim − target| < max(10 %, 2·sqrt(SE_sim² + SE_target²)). Numbers recorded whatever they are.

**D. 4.8 cost.** Stage (iii), each of the three fields: measured wall-clock of the full 7-parameter gradient (no extrapolation), N = 20 000, 3 repeats, median; estimators score (rb = false), RB, flip, insertion, CRN-FD h = 0.05 (14 runs). Variance per electron from the main run (N·SE²). WNV = t_median × Var; ratio to score. Seeds: rep 1–3, stage_id 9, purpose 1–5. No pass rule (recorded).

**E. Replicate SE calibration.** Stage (iii), 1e4 V/cm, R = 20 replicates × N = 10 000 (seeds rep 1–20, stage 3, field 2, purposes 1/5/4/2), estimators score, RB, flip, insertion, FD 0.05 × 7 parameters = 35 cells. C_R = s_R / mean SE, 95 % CI [C_R·sqrt(19/32.852), C_R·sqrt(19/8.907)]. Pass iff the number of CIs excluding 1 is consistent with 5 % (two-sided binomial p ≥ 0.05) — replaces Amendment 1 C.3's all-cells rule, which ignores multiple comparisons (35 cells → ~1.75 expected exclusions). Wording: "conservative"/"anti-conservative" only when the bootstrap CI of the median C_R excludes 1.

**F. 4.14 calibration (calibrate_run.jl).** L = Σ(v_sim − v_meas)² (cm/s)²; split-batch gradient (3.10): v̂ from seeds (base, it, 7, field, 1), ĝ = RB score with leave-one-out baseline from (base, it, 7, field, 2); descent in log θ with step lr·θ_p·∂L/∂θ_p / Σv_meas², lr = 0.4, 25 iterations, Nv = Ng = 10 000 per field, box Ξ ∈ [5, 15], D_tK ∈ [0.5, 1.5]·θ0, fixed Γ*_cal = 1.05·max Γ_tot at the box corner; field ∥ ⟨111⟩.
- (A) synthetic: targets = simulator at θ0, E ∈ {1e3, 5e3, 1e4, 5e4}, N = 200 000 each (seeds stage 8, purpose 9); start Ξ_d = 12, all 7 parameters free; seed base 5001. Ξ̂ = mean of the last 10 iterates; SE² = (iterate SD/√K_eff)² + SE_target², K_eff = K(1−ρ)/(1+ρ). PASS iff |Ξ̂ − 9| ≤ 3 SE.
- (B) Canali: 8 points = every 5th digitised point by field (C01, C06, …, C36), start θ0, all free, seed base 5002; report the converged θ (last-10 mean ± SE), L at θ0 and θ̂ (N = 50 000 per field), whatever they are. No pass rule.

**G. Integrity.** finalize and audit re-hash every manifest file; any mismatch → FAIL (both hashes printed). All status outputs come from one rule table built in `code/finalize.jl`.

---

## 12. Amendment 2C (2026-10-08): guard audit — fixes independent-audit discrepancy D2 (`outputs/logs/independent_audit_1.md`)

Gap: the 4.7 guard/cap counts were not recorded for the cost, replicate, calibration-target, SE-check and final-fit runs, and
candidates on alternative (replay) trajectories were never counted. Code change (no change to any random draw or arithmetic of
a result; regression hash identical before/after on flip, insertion and FD output): `replay`/`continue_flights!` count
Γ_tot > Γ* and cap events; `electron` adds them to `viol`/`cap` (`rviol` separately); the alternative stores its mechanism
(chosen ∝ Γ'_j with the electron's first B′ draw, identical to the previous replay-time choice); `TripleAcc` stores the value.
Run: `code/guard_audit.jl` (pipeline step `guard`) re-executes, with the original seeds and N, every stage-check run
(score/RB, flip, insertion; FD primal counts already recorded), all 45 cost runs, all 80 replicate runs, the 4 synthetic
targets, the 4 SE-check runs and the 16 final-fit runs → `outputs/guard_audit.csv`. Pass rule (4.7, unchanged): 0 guard
violations and 0 cap counts in every run. Reproduction check (informational): re-executed estimates equal the stored CSV values
to the CSVs' 6 significant figures (relative difference ≤ 1e-5) where the inputs are exact (stage runs, synthetic targets,
final fit at θ0); runs whose θ comes from a 6-s.f. CSV value report counts only. No other result is re-run or changed.
