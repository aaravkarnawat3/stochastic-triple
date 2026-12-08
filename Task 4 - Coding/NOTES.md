# Notes on design choices and deviations

These notes explain choices the paper does not spell out, and the places where the code or the
runs differ from the pre-registered rules in `outputs/PREREGISTERED_RULES.md`. The short version
is in Table B1 of the paper; this file has more detail. Paths are relative to the project root.

## Environment

The results were produced with Julia 1.13.0, installed from conda-forge because the usual Julia
download servers could not be reached from the machine. `Manifest.toml` was originally resolved
with 1.13.1. Section 2 of the pre-registration still names Julia 1.13.1 and 10 threads. The result
runs used 4 threads, which Amendment 2B fixed before the run. Outputs do not depend on the thread
count (T15). Section 2 is left as written, because the file is hashed in every run manifest.

## Model

- **Constants.** All material constants come from Jacoboni & Reggiani (1983), Tables IV and VI:
  m_l = 0.98 m0, m_t = 0.19 m0, α = 0.5 eV⁻¹, Ξ_d = 9.0 eV, ρ = 2.33 g/cm³, u_l = 9.0e5 cm/s,
  phonon temperatures 140, 215, 720 K (g1–g3) and 220, 550, 685 K (f1–f3), and
  DtK = 0.5, 0.8, 11.0, 0.3, 2.0, 2.0 (1e8 eV/cm). Phonon energies are ħω = k_B θ.
  An earlier one-parameter version used m_l = 0.916 m0, ρ = 2329 kg/m³ and rounded phonon
  energies. The rate prefactors are unchanged.
- **Acceptance draw.** `step_u!` makes one uniform draw (stream A) against the cumulative
  thresholds, which decides both whether a candidate is accepted and which mechanism fires. The
  mechanism for a flipped or inserted event is chosen in proportion to Γ'_j (`mechanism`). Drawing
  with fixed per-mechanism slots of Γ* would make the flip triple literally Arya et al.'s
  conditional derivative. It would also lower the CRN-FD variance by about 7 % on the toy model.
  Unbiasedness does not depend on this choice (Theorem 1), so I kept the single draw.
- **Insertion triple.** Proposals come at rate Λ0 = Γ*/2 from a separate stream D that all seven
  parameters share. Each proposal has weight Γ'_p(ε)/Λ0, and each parameter keeps its own
  reservoir. The alternative path keeps the primal candidate clock. T28–T30 check that it is
  unbiased and that it agrees with the flip triple.
- **RB compensator.** ∫Γ'_p dt over each flight is done with Simpson's rule, split exactly where
  the energy crosses an emission threshold, so no kink falls inside a panel. Simpson is not exact.
  I estimated the bias in a quick Python port of the same rule (stage iii, 1e4 V/cm): the summed
  integral is off by at most 2e-6 relative per parameter, and a single flight right next to a
  threshold can be off by up to about 1 %. This is far below what the Rung-3 checks can detect.
  Note that this number came from the Python port, not from the Julia code.

## Canali data

None of the online sources for the Canali et al. (1975) data could be reached, so the points
were digitised from Fig. 1(a) of the paper itself (see `data/canali_sources.md`). The image
processing is done in Python (`code/digitise_canali.py`), because no Julia imaging packages could
be installed. All simulation code is Julia.

The digitiser went through five development runs before the final version. The first run tied
the E ticks by their spacing and picked up the 5×10ⁿ ticks by mistake; the check on the 10² corner
caught this (+102 %). The next runs fixed the tick-to-label matching and dealt with one dot that
has a pinhole in the scan. A closing step and a plain hole fill were both tried and rejected,
because they merged touching dots. All seven logs are in `outputs/logs/digitise_canali_*.log`.
The last two are runs of the final code and are byte-identical to `digitise_canali_final.log`.

The paper says the field was applied along ⟨111⟩, so the Canali comparison and the Canali fit are
simulated with E ∥ [111]. The gradient checks and the T0 study use E ∥ [001]. The T0 study was
also run at [111] fields, so that the T0 used for the Canali comparison is covered.

The μ0 and v_sat targets come from a least-squares fit of Eq. (1) to the digitised points, in
log v. The values stated in Table I (μ = 1450, v_s = 1.05e7) are reported next to them. The
per-field rule is |sim − exp| < max(10 % exp, 2 SE). For μ0 and v_sat, the tolerance uses the
combined SE, max(10 %, 2·sqrt(SE_sim² + SE_target²)), as Amendment 2B specifies.

## Checks and rules

- **Stage (i) fields.** With acoustic scattering only, there is no energy loss and so no
  saturation. A trial run at 5e4 V/cm gave thousands of guard violations. Stage (i) therefore
  uses 1e3, 3e3 and 1e4 V/cm, with Γ* and the energy cap built to 4 eV. Stages (ii) and (iii) use
  1e3, 1e4 and 5e4 V/cm.
- **Stage (ii) valleys.** Stage (ii) uses all six valleys plus the g3 process, with a thermal
  start valley. A g-type process moves the electron to the opposite valley, so it cannot run in a
  single valley (two would be the minimum). The original specification asked for one valley.
- **Resolution.** A row counts as resolved when SNR_FD ≥ 3 in the main run. Rows below that are
  reported as UNRESOLVED and are never counted as passes.
- **SE calibration.** Amendment 1 required every replicate CI to cover 1. Amendment 2B replaced
  this with the binomial rule used elsewhere (misses consistent with 5 %), because with 35 cells
  you expect about 1.75 misses by chance. The strict count is still reported (3/35).
- **Other rule changes in Amendment 2B.** These were all committed before the result run.
  Stage agreement is pooled per stage over the resolved rows, including RB. The T0 rule was
  extended to the four ⟨111⟩ runs. The cost protocol now times the full 7-parameter gradient at
  the three stage-(iii) fields, instead of extrapolating from one parameter. The break-even
  parameter count from Amendment 1 was dropped and not computed.
- **"Agree within SE"** for the FD step check and T33 is read as the usual comparison rule 5.1:
  no |z| > 3, and the number of |z| ≥ 1.96 consistent with 5 %.
- **Final test gate.** "Passes three consecutive times, with 1, 4 and 10 threads" is read as
  three full runs in a row, one per thread count, with no code change in between.
- **Rung 2 flip column.** The Appendix values 25.8 / 3.7 / 2.9 match the flip triple *summed over
  all flips* (exact 45/16 + 2.25/(Γ*−θ): 25.3, 3.56, 2.94), not the pruned one. T26 compares
  the table with the summed flip. The pruned flip is checked against its own exact law.

## Things that went wrong or were done late

- **T0 window rule failed** at one of eight runs (⟨111⟩, 5000 V/cm, worst window 18–19 ps,
  z = 2.50). As the rules say, the fallback T0 = 16 ps, T = 24 ps was used for every downstream
  run. It was not re-run.
- **First launch aborted.** `transient_vt.jl` read non-const globals in the hot loop, which made
  it about 5× slower. I stopped it after 14 minutes, before it wrote any output, declared the
  globals const, re-ran the tests and relaunched. See `outputs/logs/aborted/`.
- **Development order.** A quick silicon smoke check ran two minutes before the toy reproduction,
  and these development runs also came before the test rules (Amendment 2A) were committed. So
  some outputs were seen before the test rules were fixed. Every result run came after the full
  suite passed. The result run does stages (i)–(iii) in one go and grades them at the end, with
  no stop between stages. Stages (i) and (ii) both passed, so a stop would not have triggered.
- **Test suite vs. the Amendment 2A text.** `runtests.jl` was finished before its first run and
  has not changed since, but in a few places it differs from the wording of 2A:
  - T19–T22 use the Rung-1 runs with seeds 101/103/105, shared with T23;
  - T24 checks 5·10⁶ trajectories, where 2A says 3·10⁶;
  - T27 allows 3 SE + 0.005 for rounding of 3.56, where 2A says 3 SE;
  - T31 runs on all five Rung-1 runs;
  - T08 measures the error relative to max(ε', 1 meV);
  - some tests have extra fixed seeds (T29 29011, T32 3202, T40 4003).

  The suite was not edited after the results. Instead, `outputs/logs/dev/check_2A_literal.jl`
  runs those tests exactly as 2A words them, and all 7 pass.
  `outputs/logs/dev/check_T08_unfloored.jl` runs T08 with the plain relative error, and it also
  passes (max 3.7e-13).
- **ρ clamp.** `calibrate.jl` clamps the lag-1 autocorrelation to [0, 0.95] when it computes the
  effective sample size. The clamp was not in Amendment 2B. With ρ = 0.9685 the clamp makes the SE
  smaller, so the test is stricter. Without the clamp, |z| = 1.29, which still passes
  (`outputs/logs/dev/check_rho_clamp.py`).
- **Seed collision.** `stage_seed` XORs the base and the purpose, so base 5001 with purpose 2
  gives the same seed as base 5002 with purpose 1. As a result, the gradient streams of the
  synthetic calibration are the velocity streams of the Canali calibration. Within each run the
  two seeds still differ, so the split-batch gradient is valid in each run. The two experiments
  are never combined. Future seed bases should differ in more than the low bits.
- **Guard counting and the guard audit.** The first version did not count replay candidates
  against the Γ* guard and the energy cap. After that was fixed, `guard_audit.jl`
  (Amendment 2C) re-ran every run whose counts were missing, with the original seeds and N. Of the
  176 runs, 164 are exact re-executions. The other 12 calibration runs used θ read back at six
  significant figures, because the full-precision θ was not stored, so they are near-replicas.
  Every count was zero.

  This change also touched `section4.jl` (the accumulator now stores its value, and `Alt` stores
  the mechanism). `outputs/logs/dev/regress_section4_D22.jl` shows that the flip, insertion and
  CRN-FD per-electron outputs hash identically before and after the change. The 39 re-executed
  result runs reproduce the stored CSV values to within 3.9e-6. The final test gate was re-run on
  the new code. Its first attempt failed to start, because the Julia depot path was not set.
- **Output hashes.** Amendment 1 asked for the SHA-256 of every output CSV to be appended to the
  run log at the end. The pipeline did not do this. `outputs/logs/dev/output_csv_hashes_*.txt`
  lists them afterwards. The 17 result CSVs of run 20261008_075700 are unchanged since they were
  committed.
- **Running-average figure.** The specification asked for a plot of the running average of v.
  `figures/fig_window.pdf` shows 1-ps window means instead, so `fig_running_average.pdf` was added
  after the result runs. It only reads the stored CSVs.
- **Triple variance.** In silicon the triples have much higher variance than the score with a
  baseline. `code/diag_triple_variance.jl` looks into why; it is a diagnostic, not a
  pre-registered result. The coupling is exact: replaying without the event reproduces V for
  20 000 of 20 000 electrons. corr(Y, V) is about 0.74. About 66 % of the alternatives fall in the
  warm-up before T0. They carry 72–76 % of E[g²], but their mean is consistent with zero. The
  variance ratio of triple to score grows with the window, from 1.06 at [0, 1] ps to 33 at
  [16, 24] ps for Ξ_d. I found no bug. Reducing this variance would need a different estimator.

## Earlier run kept for reference

`outputs/run1_prefix_bug/` is an early run made with a bug that has since been fixed. It is kept
only for reference; none of its numbers are used.
