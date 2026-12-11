# Stochastic-Triple Gradients of Bulk-Silicon Ensemble Monte Carlo

Research paper and code by Aarav Karnawat and Deeyan Bothra (November 2026).

Ensemble Monte Carlo (EMC) simulations of electron transport are calibrated by tuning phonon
scattering parameters until the simulated drift velocity matches measurements. That needs
gradients of a simulated average, but Rees' self-scattering uses a random acceptance step, so
automatic differentiation returns zero and finite differences are noisy. This project builds
stochastic-triple gradient estimators for a bulk-silicon EMC with seven parameters (the acoustic
deformation potential and six intervalley coupling constants), and compares them with a score
function estimator and finite differences.
 
## Contents

| Path | What it is |
|---|---|
| `paper/Stochastic_Triples_Research_Paper.pdf` | The full paper |
| `code/` | Julia simulator, gradient estimators, tests and analysis scripts |
| `data/` | Canali et al. drift-velocity data and how it was digitised |
| `outputs/` | Result CSVs, logs and the pre-registered rules |
| `figures/`, `latex/` | Generated figures and tables |
| `NOTES.md` | Design choices and deviations from the pre-registered rules |

The sections below describe the code.

---

# Silicon EMC with stochastic-triple gradients

This is the code for the coding stage of the paper *Stochastic-Triple Gradients of Bulk-Silicon
Ensemble Monte Carlo with Respect to Phonon Scattering Parameters* (October 2026). It contains
an ensemble Monte Carlo (EMC) simulator for electrons in bulk silicon at 300 K. The simulator
can compute gradients of the drift velocity with respect to the seven phonon parameters

    θ = (Ξ_d, DtK_g1, DtK_g2, DtK_g3, DtK_f1, DtK_f2, DtK_f3)

It also holds the checks, calibration runs and outputs that go with them.

The simulator uses Rees' self-scattering with a fixed Γ*, Kane non-parabolic ellipsoidal valleys
and 13 scattering processes (paper, Sec. 3.1). Five gradient estimators are implemented (Sec. 3.2):

| Estimator | Where |
|---|---|
| flip triple (Eq. 2) | `code/section4.jl`, `mode = :flip` |
| insertion triple (Eq. 3) | `code/section4.jl`, `mode = :insert` |
| score function with leave-one-out baseline | `run_ensemble`, output `GS` |
| Rao-Blackwellised score | `run_ensemble(...; rb = true)`, output `GR` |
| central finite differences with common random numbers | `run_fd` |

## Layout

```
code/
  section4.jl            simulator and all gradient estimators
  toys.jl                the toy models (Rungs 1 and 2) with known exact gradients
  targets.jl             loads the Canali data and fits Canali's Eq. (1)
  calibrate.jl           gradient-descent calibration
  infra.jl               CSV I/O, manifests and the rule-table writers
  transient_vt.jl        step 1: transient v(t) and choice of the averaging window [T0, T]
  run_stages.jl          step 2: staged gradient checks, Canali comparison, cost, SE replicates
  calibrate_run.jl       step 3: synthetic-recovery and Canali calibration runs
  guard_audit.jl         step 4: re-runs to count Γ* guard and energy-cap violations
  finalize.jl            step 5: applies the rules and writes the rule table
  audit_claims.jl        step 6: re-hashes inputs and recomputes numbers from the raw CSVs
  make_figures.py        window-mean figure (called by step 5)
  plot_running_average.py  running-average figure (run by hand)
  digitise_canali.py     digitises Canali et al. (1975), Fig. 1(a)
  diag_triple_variance.jl  diagnostic: why the triples have high variance in silicon
  test/runtests.jl       test suite, T01-T40
data/                    Canali data, digitisation log and source PDF (see data/canali_sources.md)
outputs/                 result CSVs, rule table, logs and the pre-registered rules
figures/                 generated figures
latex/                   generated LaTeX tables
run_section4.command     runs the whole pipeline
```

## Running

You need Julia 1.13 (the results were produced with 1.13.0). The package versions are pinned in
`code/Manifest.toml`, so install them first:

```bash
julia --project=code -e 'using Pkg; Pkg.instantiate()'
```

The figure scripts need Python 3 with matplotlib. The digitiser also needs numpy, scipy and
PyMuPDF.

Run the tests from the project root:

```bash
julia -t 4 --project=code code/test/runtests.jl
```

The last line should read `TEST SUITE SUMMARY: 40/40 PASS`. The suite takes a while to run,
because some tests simulate millions of toy trajectories.

Run the whole pipeline:

```bash
./run_section4.command
```

Each run writes `outputs/logs/run_<timestamp>.log` and a SHA-256 manifest of its inputs. The
last step checks the outputs against that manifest. To run only some steps, or to use smaller
ensembles for a quick check, set environment variables, for example:

```bash
S4_STEPS="transient stages" S4_N=20000 ./run_section4.command
```

The main settings, with their defaults:

| Variable | Default | Meaning |
|---|---|---|
| `S4_STEPS` | all six | `transient stages calibration guard finalize audit` |
| `S4_N` | 100000 | electrons per gradient-check run |
| `S4_N_TRANSIENT` | 100000 | electrons per transient run |
| `S4_N_CANALI` | 100000 | electrons per Canali-comparison field |
| `S4_N_BENCH` | 20000 | electrons per cost benchmark |
| `S4_N_REP`, `S4_R_REP` | 10000, 20 | replicate size and count for the SE check |
| `S4_N_RATIO` | 900000 | electrons for the stage (i) v(9)/v(12) ratio |
| `S4_CAL_ITERS`, `S4_CAL_LR` | 25, 0.4 | calibration iterations and step size |
| `S4_CAL_N`, `S4_CAL_NTARGET`, `S4_CAL_NFINAL` | 10000, 200000, 50000 | calibration ensemble sizes |
| `S4_OUT`, `S4_LATEX`, `S4_FIGDIR` | `outputs`, `latex`, `figures` | output folders |
| `S4_PYTHON` | `python3` | Python used for the figures |

All random streams come from `stage_seed(base, replicate, stage, field, purpose)` (a SplitMix64
hash), and every electron has its own streams. Results therefore do not depend on the number of
threads (test T15 checks this).

To redo the digitisation of the Canali figure:

```bash
python3 -I code/digitise_canali.py
```

## Results

The overall status of the result run is in `outputs/SUMMARY.md`. In short:

- The test suite passes 40/40 at 1, 4 and 10 threads.
- At all three build stages, the flip triple, insertion triple, score and RB estimators agree with
  CRN finite differences on every resolved row. The largest |z| values are 2.65, 1.45 and 2.28 for
  stages (i), (ii) and (iii).
- Eight stage-(iii) rows are **unresolved**: the finite-difference signal-to-noise is below 3, so
  they are not counted as passes.
- The window rule for T0 **failed** for one of the eight runs (⟨111⟩, 5000 V/cm, z = 2.50).
  The fallback window T0 = 16 ps, T = 24 ps was used for everything downstream.
- The Canali v_d(E) comparison **failed** at 1000 V/cm, where the simulation is 10.2 % low. The
  other six fields are within −7.5 % to +6.2 %. μ0 and v_sat pass.
- Cost: the score function with a baseline is the cheapest per unit variance at all three fields.
  The triples cost about 11–44 times more, and CRN-FD 9–37 times more (`outputs/cost.csv`).
- The synthetic calibration recovers Ξ_d = 9.083 ± 0.051 (true value 9). The seven-parameter
  Canali fit lowers the loss from 1.23e12 to 4.68e11 (cm/s)², but it had not converged after
  25 iterations.

The rules were written down before the runs, in `outputs/PREREGISTERED_RULES.md` (with
amendments). That file is hashed in every run manifest, so it is left exactly as it was. Where
the implementation or the runs differ from those rules, it is explained in `NOTES.md`.
