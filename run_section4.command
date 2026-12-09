#!/bin/bash
# Runs the whole Section 4 pipeline:
#   transient     T0 study (code/transient_vt.jl)
#   stages        staged gradient checks, Canali comparison, cost, replicate SEs (code/run_stages.jl)
#   calibration   gradient-descent calibration (code/calibrate_run.jl)
#   guard         Γ* guard audit (code/guard_audit.jl)
#   finalize      figures and the rule table (code/make_figures.py, code/finalize.jl)
#   audit         consistency check of the outputs (code/audit_claims.jl)
#
# Each run writes a log and a SHA-256 manifest of the inputs to outputs/logs/.
#
# Environment variables:
#   S4_STEPS        which steps to run (default: all of the above, in order)
#   S4_N, S4_N_TRANSIENT, S4_N_CANALI, S4_N_BENCH, S4_N_REP, S4_R_REP, S4_N_RATIO
#                   ensemble sizes and replicate counts
#   S4_CAL_ITERS, S4_CAL_LR, S4_CAL_N, S4_CAL_NTARGET, S4_CAL_NFINAL
#                   calibration settings
#   S4_OUT, S4_LATEX, S4_FIGDIR, S4_PYTHON
#                   output folders and the Python used for the figures
cd "$(dirname "$0")" || exit 1
set -o pipefail
RUN=$(date +%Y%m%d_%H%M%S); OUTD="${S4_OUT:-outputs}"; mkdir -p "$OUTD/logs"
LOG="$OUTD/logs/run_$RUN.log"; export S4_MANIFEST="$(cd "$OUTD/logs" && pwd)/manifest_$RUN.txt"
STEPS="${S4_STEPS:-transient stages calibration guard finalize audit}"; PY="${S4_PYTHON:-python3}"
JL="julia --project=code -t ${JULIA_NUM_THREADS:-auto}"
{
  echo "== Section 4 run $RUN | steps: $STEPS =="
  $JL -e '
    include("code/infra.jl")
    println("Julia ", VERSION, " | threads ", Threads.nthreads(), " | ", Sys.KERNEL, " ", Sys.MACHINE, " | ", Dates.now())
    for k in ("S4_N","S4_N_TRANSIENT","S4_N_CANALI","S4_N_BENCH","S4_N_REP","S4_R_REP","S4_N_RATIO","S4_CAL_ITERS","S4_CAL_LR","S4_CAL_N","S4_CAL_NTARGET","S4_CAL_NFINAL")
        println("  ", k, " = ", get(ENV, k, "(default)"))
    end
    files = vcat(["outputs/PREREGISTERED_RULES.md", "code/Project.toml", "code/Manifest.toml", "data/canali_300K.csv",
                  "data/canali_digitisation_log.csv", "data/canali_source/Canali_1975.pdf"],
                 sort(["code/" * f for f in readdir("code") if endswith(f, ".jl") || endswith(f, ".py")]), ["code/test/runtests.jl"])
    d = write_manifest(ENV["S4_MANIFEST"], ".", files)
    println("Run-start SHA-256 manifest (", ENV["S4_MANIFEST"], "):")
    for f in files; println("  ", rpad(f, 40), d[f]); end'
  for s in $STEPS; do
    echo -e "\n== step: $s ($(date)) =="
    case $s in
      transient)   $JL code/transient_vt.jl || exit 1 ;;
      stages)      $JL code/run_stages.jl || exit 1 ;;
      calibration) $JL code/calibrate_run.jl || exit 1 ;;
      guard)       $JL code/guard_audit.jl || exit 1 ;;
      finalize)    $PY -I code/make_figures.py . "$OUTD" "${S4_FIGDIR:-figures}" && $JL code/finalize.jl || exit 1 ;;
      audit)       $JL code/audit_claims.jl || exit 1 ;;
    esac
  done
  echo -e "\n== end $(date) =="
} 2>&1 | tee "$LOG"
exit "${PIPESTATUS[0]}"
