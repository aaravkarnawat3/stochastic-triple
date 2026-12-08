Two runs that stopped early. Their logs are kept here for completeness.

2026-10-08 07:55 UTC, step "transient" (no outputs written).
    transient_vt.jl read the non-const globals Gs and M inside the hot loop, so every call was
    dynamically dispatched and the step ran about 5x slower than expected. Declaring them const
    fixed it (commit 3fa44f7). Nothing else changed: same computations, same seeds.
    Files: run_20261008_074056.log, manifest_20261008_074056.txt.

2026-10-08 14:51 UTC, first attempt at the final test-suite runs (1, 4 and 10 threads).
    Julia could not load ForwardDiff because JULIA_DEPOT_PATH=/opt/jdepot was not set in that
    shell, so no test ran. It was re-run with the depot set and unchanged code (see
    final_gate3_code_hashes_145103.txt).
    Files: final_gate3_tests_20261008_1451*_t{1,4,10}.log.
