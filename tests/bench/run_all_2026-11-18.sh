#!/bin/bash
# All paper timing batches of 2026-11-18, in order of importance:
#   integrals (table 1) -> whole SCF (tables 2, 4) -> Fock-build anatomy (table 3)
# Start when the machine is otherwise idle, on AC power (macOS: pmset is used
# to check the power state, see run_batch.sh):
#     cd tests/bench && caffeinate -i ./run_all_2026-11-18.sh
# Each batch is resumable (complete outputs are skipped); a power change stops it.
cd "$(dirname "$0")"
for d in results_integrals_2026-11-18 results_scf_2026-11-18 results_bench_2026-11-18; do
  (cd $d && ../run_batch.sh >> progress.txt 2>&1) || { echo "stopped in $d"; exit 3; }
done
echo "$(date +%T) all batches finished"
