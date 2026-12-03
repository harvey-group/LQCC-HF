#!/bin/bash
# Generic timing batch for the paper tables (agreed 2026-11-18): resumable and
# power-aware. Usage, from a results folder holding jobs.txt and the inputs:
#     caffeinate -i ../run_batch.sh [jobs file, default jobs.txt] >> progress.txt 2>&1
# jobs.txt lines:  <output stem> <input> <basis file> <threads> [aux basis file]
# - Paths of basis files are relative to the LQCC root (../../../).
# - A job whose output is complete ("Total wall time") is skipped.
# - If the first run of a job takes less than 60 s, it is repeated twice more
#   (<stem>_r2.out, <stem>_r3.out); summaries take the minimum time.
# - Before each run and every 5 s during it the power state is checked; on
#   battery or with Low Power Mode on, the run is killed, its output removed,
#   and the batch stops (restart later to continue).
export OMP_STACKSIZE=64M
EXE=../../../lqcc
on_ac() { pmset -g batt | head -1 | grep -q "AC Power" &&
          [ "$(pmset -g | awk '/lowpowermode/{print $2}')" = "0" ]; }
wall() { awk '/Total wall time/{print $4*60+$6}' "$1"; }
run_one() {   # out input basis threads aux
  local out=$1
  if [ -f "$out" ] && grep -q "Total wall time" "$out"; then echo "$(date +%T) skip  $out"; return 0; fi
  if ! on_ac; then echo "$(date +%T) STOP  before $out: not on AC power, or Low Power Mode on"; exit 3; fi
  echo "$(date +%T) start $out ($4 thr) | load $(uptime | sed 's/.*averages: //')"
  OMP_NUM_THREADS=$4 $EXE $2 ../../../$3 $out $5 < /dev/null > ${out%.out}.log 2>&1 &
  local pid=$!
  while kill -0 $pid 2>/dev/null; do
    sleep 5
    if ! on_ac; then kill $pid 2>/dev/null; wait $pid 2>/dev/null; rm -f "$out" "${out%.out}.log"
      echo "$(date +%T) KILLED $out: power state changed; restart later"; exit 3; fi
  done
  wait $pid; local rc=$?
  [ -s ${out%.out}.log ] || rm -f ${out%.out}.log
  echo "$(date +%T) done  $out rc=$rc wall $(wall $out) s"
}
while read -r stem inp basis thr aux; do
  [ -z "$stem" ] && continue
  case "$stem" in \#*) continue;; esac
  [ -n "$aux" ] && aux=../../../$aux
  run_one $stem.out $inp $basis $thr $aux
  t=$(wall $stem.out)
  if [ -n "$t" ] && awk -v t="$t" 'BEGIN{exit !(t<60)}'; then
    run_one ${stem}_r2.out $inp $basis $thr $aux
    run_one ${stem}_r3.out $inp $basis $thr $aux
  fi
done < "${1:-jobs.txt}"
echo "$(date +%T) batch finished"
