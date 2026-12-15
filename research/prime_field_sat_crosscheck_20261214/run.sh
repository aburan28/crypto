#!/usr/bin/env bash
# Runs one SAT solver on every CNF of the study. Thin orchestration only.
#   run.sh <prime_field_sat_cnf binary> <study-dir> <jobs>
# The CNFs are written to <study-dir>/cnf (not committed; the manifest holds
# their SHA-256), the logs to <study-dir>/runs.
set -euo pipefail
bin=$1; dir=$2; jobs=${3:-40}
cnf=$dir/cnf; runs=$dir/runs
mkdir -p "$cnf" "$runs"
if [ ! -s "$dir/manifest.jsonl" ]; then "$bin" manifest "$dir/manifest.jsonl"; fi
# Reverse manifest order (T, A, B): the interval cells run first.
names=($(grep -o '"name":"[^"]*"' "$dir/manifest.jsonl" | cut -d'"' -f4 | tac))
for n in "${names[@]}"; do
  [ -s "$cnf/$n.cnf" ] || "$bin" cnf "$n" "$cnf/$n.cnf"
done
run_one() {
  n=$1; s=$2; log="$runs/$n.$s.log"
  t0=$(date +%s.%N)
  case $s in
    cadical)        timeout -k 10 1800 cadical "$cnf/$n.cnf" >"$log" 2>&1 ;;
    kissat)         timeout -k 10 1800 kissat "$cnf/$n.cnf" >"$log" 2>&1 ;;
    cryptominisat5) timeout -k 10 1800 cryptominisat5 --threads 1 "$cnf/$n.cnf" >"$log" 2>&1 ;;
    minisat)        timeout -k 10 1800 minisat "$cnf/$n.cnf" "$runs/$n.$s.model" >"$log" 2>&1 ;;
    picosat)        timeout -k 10 1800 picosat -v "$cnf/$n.cnf" >"$log" 2>&1 ;;
  esac
  rc=$?
  t1=$(date +%s.%N)
  awk -v a="$t0" -v b="$t1" 'BEGIN{printf "%.3f\n", b-a}' >"$runs/$n.$s.time"
  echo "$rc" >"$runs/$n.$s.rc"
  if grep -q '^s SATISFIABLE' "$log" || grep -q '^SATISFIABLE' "$log"; then
    if [ "$s" = minisat ]; then "$bin" verify "$n" "$runs/$n.$s.model" >"$runs/$n.$s.verified" 2>&1 || true
    else "$bin" verify "$n" "$log" >"$runs/$n.$s.verified" 2>&1 || true; fi
  fi
}
export -f run_one
export bin runs cnf
for n in "${names[@]}"; do for s in cadical kissat cryptominisat5 minisat picosat; do echo "$n $s"; done; done \
  | xargs -P "$jobs" -n 2 bash -c 'run_one "$0" "$1"'
echo done
