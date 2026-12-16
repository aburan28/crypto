#!/usr/bin/env bash
# Runs minisat and kissat on every (system, encoding) CNF of the study.
# Thin orchestration only.   run.sh <binary> <study-dir> <jobs>
# CNFs go to <study-dir>/cnf (not committed; the manifest holds their
# SHA-256), the logs to <study-dir>/runs/<system>.<variant>.<solver>.*.
set -euo pipefail
bin=$1; dir=$2; jobs=${3:-24}
cnf=$dir/cnf; runs=$dir/runs
mkdir -p "$cnf" "$runs"
if [ ! -s "$dir/manifest.jsonl" ]; then "$bin" manifest "$dir/manifest.jsonl"; fi
# Reverse manifest order (T, A, B): the interval cells run first.
stems=($(grep -o '"name":"[^"]*","variant":"[^"]*"' "$dir/manifest.jsonl" | sed 's/"name":"//; s/","variant":"/./; s/"$//' | tac))
for s in "${stems[@]}"; do
  [ -s "$cnf/$s.cnf" ] || "$bin" cnf "$s" "$cnf/$s.cnf"
done
run_one() {
  s=$1; v=$2; log="$runs/$s.log"
  t0=$(date +%s.%N)
  case $v in
    kissat)  timeout -k 10 1800 kissat "$cnf/$s.cnf" >"$log" 2>&1 ;;
    minisat) timeout -k 10 1800 minisat "$cnf/$s.cnf" "$runs/$s.model" >"$log" 2>&1 ;;
  esac
  rc=$?
  t1=$(date +%s.%N)
  awk -v a="$t0" -v b="$t1" 'BEGIN{printf "%.3f\n", b-a}' >"$runs/$s.time"
  echo "$rc" >"$runs/$s.rc"
  if grep -q '^s SATISFIABLE' "$log" || grep -q '^SATISFIABLE' "$log"; then
    if [ "$v" = minisat ]; then "$bin" verify "$s" "$runs/$s.model" >"$runs/$s.verified" 2>&1 || true
    else "$bin" verify "$s" "$log" >"$runs/$s.verified" 2>&1 || true; fi
  fi
}
export -f run_one
export bin runs cnf
for s in "${stems[@]}"; do for v in kissat minisat; do echo "$s $v"; done; done \
  | xargs -P "$jobs" -n 2 bash -c 'run_one "$0" "$1"'
echo done
