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
  # Every output file is named <system>.<encoding>.<solver>.*
  # Signal/shutdown safety:
  # 1. Write to .tmp files while in flight so interrupted cells leave no partial artifacts.
  # 2. Only commit .rc atomically when the run genuinely completed (SAT=10 with verdict,
  #    UNSAT=20 with verdict, or 30m timeout=124). Killed/interrupted runs (SIGTERM/SIGINT/OOM)
  #    exit without writing .rc so the cell cleanly resumes on reboot/restart.
  s=$1; v=$2
  [ -s "$runs/$s.$v.rc" ] && return 0
  log_tmp="$runs/$s.$v.log.tmp.$$"
  mod_tmp="$runs/$s.$v.model.tmp.$$"
  trap 'rm -f "$log_tmp" "$mod_tmp"; exit 143' INT TERM HUP
  t0=$(date +%s.%N)
  set +e
  case $v in
    kissat)  timeout -k 10 1800 kissat "$cnf/$s.cnf" >"$log_tmp" 2>&1 ;;
    minisat) timeout -k 10 1800 minisat "$cnf/$s.cnf" "$mod_tmp" >"$log_tmp" 2>&1 ;;
  esac
  rc=$?
  set -e
  t1=$(date +%s.%N)
  valid=0
  case $rc in
    124) valid=1 ;;
    10)
      if grep -q '^s SATISFIABLE' "$log_tmp" || grep -q '^SATISFIABLE' "$log_tmp"; then
        valid=1
      fi
      ;;
    20)
      if grep -q '^s UNSATISFIABLE' "$log_tmp" || grep -q '^UNSATISFIABLE' "$log_tmp"; then
        valid=1
      fi
      ;;
  esac
  if [ "$valid" -ne 1 ]; then
    rm -f "$log_tmp" "$mod_tmp"
    return 1
  fi
  mv -f "$log_tmp" "$runs/$s.$v.log"
  if [ "$v" = minisat ] && [ -e "$mod_tmp" ]; then
    mv -f "$mod_tmp" "$runs/$s.$v.model"
  else
    rm -f "$mod_tmp"
  fi
  awk -v a="$t0" -v b="$t1" 'BEGIN{printf "%.3f\n", b-a}' >"$runs/$s.$v.time.tmp.$$"
  mv -f "$runs/$s.$v.time.tmp.$$" "$runs/$s.$v.time"
  if [ "$rc" -eq 10 ]; then
    if [ "$v" = minisat ]; then "$bin" verify "$s" "$runs/$s.$v.model" >"$runs/$s.$v.verified.tmp.$$" 2>&1 || true
    else "$bin" verify "$s" "$runs/$s.$v.log" >"$runs/$s.$v.verified.tmp.$$" 2>&1 || true; fi
    mv -f "$runs/$s.$v.verified.tmp.$$" "$runs/$s.$v.verified"
  fi
  echo "$rc" >"$runs/$s.$v.rc.tmp.$$"
  sync "$runs/$s.$v.rc.tmp.$$" 2>/dev/null || true
  mv -f "$runs/$s.$v.rc.tmp.$$" "$runs/$s.$v.rc"
}
export -f run_one
export bin runs cnf
# Clean any leftover partial .tmp files or uncheckpointed .log/.model files from prior crashes.
rm -f "$runs"/*.tmp.*
for f in "$runs"/*.log "$runs"/*.model; do
  [ -e "$f" ] || continue
  stem="${f%.*}"
  if [ ! -s "$stem.rc" ]; then
    rm -f "$stem.log" "$stem.model" "$stem.time" "$stem.verified"
  fi
done
# A run whose .rc file exists is complete and is not repeated (resume after an interruption).
# Pre-Acquire exclusive flock so two runners never duplicate work on the same directory.
exec 9>"$runs/.runner.lock"
flock -n 9 || { echo "run.sh: another runner already holds $runs/.runner.lock" >&2; exit 0; }
for s in "${stems[@]}"; do for v in kissat minisat; do [ -s "$runs/$s.$v.rc" ] || echo "$s $v"; done; done \
  | xargs -r -P "$jobs" -n 2 bash -c 'run_one "$0" "$1"'
echo done
