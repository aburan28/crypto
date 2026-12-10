#!/usr/bin/env bash
set -u

if [[ $# -ne 1 || ( "$1" != "a" && "$1" != "b" ) ]]; then
  echo "usage: $0 a|b" >&2
  exit 64
fi

replicate="$1"
script_dir="$(cd "$(dirname "$0")" && pwd)"
study_dir="$(cd "$script_dir/.." && pwd)"
repo_root="$(cd "$study_dir/../.." && pwd)"
run_dir="$script_dir/random-$replicate"
mkdir -p "$run_dir"

producer="$study_dir/schur_candidate.py"
expected_producer="c15c75ae58db7a580d3ababdb4699ed1c1876e1d2c84b174035bcbbfdffb573a"
actual_producer="$(sha256sum "$producer" | awk '{print $1}')"
if [[ "$actual_producer" != "$expected_producer" ]]; then
  echo "producer hash mismatch" >&2
  exit 65
fi

command_text="ulimit -v 4194304; timeout --signal=TERM --kill-after=30s 900s python3 -B schur_candidate.py --solve-chart --p 31 --n 5 --arm fresh --chart 0 --random-control"
printf '%s\n' "$command_text" > "$run_dir/command"
printf '%s\n' "986935b92d8ac310806b1a2ab10214da41163050" > "$run_dir/execution-commit"

started_ns="$(date +%s%N)"
(
  ulimit -v 4194304
  cd "$study_dir"
  timeout --signal=TERM --kill-after=30s 900s \
    python3 -B schur_candidate.py --solve-chart --p 31 --n 5 --arm fresh \
      --chart 0 --random-control \
      > "$run_dir/stdout.json" 2> "$run_dir/stderr"
) &
run_pid=$!
peak_tree_kib=0
samples=0

while kill -0 "$run_pid" 2>/dev/null; do
  all_pids="$run_pid"
  frontier="$run_pid"
  for _depth in 1 2 3 4; do
    next_frontier=""
    for parent_pid in $frontier; do
      child_pids="$(pgrep -P "$parent_pid" 2>/dev/null || true)"
      next_frontier="$next_frontier $child_pids"
    done
    all_pids="$all_pids $next_frontier"
    frontier="$next_frontier"
  done
  tree_kib=0
  for sample_pid in $all_pids; do
    rss_kib="$(awk '/^VmRSS:/ {print $2}' "/proc/$sample_pid/status" 2>/dev/null || true)"
    if [[ -n "$rss_kib" ]]; then
      tree_kib=$((tree_kib + rss_kib))
    fi
  done
  if (( tree_kib > peak_tree_kib )); then
    peak_tree_kib=$tree_kib
  fi
  samples=$((samples + 1))
  sleep 0.1
done

wait "$run_pid"
exit_status=$?
finished_ns="$(date +%s%N)"
wall_seconds="$(awk -v start="$started_ns" -v finish="$finished_ns" \
  'BEGIN { printf "%.3f", (finish-start)/1000000000 }')"
stdout_bytes="$(wc -c < "$run_dir/stdout.json")"
stderr_bytes="$(wc -c < "$run_dir/stderr")"

printf '%s\n' "$exit_status" > "$run_dir/exit-status"
printf '{"schema":"primefield-ic-fraction-free-schur-runtime/v2","replicate":"%s","wall_seconds":%s,"peak_sampled_process_tree_rss_kib":%s,"rss_samples":%s,"stdout_bytes":%s,"stderr_bytes":%s,"exit_status":%s,"rss_sampling_interval_ms":100}\n' \
  "$replicate" "$wall_seconds" "$peak_tree_kib" "$samples" \
  "$stdout_bytes" "$stderr_bytes" "$exit_status" > "$run_dir/resource.json"

exit "$exit_status"
