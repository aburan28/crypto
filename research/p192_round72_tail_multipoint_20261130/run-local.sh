#!/usr/bin/env bash
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
study=research/p192_round72_tail_multipoint_20261130
out=${1:-$study/runs/local-20261130-a}
test ! -e "$out"
sha256sum -c "$study/FROZEN_INPUTS.sha256"
mkdir -p "$out"
git rev-parse HEAD > "$out/source-commit.txt"
date -u --iso-8601=ns > "$out/start-utc.txt"
uname -a > "$out/host.txt"
lscpu > "$out/lscpu.txt"
cat /sys/fs/cgroup/cpu.max > "$out/cpu-max.txt"
ldd "$study/build/qualifier" > "$out/linked-libraries.txt"
while read -r expected path; do sha256sum "$path"; done < "$study/FROZEN_INPUTS.sha256" > "$out/pre-call.sha256"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
ulimit -v 2097152
run_one() {
  local label=$1
  shift
  set +e
  python3 tools/isolated_bench.py run --cpus 0 --settle 2 --max-other-cpu 0.10 --max-psi 5.0 --label "round72-$label" --out "$out/$label.isolation.jsonl" -- timeout --verbose --signal=TERM --kill-after=2s 120s "$study/build/qualifier" "$@" > "$out/$label.stdout" 2> "$out/$label.stderr"
  status=$?
  set -e
  printf '%s\n' "$status" > "$out/$label.exit-status.txt"
  return "$status"
}
status=0
for arm in 0 1 2 3; do
  for mode in small p192; do
    run_one "$mode-$arm" "--$mode" "$out/$mode-$arm.json" "$arm" || break 2
  done
done
if test "$status" = 0; then run_one audit --audit "$out" "$out/AUDIT.json" || true; fi
if test "$status" = 0; then run_one timing --timing "$out/timing.json" || true; fi
date -u --iso-8601=ns > "$out/end-utc.txt"
sha256sum -c "$study/FROZEN_INPUTS.sha256" > "$out/post-freeze-check.txt"
while read -r expected path; do sha256sum "$path"; done < "$study/FROZEN_INPUTS.sha256" > "$out/post-call.sha256"
cmp "$out/pre-call.sha256" "$out/post-call.sha256"
find "$out" -maxdepth 1 -type f ! -name output-sha256.txt -print0 | sort -z | xargs -0 sha256sum > "$out/output-sha256.txt"
exit "$status"
