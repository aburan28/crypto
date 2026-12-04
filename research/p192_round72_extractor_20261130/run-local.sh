#!/usr/bin/env bash
set -euo pipefail
task_root=$(git rev-parse --show-toplevel)
cd "$task_root"
study=research/p192_round72_extractor_20261130
out=${1:-$study/runs/local-20261130-a}
test ! -e "$out"
sha256sum -c "$study/FROZEN_INPUTS.sha256"
mkdir -p "$out"
git rev-parse HEAD > "$out/source-commit.txt"
date -u --iso-8601=ns > "$out/start-utc.txt"
uname -a > "$out/host.txt"
lscpu > "$out/lscpu.txt"
cat /sys/fs/cgroup/cpu.max > "$out/cpu-max.txt"
cat /proc/self/status > "$out/initial-process-status.txt"
ldd "$study/build/qualifier" > "$out/linked-libraries.txt"
while read -r expected path; do sha256sum "$path"; done < "$study/FROZEN_INPUTS.sha256" > "$out/pre-call.sha256"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
ulimit -v 2097152
for mode in small p192; do
  set +e
  python3 tools/isolated_bench.py run --cpus 0 --settle 2 --max-other-cpu 0.10 --max-psi 5.0 --label "p192-round72-$mode" --out "$out/$mode.isolation.jsonl" -- timeout --verbose --signal=TERM --kill-after=2s 120s "$study/build/qualifier" "--$mode" "$out/$mode.json" > "$out/$mode.stdout" 2> "$out/$mode.stderr"
  status=$?
  set -e
  printf '%s\n' "$status" > "$out/$mode.exit-status.txt"
  test "$status" = 0 || break
done
date -u --iso-8601=ns > "$out/end-utc.txt"
sha256sum -c "$study/FROZEN_INPUTS.sha256" > "$out/post-freeze-check.txt"
while read -r expected path; do sha256sum "$path"; done < "$study/FROZEN_INPUTS.sha256" > "$out/post-call.sha256"
cmp "$out/pre-call.sha256" "$out/post-call.sha256"
find "$out" -maxdepth 1 -type f ! -name output-sha256.txt -print0 | sort -z | xargs -0 sha256sum > "$out/output-sha256.txt"
exit "$status"
