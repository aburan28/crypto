#!/usr/bin/env bash
set -euo pipefail
task_root=$(git rev-parse --show-toplevel)
cd "$task_root/research/p192_fp5_velu_20261129"
out=${1:-resultant/runs/local-20261130-a}
test ! -e "$out"
sha256sum -c resultant/FROZEN_INPUTS.sha256
mkdir -p "$out"
git rev-parse HEAD > "$out/source-commit.txt"
date -u --iso-8601=ns > "$out/start-utc.txt"
uname -a > "$out/host.txt"
lscpu > "$out/lscpu.txt"
cat /sys/fs/cgroup/cpu.max > "$out/cpu-max.txt"
cat /proc/self/status > "$out/initial-process-status.txt"
export LD_LIBRARY_PATH="$(pwd)/resultant/build/frozen"
ldd resultant/build/frozen/runner > "$out/linked-libraries.txt"
while read -r expected path; do sha256sum "$path"; done < resultant/FROZEN_INPUTS.sha256 > "$out/pre-call.sha256"
export RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
ulimit -v 2097152
set +e
python3 "$task_root/tools/isolated_bench.py" run --cpus 0 --settle 2 --max-other-cpu 0.10 --max-psi 5.0 --label p192-degree311-resultant --out "$out/isolation.jsonl" -- timeout --verbose --signal=TERM --kill-after=2s 240s resultant/build/frozen/runner --measure "$out/result.json" "$out/samples.jsonl" > "$out/stdout.txt" 2> "$out/stderr.txt"
status=$?
set -e
printf '%s\n' "$status" > "$out/exit-status.txt"
date -u --iso-8601=ns > "$out/end-utc.txt"
while read -r expected path; do sha256sum "$path"; done < resultant/FROZEN_INPUTS.sha256 > "$out/post-call.sha256"
cmp "$out/pre-call.sha256" "$out/post-call.sha256"
find "$out" -maxdepth 1 -type f ! -name output-sha256.txt -print0 | sort -z | xargs -0 sha256sum > "$out/output-sha256.txt"
exit "$status"
