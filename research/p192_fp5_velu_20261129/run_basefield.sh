#!/usr/bin/env bash
set -euo pipefail
task_root=$(git rev-parse --show-toplevel)
cd "$task_root/research/p192_fp5_velu_20261129"
sha256sum -c BASEFIELD_INPUTS.sha256
task_run=basefield/local-20261129-a
mkdir -p basefield
mkdir "$task_run"
git rev-parse HEAD > "$task_run/source-commit.txt"
date -u --iso-8601=ns > "$task_run/start-utc.txt"
uname -a > "$task_run/host.txt"
lscpu > "$task_run/lscpu.txt"
cat /sys/fs/cgroup/cpu.max > "$task_run/cpu-max.txt"
cat /proc/self/status > "$task_run/initial-process-status.txt"
ldd native/target/release/polynomial_timing > "$task_run/linked-libraries.txt"
ulimit -v 2097152
export RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1
set +e
python3 "$task_root/tools/isolated_bench.py" run --cpus 0 --settle 2 --max-other-cpu 0.10 --max-psi 5.0 --label p192-degree311-basefield --out "$task_run/isolation.jsonl" -- timeout --verbose --signal=TERM --kill-after=1s 119s native/target/release/polynomial_timing --out "$task_run/result.json" > "$task_run/stdout.txt" 2> "$task_run/stderr.txt"
task_status=$?
set -e
printf '%s\n' "$task_status" > "$task_run/exit-status.txt"
date -u --iso-8601=ns > "$task_run/end-utc.txt"
find "$task_run" -maxdepth 1 -type f ! -name output-sha256.txt -print0 | sort -z | xargs -0 sha256sum > "$task_run/output-sha256.txt"
printf 'Timing wrapper exit=%s; artifacts=%s\n' "$task_status" "$task_run"
exit "$task_status"
