#!/usr/bin/env bash
set -euo pipefail
if [ "$#" -lt 2 ] || [ "$#" -gt 3 ]; then echo "usage: $0 EXISTING_ABSOLUTE_BUILD_DIRECTORY RUN_LABEL [release|correctness]" >&2; exit 2; fi
task_root=$1
task_label=$2
task_mode=${3:-release}
case "$task_root" in /*) ;; *) echo 'build directory must be absolute' >&2; exit 2;; esac
case "$task_label" in *[!a-zA-Z0-9_-]*|'') echo 'invalid run label' >&2; exit 2;; esac
[ -f "$task_root/source/Cargo.toml" ] && [ -d "$task_root/target" ]
[ "$(ulimit -v)" = unlimited ] || { echo 'inherited virtual-memory limit must be unlimited' >&2; exit 2; }
task_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
task_verify="$task_root/snapshot-verification-$task_label"
task_unit="summation-source-$task_label-$$.scope"
case "$task_mode" in
  release)
    task_memory=10G; task_high=9728M
    task_cargo=(cargo build --manifest-path "$task_root/source/Cargo.toml" --offline --locked --lib --release --no-default-features) ;;
  correctness)
    task_memory=9G; task_high=8704M
    task_cargo=(cargo rustc --manifest-path "$task_root/source/Cargo.toml" --offline --locked --lib --release --no-default-features -- -C opt-level=0) ;;
  *) echo 'invalid build mode' >&2; exit 2 ;;
esac
test ! -e "$task_verify"
test ! -e "$task_root/build-cgroup-$task_label.log"
rustc --edition=2021 -C opt-level=2 "$task_dir/verify_snapshot.rs" -o "$task_root/verify-snapshot-$task_label"
"$task_root/verify-snapshot-$task_label" "$task_root/source" 788cf523066f6d2f53445d438d8d4f684cd82fe1 "$task_verify" > "$task_root/snapshot-verification-$task_label.txt"
task_available=$(awk '/^MemAvailable:/ {print $2}' /proc/meminfo 2>/dev/null) || task_available=
case "$task_available" in ''|*[!0-9]*) task_available=0;; esac
if [ "$task_available" -lt 5242880 ]; then
  printf 'host memory guard: MemAvailable=%s KiB; build not started\n' "$task_available" > "$task_root/memory-guard-$task_label.txt"
  printf '125\n' > "$task_root/exit-status-cgroup-$task_label.txt"
  exit 125
fi
CARGO_TARGET_DIR="$task_root/target" CARGO_BUILD_JOBS=1 systemd-run --user --scope --quiet --unit="$task_unit" -p "MemoryMax=$task_memory" -p "MemoryHigh=$task_high" -p MemorySwapMax=0 -p CPUQuota=100% timeout 900s /usr/bin/time -v -o "$task_root/resources-cgroup-$task_label.txt" nice -n 19 ionice -c 3 "${task_cargo[@]}" > "$task_root/build-cgroup-$task_label.log" 2>&1 &
task_runner=$!
task_stopped=0
trap 'systemctl --user stop "$task_unit" 2>/dev/null || kill -TERM "$task_runner" 2>/dev/null || true' INT TERM
while kill -0 "$task_runner" 2>/dev/null; do
  task_available=$(awk '/^MemAvailable:/ {print $2}' /proc/meminfo 2>/dev/null) || task_available=
  case "$task_available" in ''|*[!0-9]*) task_available=0;; esac
  if [ "$task_available" -lt 5242880 ]; then
    printf 'host memory guard: MemAvailable=%s KiB; stopping %s\n' "${task_available:-unknown}" "$task_unit" > "$task_root/memory-guard-$task_label.txt"
    systemctl --user stop "$task_unit" 2>/dev/null || kill -TERM "$task_runner" 2>/dev/null || true
    task_stopped=1
    break
  fi
  sleep 5
done
set +e
wait "$task_runner"
task_status=$?
set -e
trap - INT TERM
if [ "$task_stopped" -eq 1 ]; then task_status=125; fi
printf '%s\n' "$task_status" > "$task_root/exit-status-cgroup-$task_label.txt"
exit "$task_status"
