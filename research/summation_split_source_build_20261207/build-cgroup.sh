#!/usr/bin/env bash
set -euo pipefail
if [ "$#" -ne 1 ]; then echo "usage: $0 EXISTING_ABSOLUTE_BUILD_DIRECTORY" >&2; exit 2; fi
task_root=$1
case "$task_root" in /*) ;; *) echo 'build directory must be absolute' >&2; exit 2;; esac
[ -f "$task_root/source/Cargo.toml" ] && [ -d "$task_root/target" ]
[ "$(ulimit -v)" = unlimited ] || { echo 'inherited virtual-memory limit must be unlimited' >&2; exit 2; }
task_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
rustc --edition=2021 -C opt-level=2 "$task_dir/verify_snapshot.rs" -o "$task_root/verify-snapshot"
"$task_root/verify-snapshot" "$task_root/source" 788cf523066f6d2f53445d438d8d4f684cd82fe1 "$task_root/snapshot-verification-cgroup" > "$task_root/snapshot-verification-cgroup.txt"
set +e
CARGO_TARGET_DIR="$task_root/target" CARGO_BUILD_JOBS=1 systemd-run --user --scope --quiet -p MemoryMax=9G -p MemoryHigh=8960M -p MemorySwapMax=0 -p CPUQuota=100% timeout 900s /usr/bin/time -v -o "$task_root/resources-cgroup.txt" nice -n 19 ionice -c 3 cargo build --manifest-path "$task_root/source/Cargo.toml" --offline --locked --lib --release --no-default-features > "$task_root/build-cgroup.log" 2>&1
task_status=$?
set -e
printf '%s\n' "$task_status" > "$task_root/exit-status-cgroup.txt"
exit "$task_status"
