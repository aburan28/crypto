#!/usr/bin/env bash
# Exercise memory-guard control flow with mocked commands; no real scope starts.
set -euo pipefail
task_script_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
task_test=$(mktemp -d)
mkdir -p "$task_test/bin"
cat > "$task_test/bin/rustc" <<'SH'
#!/usr/bin/env bash
while [ "$#" -gt 0 ]; do
  if [ "$1" = -o ]; then shift; printf '#!/bin/sh\nexit 0\n' > "$1"; chmod +x "$1"; exit 0; fi
  shift
done
exit 1
SH
cat > "$task_test/bin/awk" <<'SH'
#!/usr/bin/env bash
case "$TASK_TEST_MODE" in
  low) echo 4194304 ;;
  unreadable) exit 1 ;;
  live-unreadable)
    if [ -e "$TASK_TEST_DIR/preflight" ]; then exit 1; fi
    touch "$TASK_TEST_DIR/preflight"
    echo 8388608 ;;
  correctness) echo 8388608 ;;
  *) exit 1 ;;
esac
SH
cat > "$task_test/bin/systemd-run" <<'SH'
#!/usr/bin/env bash
printf '%s\n' "$@" > "$TASK_TEST_DIR/scope-args"
if [ "$TASK_TEST_MODE" = correctness ]; then exit 0; fi
echo $$ > "$TASK_TEST_DIR/runner-pid"
trap 'exit 143' TERM
while :; do /bin/sleep 0.05; done
SH
cat > "$task_test/bin/systemctl" <<'SH'
#!/usr/bin/env bash
printf '%s\n' "$*" > "$TASK_TEST_DIR/stopped-unit"
for i in {1..100}; do [ -s "$TASK_TEST_DIR/runner-pid" ] && break; /bin/sleep 0.01; done
kill -TERM "$(cat "$TASK_TEST_DIR/runner-pid")"
SH
chmod +x "$task_test/bin"/*
for task_mode in low unreadable live-unreadable; do
  task_case="$task_test/$task_mode"
  mkdir -p "$task_case/root/source" "$task_case/root/target"
  : > "$task_case/root/source/Cargo.toml"
  set +e
  TASK_TEST_MODE="$task_mode" TASK_TEST_DIR="$task_case" PATH="$task_test/bin:$PATH" \
    "$task_script_dir/build-cgroup.sh" "$task_case/root" "$task_mode"
  task_status=$?
  set -e
  [ "$task_status" -eq 125 ]
  [ "$(cat "$task_case/root/exit-status-cgroup-$task_mode.txt")" = 125 ]
  [ -s "$task_case/root/memory-guard-$task_mode.txt" ]
  if [ "$task_mode" = live-unreadable ]; then
    rg -q '^--user stop summation-source-live-unreadable-[0-9]+\.scope$' "$task_case/stopped-unit"
  else
    [ ! -e "$task_case/runner-pid" ]
  fi
done
task_case="$task_test/correctness"
mkdir -p "$task_case/root/source" "$task_case/root/target"
: > "$task_case/root/source/Cargo.toml"
TASK_TEST_MODE=correctness TASK_TEST_DIR="$task_case" PATH="$task_test/bin:$PATH" \
  "$task_script_dir/build-cgroup.sh" "$task_case/root" correctness correctness
[ "$(cat "$task_case/root/exit-status-cgroup-correctness.txt")" = 0 ]
rg -qx 'MemoryMax=9G' "$task_case/scope-args"
rg -qx 'MemoryHigh=8704M' "$task_case/scope-args"
rg -qx -- 'opt-level=0' "$task_case/scope-args"
printf 'memory guard and correctness-mode tests: 4 passed (temporary files: %s)\n' "$task_test"
