#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
test "$#" -eq 2
accepted=$(realpath "$1")
test -f "$accepted"
expected=2d774d5d1e6bfe68122e550daaf23f24d2630d007faaaf52cf520bbf46c74500
test "$(sha256sum "$accepted" | cut -d' ' -f1)" = "$expected"
test ! -e "$2"
mkdir -p "$(dirname "$2")"
mkdir "$2"
out=$(cd "$2" && pwd)
root=$(git rev-parse --show-toplevel)
parent="$root/research/nist_cover_three_tests_20261116"
archive="$parent/evidence/kernel3-resume-v1.tar.gz"
cpu=$(python3 -c 'import os; print(min(os.sched_getaffinity(0)))')
mkdir "$out/source" "$out/input" "$out/bin"
cp fixed_base_producer.cpp fixed_base_checker.cpp PROTOCOL.md run.sh "$out/source/"
cp "$parent/relation_openssl_check.cpp" "$out/source/"
cp "$parent/evidence/opaque-km-primary-v2/source/"*.hpp "$out/source/"
cp "$root/research/p192_quartic_transfer_scale_20261128/resource_time.py" "$out/source/"
cp "$accepted" "$out/input/accepted-result.json"
(cd "$parent/evidence" && sha256sum -c kernel3-resume-v1.archive.sha256) > "$out/archive-check.txt"
prefix=kernel3-resume-v1/replay/nist_cover_three_tests_20261116
tar -xzf "$archive" -C "$out/input" --strip-components=3 \
    "$prefix/evidence/p192-d7-kernel3-plane-quartic.json"
printf '%s\n' "$cpu" > "$out/selected-cpu.txt"
git rev-parse HEAD > "$out/source-commit.txt"
c++ --version > "$out/compiler-version.txt"
openssl version > "$out/openssl-version.txt"
sha256sum "$out/source/"* "$archive" "$out/input/"*.json "$out/input/evidence/"*.json > "$out/build-input-manifest.sha256"

run_timed() {
    local label=$1 limit=$2
    shift 2
    set +e
    (ulimit -v 1048576; python3 "$out/source/resource_time.py" "$out/$label-cost.json" timeout "$limit" taskset -c "$cpu" "$@" > "$out/$label.stdout" 2> "$out/$label.stderr")
    local code=$?
    set -e
    printf '%s\n' "$code" > "$out/$label-EXIT_CODE.txt"
    test "$code" -eq 0
}

run_timed producer-build 600 c++ -std=c++17 -O2 -Wall -Wextra -Werror -pedantic -I "$out/source" \
    "$out/source/fixed_base_producer.cpp" -lgmpxx -lgmp -lcrypto -o "$out/bin/producer"
run_timed checker-build 600 c++ -std=c++17 -O2 -Wall -Wextra -Werror -pedantic -I "$out/source" \
    "$out/source/fixed_base_checker.cpp" -lgmpxx -lgmp -lcrypto -o "$out/bin/checker"
chmod 0555 "$out/bin/producer" "$out/bin/checker"
sha256sum "$out/source/"* "$out/input/"*.json "$out/input/evidence/"*.json "$out/bin/"* > "$out/pre-call-manifest.sha256"
run_timed producer 7200 "$out/bin/producer" "$out/input/evidence/p192-d7-kernel3-plane-quartic.json" "$out/input/accepted-result.json" "$out/result.json"
sha256sum "$out/result.json" > "$out/checker-input-manifest.sha256"
run_timed checker 7200 "$out/bin/checker" "$out/input/evidence/p192-d7-kernel3-plane-quartic.json" "$out/input/accepted-result.json" "$out/result.json"
cp "$out/checker.stdout" "$out/checker-result.json"
jq -e '.combined_rank >= 428 and .actual_KM_checks == .new_closed_sections' "$out/result.json" >/dev/null
jq -e '.combined_rank >= 428 and .new_closed_sections >= 0' "$out/checker-result.json" >/dev/null
sha256sum fixed_base_producer.cpp fixed_base_checker.cpp PROTOCOL.md run.sh > "$out/post-call-source-manifest.sha256"
sha256sum -c "$out/pre-call-manifest.sha256" > "$out/unchanged-bytes.txt"
