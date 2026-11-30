#!/bin/bash
set -euo pipefail
test "$#" -eq 2
caller=$(pwd)
accepted=$(realpath "$1")
output=$2
if [[ "$output" != /* ]]; then output="$caller/$output"; fi
cd "$(dirname "$0")"
test -f "$accepted"
test "$(sha256sum "$accepted" | cut -d' ' -f1)" = 2d774d5d1e6bfe68122e550daaf23f24d2630d007faaaf52cf520bbf46c74500
test ! -e "$output"
mkdir -p "$(dirname "$output")"
mkdir "$output"
out=$(cd "$output" && pwd)
root=$(git rev-parse --show-toplevel)
parent="$root/research/nist_cover_three_tests_20261116"
archive="$parent/evidence/kernel3-resume-v1.tar.gz"
backmap="$parent/evidence/elliptic-backmap-v1/result.json"
test "$(sha256sum "$archive" | cut -d' ' -f1)" = 0467ebe1f8ecfa93c45cda13dcca67f255211819c99cb638b718790ff4bcb748
test "$(sha256sum "$backmap" | cut -d' ' -f1)" = 72f2b79819fdb80adbf6bdd2536bec3f2906a84e629116009a24623fe8bef129
cpu=$(python3 -c 'import os; print(min(os.sched_getaffinity(0)))')
mkdir "$out/source" "$out/input" "$out/bin" "$out/p192_quartic_fixed_base_20261129" "$out/nist_cover_three_tests_20261116"
cp base_expansion_producer.cpp base_expansion_checker.cpp PROTOCOL.md assessment.json run.sh "$out/source/"
cp "$root/research/p192_quartic_fixed_base_20261129/fixed_base_producer.cpp" "$out/p192_quartic_fixed_base_20261129/"
cp "$parent/relation_openssl_check.cpp" "$out/nist_cover_three_tests_20261116/"
cp "$parent/evidence/opaque-km-primary-v2/source/"*.hpp "$out/source/"
cp "$root/research/p192_quartic_transfer_scale_20261128/resource_time.py" "$out/source/"
cp "$accepted" "$out/input/accepted-result.json"
cp "$backmap" "$out/input/backmap.json"
(cd "$parent/evidence" && sha256sum -c kernel3-resume-v1.archive.sha256) > "$out/archive-check.txt"
prefix=kernel3-resume-v1/replay/nist_cover_three_tests_20261116
tar -xzf "$archive" -C "$out/input" --strip-components=3 "$prefix/evidence/p192-d7-kernel3-plane-quartic.json"
printf '%s\n' "$cpu" > "$out/selected-cpu.txt"
git rev-parse HEAD > "$out/source-commit.txt"
c++ --version > "$out/compiler-version.txt"
openssl version > "$out/openssl-version.txt"
sha256sum "$out/source/"* "$out/p192_quartic_fixed_base_20261129/"* "$out/nist_cover_three_tests_20261116/"* "$archive" "$out/input/"*.json "$out/input/evidence/"*.json > "$out/build-input-manifest.sha256"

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

run_timed producer-build 900 c++ -std=c++17 -O2 -Wall -Wextra -Werror -pedantic -I "$out/source" \
    "$out/source/base_expansion_producer.cpp" -lgmpxx -lgmp -lcrypto -o "$out/bin/producer"
run_timed checker-build 900 c++ -std=c++17 -O2 -Wall -Wextra -Werror -pedantic -I "$out/source" \
    "$out/source/base_expansion_checker.cpp" -lgmpxx -lgmp -lcrypto -o "$out/bin/checker"
chmod 0555 "$out/bin/producer" "$out/bin/checker"
sha256sum "$out/source/"* "$out/p192_quartic_fixed_base_20261129/"* "$out/nist_cover_three_tests_20261116/"* "$out/input/"*.json "$out/input/evidence/"*.json "$out/bin/"* > "$out/pre-call-manifest.sha256"
run_timed producer 7200 "$out/bin/producer" "$out/input/evidence/p192-d7-kernel3-plane-quartic.json" "$out/input/backmap.json" "$out/input/accepted-result.json" "$out/result.json"
sha256sum "$out/result.json" > "$out/checker-input-manifest.sha256"
run_timed checker 7200 "$out/bin/checker" "$out/input/evidence/p192-d7-kernel3-plane-quartic.json" "$out/input/backmap.json" "$out/input/accepted-result.json" "$out/result.json"
cp "$out/checker.stdout" "$out/checker-result.json"
jq -e '.new_points > 0 and .new_split_fibers > 0 and .actual_vertical_KM_checks == .new_split_fibers and .actual_nonvertical_KM_checks == .new_closed_nonvertical_sections and .controls >= 7' "$out/result.json" >/dev/null
jq -e '.vertical_restriction_checks == 20000 and .new_point_image_checks > 0 and .public_composition_checks == 4 and .corruption_controls >= 7' "$out/checker-result.json" >/dev/null
sha256sum base_expansion_producer.cpp base_expansion_checker.cpp PROTOCOL.md assessment.json run.sh > "$out/post-call-source-manifest.sha256"
sha256sum -c "$out/pre-call-manifest.sha256" > "$out/unchanged-bytes.txt"
