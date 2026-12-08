#!/bin/bash
set -euo pipefail
test "$#" -eq 2
accepted=$(realpath "$1")
requested_out=$(realpath -m "$2")
cd "$(dirname "$0")"
test -f "$accepted"
test "$(sha256sum "$accepted" | cut -d' ' -f1)" = 2d774d5d1e6bfe68122e550daaf23f24d2630d007faaaf52cf520bbf46c74500
test ! -e "$requested_out"
mkdir -p "$(dirname "$requested_out")"
mkdir "$requested_out"
out=$(cd "$requested_out" && pwd)
root=$(git rev-parse --show-toplevel)
parent="$root/research/nist_cover_three_tests_20261116"
archive="$parent/evidence/kernel3-resume-v1.tar.gz"
backmap="$parent/evidence/elliptic-backmap-v1/result.json"
test "$(sha256sum "$archive" | cut -d' ' -f1)" = 0467ebe1f8ecfa93c45cda13dcca67f255211819c99cb638b718790ff4bcb748
test "$(sha256sum "$backmap" | cut -d' ' -f1)" = 72f2b79819fdb80adbf6bdd2536bec3f2906a84e629116009a24623fe8bef129
cpu=$(python3 -c 'import os; print(min(os.sched_getaffinity(0)))')
mkdir "$out/source" "$out/input" "$out/bin" "$out/p192_quartic_fixed_base_20261129" "$out/nist_cover_three_tests_20261116"
cp conic_producer.cpp conic_checker.cpp PROTOCOL.md assessment.json README.md run.sh "$out/source/"
cp "$root/research/p192_quartic_fixed_base_20261129/fixed_base_producer.cpp" "$out/p192_quartic_fixed_base_20261129/"
cp "$parent/relation_openssl_check.cpp" "$out/nist_cover_three_tests_20261116/"
cp "$parent/evidence/opaque-km-primary-v2/source/"*.hpp "$out/source/"
cp "$root/research/p192_quartic_transfer_scale_20261128/resource_time.py" "$out/source/"
cp "$accepted" "$out/input/accepted-result.json"
cp "$backmap" "$out/input/backmap.json"
(cd "$parent/evidence" && sha256sum -c kernel3-resume-v1.archive.sha256) > "$out/archive-check.txt"
prefix=kernel3-resume-v1/replay/nist_cover_three_tests_20261116
tar -xzf "$archive" -C "$out/input" --strip-components=3 "$prefix/evidence/p192-d7-kernel3-plane-quartic.json"
test "$(sha256sum "$out/input/evidence/p192-d7-kernel3-plane-quartic.json" | cut -d' ' -f1)" = 38df7f8a2635de0d241fce94e3a9ba3060d04373cee48c8d4fd73e96229ea540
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

run_timed producer-build 600 c++ -std=c++17 -O2 -Wall -Wextra -Werror -pedantic -I "$out/source" \
    "$out/source/conic_producer.cpp" -lgmpxx -lgmp -lcrypto -o "$out/bin/producer"
run_timed checker-build 600 c++ -std=c++17 -O2 -Wall -Wextra -Werror -pedantic -I "$out/source" \
    "$out/source/conic_checker.cpp" -lgmpxx -lgmp -lcrypto -o "$out/bin/checker"
chmod 0555 "$out/bin/producer" "$out/bin/checker"
sha256sum "$out/source/"* "$out/p192_quartic_fixed_base_20261129/"* "$out/nist_cover_three_tests_20261116/"* "$out/input/"*.json "$out/input/evidence/"*.json "$out/bin/"* > "$out/pre-call-manifest.sha256"
run_timed producer 7200 "$out/bin/producer" "$out/input/evidence/p192-d7-kernel3-plane-quartic.json" "$out/input/backmap.json" "$out/input/accepted-result.json" "$out/result.json"
sed -n 's/^STAGES //p' "$out/producer.stderr" > "$out/producer-stages.json"
jq -e '.stages | length == 6' "$out/producer-stages.json" >/dev/null
sha256sum "$out/result.json" > "$out/checker-input-manifest.sha256"
run_timed checker 7200 "$out/bin/checker" "$out/input/evidence/p192-d7-kernel3-plane-quartic.json" "$out/input/backmap.json" "$out/input/accepted-result.json" "$out/result.json"
cp "$out/checker.stdout" "$out/checker-result.json"
run_timed deterministic-replay 7200 "$out/bin/producer" "$out/input/evidence/p192-d7-kernel3-plane-quartic.json" "$out/input/backmap.json" "$out/input/accepted-result.json" "$out/result-replay.json"
sed -n 's/^STAGES //p' "$out/deterministic-replay.stderr" > "$out/deterministic-replay-stages.json"
jq -e '.stages | length == 6' "$out/deterministic-replay-stages.json" >/dev/null
cmp "$out/result.json" "$out/result-replay.json"
printf '%s\n' 'result.json and result-replay.json are byte-identical' > "$out/deterministic-replay.txt"
jq -e '.target_relations == 512 and .actual_KM_checks == 512 and .transported_P192_checks == 512 and .rank_gain > 0 and .efficiency_gate == true and .controls >= 8' "$out/result.json" >/dev/null
jq -e '.conic_relation_checks == 512 and .producer_KM_checks_bound == 512 and .rank_gain > 0 and .public_composition_checks == 4 and .corruption_controls >= 7' "$out/checker-result.json" >/dev/null
sha256sum conic_producer.cpp conic_checker.cpp PROTOCOL.md assessment.json README.md run.sh > "$out/post-call-source-manifest.sha256"
sha256sum -c "$out/pre-call-manifest.sha256" > "$out/unchanged-bytes.txt"
