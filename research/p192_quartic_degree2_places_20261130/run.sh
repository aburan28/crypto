#!/bin/bash
set -euo pipefail
test "$#" -eq 3
accepted=$(realpath "$1")
conic=$(realpath "$2")
requested_out=$(realpath -m "$3")
cd "$(dirname "$0")"
test -f "$accepted" -a -f "$conic"
test "$(sha256sum "$accepted" | cut -d' ' -f1)" = 2d774d5d1e6bfe68122e550daaf23f24d2630d007faaaf52cf520bbf46c74500
test "$(sha256sum "$conic" | cut -d' ' -f1)" = d715ce902e5bba18487610da294f1b98a5e07554e2bfd85ea43ae123c8b4f1bb
test ! -e "$requested_out"
mkdir -p "$(dirname "$requested_out")"
mkdir "$requested_out"
out=$(cd "$requested_out" && pwd)
root=$(git rev-parse --show-toplevel)
parent="$root/research/nist_cover_three_tests_20261116"
archive="$parent/evidence/kernel3-resume-v1.tar.gz"
backmap="$parent/evidence/elliptic-backmap-v1/result.json"
headers="$parent/evidence/opaque-km-primary-v2/source"
test "$(sha256sum "$archive" | cut -d' ' -f1)" = 0467ebe1f8ecfa93c45cda13dcca67f255211819c99cb638b718790ff4bcb748
test "$(sha256sum "$backmap" | cut -d' ' -f1)" = 72f2b79819fdb80adbf6bdd2536bec3f2906a84e629116009a24623fe8bef129
affinity=$(taskset -pc $$ | awk -F': ' '{print $2}')
cpu=${affinity%%,*}
cpu=${cpu%%-*}
test -n "$cpu"
mkdir "$out/source" "$out/input" "$out/bin" "$out/p192_quartic_fixed_base_20261129" "$out/nist_cover_three_tests_20261116"
cp degree2_producer.cpp degree2_checker.cpp PROTOCOL.md CAPACITY.md README.md assessment.json \
    seed-manifest.json control-receipt.json run.sh "$out/source/"
cp "$root/research/p192_quartic_fixed_base_20261129/fixed_base_producer.cpp" "$out/p192_quartic_fixed_base_20261129/"
cp "$parent/relation_openssl_check.cpp" "$out/nist_cover_three_tests_20261116/"
cp "$headers/"*.hpp "$out/source/"
cp "$accepted" "$out/input/accepted-result.json"
cp "$conic" "$out/input/conic-result.json"
cp "$backmap" "$out/input/backmap.json"
(cd "$parent/evidence" && sha256sum -c kernel3-resume-v1.archive.sha256) > "$out/archive-check.txt"
prefix=kernel3-resume-v1/replay/nist_cover_three_tests_20261116
tar -xzf "$archive" -C "$out/input" --strip-components=3 "$prefix/evidence/p192-d7-kernel3-plane-quartic.json"
test "$(sha256sum "$out/input/evidence/p192-d7-kernel3-plane-quartic.json" | cut -d' ' -f1)" = 38df7f8a2635de0d241fce94e3a9ba3060d04373cee48c8d4fd73e96229ea540
printf '%s\n' "$cpu" > "$out/selected-cpu.txt"
git rev-parse HEAD > "$out/source-commit.txt"
c++ --version > "$out/compiler-version.txt"
openssl version > "$out/openssl-version.txt"
uname -a > "$out/uname.txt"
sha256sum "$out/source/"* "$out/p192_quartic_fixed_base_20261129/"* "$out/nist_cover_three_tests_20261116/"* "$archive" "$out/input/"*.json "$out/input/evidence/"*.json > "$out/build-input-manifest.sha256"

run_timed() {
    local label=$1 limit=$2
    shift 2
    set +e
    (
        ulimit -v 1048576
        /usr/bin/time -f '{"wall_s":%e,"user_s":%U,"system_s":%S,"max_rss_kib":%M,"exit_code":%x}' -o "$out/$label-cost.json" \
            timeout "$limit" taskset -c "$cpu" "$@" > "$out/$label.stdout" 2> "$out/$label.stderr"
    )
    local code=$?
    set -e
    printf '%s\n' "$code" > "$out/$label-EXIT_CODE.txt"
    jq -e --argjson code "$code" '.exit_code == $code' "$out/$label-cost.json" >/dev/null
    test "$code" -eq 0
}

run_timed producer-build 600 c++ -std=c++17 -O2 -Wall -Wextra -Werror -pedantic -I "$out/source" \
    "$out/source/degree2_producer.cpp" -lgmpxx -lgmp -lcrypto -o "$out/bin/producer"
run_timed checker-build 600 c++ -std=c++17 -O2 -Wall -Wextra -Werror -pedantic -I "$out/source" \
    "$out/source/degree2_checker.cpp" -lgmpxx -lgmp -lcrypto -o "$out/bin/checker"
chmod 0555 "$out/bin/producer" "$out/bin/checker"
run_timed producer-controls 60 "$out/bin/producer" --self-test
run_timed checker-controls 60 "$out/bin/checker" --self-test
jq -e '.scientific_sources_read == 0 and .field_fixture == true and .frobenius_fixture == true and .series_fixture == true' "$out/producer-controls.stdout" >/dev/null
jq -e '.scientific_sources_read == 0 and .pair_field_fixture == true and .inverse_fixture == true and .conjugation_fixture == true' "$out/checker-controls.stdout" >/dev/null
sha256sum "$out/source/"* "$out/p192_quartic_fixed_base_20261129/"* "$out/nist_cover_three_tests_20261116/"* "$out/input/"*.json "$out/input/evidence/"*.json "$out/bin/"* > "$out/pre-call-manifest.sha256"
run_timed producer 7200 "$out/bin/producer" "$out/input/evidence/p192-d7-kernel3-plane-quartic.json" "$out/input/backmap.json" "$out/input/accepted-result.json" "$out/input/conic-result.json" "$out/result.json"
sed -n 's/^STAGES //p' "$out/producer.stderr" > "$out/producer-stages.json"
jq -e '.stages | length == 6' "$out/producer-stages.json" >/dev/null
sha256sum "$out/result.json" > "$out/checker-input-manifest.sha256"
run_timed checker 7200 "$out/bin/checker" "$out/input/evidence/p192-d7-kernel3-plane-quartic.json" "$out/input/backmap.json" "$out/input/accepted-result.json" "$out/input/conic-result.json" "$out/result.json"
cp "$out/checker.stdout" "$out/checker-result.json"
run_timed deterministic-replay 7200 "$out/bin/producer" "$out/input/evidence/p192-d7-kernel3-plane-quartic.json" "$out/input/backmap.json" "$out/input/accepted-result.json" "$out/input/conic-result.json" "$out/result-replay.json"
cmp "$out/result.json" "$out/result-replay.json"
sed -n 's/^STAGES //p' "$out/deterministic-replay.stderr" > "$out/deterministic-replay-stages.json"
jq -S '.stages | map(.name)' "$out/producer-stages.json" > "$out/producer-stage-names.json"
jq -S '.stages | map(.name)' "$out/deterministic-replay-stages.json" > "$out/deterministic-replay-stage-names.json"
cmp "$out/producer-stage-names.json" "$out/deterministic-replay-stage-names.json"
printf '%s\n' 'result.json and result-replay.json are byte-identical' > "$out/deterministic-replay.txt"
sha256sum degree2_producer.cpp degree2_checker.cpp PROTOCOL.md CAPACITY.md README.md assessment.json \
    seed-manifest.json control-receipt.json run.sh > "$out/post-call-source-manifest.sha256"
sha256sum -c "$out/pre-call-manifest.sha256" > "$out/unchanged-bytes.txt"
sha256sum "$out/result.json" "$out/result-replay.json" "$out/checker-result.json" > "$out/result-manifest.sha256"
jq -e '
  .source_points == 1536 and
  (.degree_drop_or_infinity + .ordinary_split + .ordinary_irreducible + .ordinary_double + .flex_linear + .hyperflex) == 1536 and
  .admitted_relations == .actual_KM_checks and
  .admitted_relations == .transported_P192_checks and
  .distinct_degree2_places <= .admitted_relations and
  .stage_count == 6 and .controls >= 10
' "$out/result.json" >/dev/null
jq -e '
  .source_checks == 1536 and .degree2_relation_checks == .producer_KM_checks_bound and
  .conjugate_map_checks == (2 * .degree2_relation_checks) and .corruption_controls >= 6
' "$out/checker-result.json" >/dev/null
set +e
jq -e '
  .source_points == 1536 and
  (.degree_drop_or_infinity + .ordinary_split + .ordinary_irreducible + .ordinary_double + .flex_linear + .hyperflex) == 1536 and
  .admitted_relations == .actual_KM_checks and
  .admitted_relations == .transported_P192_checks and
  .distinct_degree2_places <= .admitted_relations and
  .rank_gain > 0 and .efficiency_gate == true and .controls >= 10
' "$out/result.json" >/dev/null
producer_gate=$?
jq -e '
  .source_checks == 1536 and .degree2_relation_checks == .producer_KM_checks_bound and
  .conjugate_map_checks == (2 * .degree2_relation_checks) and
  .rank_gain > 0 and .corruption_controls >= 6
' "$out/checker-result.json" >/dev/null
checker_gate=$?
set -e
printf '{"producer_gate_exit":%d,"checker_gate_exit":%d,"accepted":%s}\n' "$producer_gate" "$checker_gate" "$([ "$producer_gate" -eq 0 ] && [ "$checker_gate" -eq 0 ] && printf true || printf false)" > "$out/acceptance.json"
printf 'completed degree-two closed-place run: accepted=%s\n' "$([ "$producer_gate" -eq 0 ] && [ "$checker_gate" -eq 0 ] && printf true || printf false)"
