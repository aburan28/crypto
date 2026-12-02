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
headers="$parent/evidence/opaque-km-primary-v2/source"
test "$(sha256sum "$archive" | cut -d' ' -f1)" = 0467ebe1f8ecfa93c45cda13dcca67f255211819c99cb638b718790ff4bcb748
test "$(sha256sum "$backmap" | cut -d' ' -f1)" = 72f2b79819fdb80adbf6bdd2536bec3f2906a84e629116009a24623fe8bef129
affinity=$(taskset -pc $$ | awk -F': ' '{print $2}')
cpu=${affinity%%,*}
cpu=${cpu%%-*}
test -n "$cpu"
mkdir "$out/source" "$out/input" "$out/bin" "$out/nist_cover_three_tests_20261116"
cp fiber_census_producer.cpp fiber_census_checker.cpp PROTOCOL.md CAPACITY.md README.md assessment.json seed-manifest.json control-receipt.json run.sh "$out/source/"
cp "$parent/closed_fibers.cpp" "$parent/relation_openssl_check.cpp" "$out/nist_cover_three_tests_20261116/"
cp "$headers/"*.hpp "$out/source/"
cp "$accepted" "$out/input/accepted-result.json"
cp "$backmap" "$out/input/backmap.json"
jq '.projected_base[:225]' "$accepted" > "$out/input/target-prefix.json"
test "$(sha256sum "$out/input/target-prefix.json" | cut -d' ' -f1)" = 2324a62fa75f9c203c2ea06280bc85757f99c04ccc945dbb82220e49853ad93f
(cd "$parent/evidence" && sha256sum -c kernel3-resume-v1.archive.sha256) > "$out/archive-check.txt"
prefix=kernel3-resume-v1/replay/nist_cover_three_tests_20261116
tar -xzf "$archive" -C "$out/input" --strip-components=3 "$prefix/evidence/p192-d7-kernel3-plane-quartic.json"
test "$(sha256sum "$out/input/evidence/p192-d7-kernel3-plane-quartic.json" | cut -d' ' -f1)" = 38df7f8a2635de0d241fce94e3a9ba3060d04373cee48c8d4fd73e96229ea540
printf '%s\n' "$cpu" > "$out/selected-cpu.txt"
git rev-parse HEAD > "$out/source-commit.txt"
c++ --version > "$out/compiler-version.txt"
openssl version > "$out/openssl-version.txt"
uname -a > "$out/uname.txt"
sha256sum "$out/source/"* "$out/nist_cover_three_tests_20261116/"* "$archive" "$out/input/"*.json "$out/input/evidence/"*.json > "$out/build-input-manifest.sha256"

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
    "$out/source/fiber_census_producer.cpp" -lgmpxx -lgmp -lcrypto -o "$out/bin/producer"
run_timed checker-build 600 c++ -std=c++17 -O2 -Wall -Wextra -Werror -pedantic -I "$out/source" \
    "$out/source/fiber_census_checker.cpp" -lgmpxx -lgmp -lcrypto -o "$out/bin/checker"
chmod 0555 "$out/bin/producer" "$out/bin/checker"
run_timed producer-controls 60 "$out/bin/producer" --self-test
run_timed checker-controls 60 "$out/bin/checker" --self-test
jq -e '.scientific_sources_read == 0 and .factor_fixture == true and .irreducibility_fixture == true and .mutation_rejected == true' "$out/producer-controls.stdout" >/dev/null
jq -e '.scientific_sources_read == 0 and .irreducibility_fixture == true and .pair_field_fixture == true and .mutation_rejected == true' "$out/checker-controls.stdout" >/dev/null
sha256sum "$out/source/"* "$out/nist_cover_three_tests_20261116/"* "$out/input/"*.json "$out/input/evidence/"*.json "$out/bin/"* > "$out/pre-call-manifest.sha256"
run_timed producer 7200 "$out/bin/producer" "$out/input/evidence/p192-d7-kernel3-plane-quartic.json" "$out/input/backmap.json" "$out/input/accepted-result.json" "$out/result.json"
sed -n 's/^STAGES //p' "$out/producer.stderr" > "$out/producer-stages.json"
jq -e '.stages | length == 4' "$out/producer-stages.json" >/dev/null
sha256sum "$out/result.json" > "$out/checker-input-manifest.sha256"
run_timed checker 7200 "$out/bin/checker" "$out/input/evidence/p192-d7-kernel3-plane-quartic.json" "$out/input/backmap.json" "$out/input/accepted-result.json" "$out/result.json"
cp "$out/checker.stdout" "$out/checker-result.json"
run_timed deterministic-replay 7200 "$out/bin/producer" "$out/input/evidence/p192-d7-kernel3-plane-quartic.json" "$out/input/backmap.json" "$out/input/accepted-result.json" "$out/result-replay.json"
cmp "$out/result.json" "$out/result-replay.json"
sed -n 's/^STAGES //p' "$out/deterministic-replay.stderr" > "$out/deterministic-replay-stages.json"
jq -S '.stages | map(.name)' "$out/producer-stages.json" > "$out/producer-stage-names.json"
jq -S '.stages | map(.name)' "$out/deterministic-replay-stages.json" > "$out/deterministic-replay-stage-names.json"
cmp "$out/producer-stage-names.json" "$out/deterministic-replay-stage-names.json"
printf '%s\n' 'result.json and result-replay.json are byte-identical' > "$out/deterministic-replay.txt"
sha256sum fiber_census_producer.cpp fiber_census_checker.cpp PROTOCOL.md CAPACITY.md README.md assessment.json seed-manifest.json control-receipt.json run.sh > "$out/post-call-source-manifest.sha256"
sha256sum -c "$out/pre-call-manifest.sha256" > "$out/unchanged-bytes.txt"
sha256sum "$out/result.json" "$out/result-replay.json" "$out/checker-result.json" > "$out/result-manifest.sha256"
jq -e '
  .target_columns == 225 and .complete_fibers == 225 and .fiber_degree == 6 and
  .rational_places == 304 and .prior_exact_image_rational_control == 304 and
  .degree2_places == .distinct_degree2_places and .new_target_columns == 0 and
  .factor_product_checks == 225 and .conjugate_map_checks == (2 * .degree2_places) and
  .trace_2Q_checks == .degree2_places and .stage_count == 4 and .controls >= 6
' "$out/result.json" >/dev/null
jq -e '
  .fiber_checks == 225 and .factor_product_checks == 225 and .rational_places == 304 and
  .degree2_place_checks == .trace_2Q_checks and .conjugate_map_checks == (2 * .degree2_place_checks) and
  .corruption_controls >= 6
' "$out/checker-result.json" >/dev/null
positive=false
if jq -e '.degree2_places > 0' "$out/result.json" >/dev/null; then positive=true; fi
printf '{"arithmetic_accepted":true,"base_expansion_positive":%s,"relation_result":false}\n' "$positive" > "$out/acceptance.json"
printf 'completed complete-fiber degree-two census: base_expansion_positive=%s\n' "$positive"
