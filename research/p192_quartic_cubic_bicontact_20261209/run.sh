#!/bin/bash
set -euo pipefail
test "$#" -eq 3
accepted=$(realpath "$1")
census=$(realpath "$2")
requested_out=$(realpath -m "$3")
test -f "$accepted"
test -f "$census"
test ! -e "$requested_out"
test "$(sha256sum "$accepted" | cut -d' ' -f1)" = 2d774d5d1e6bfe68122e550daaf23f24d2630d007faaaf52cf520bbf46c74500
jq -e '.complete_fibers == 225 and .target_columns == 225 and .degree2_places >= 4' "$census" >/dev/null
command -v /usr/bin/time >/dev/null
mkdir -p "$(dirname "$requested_out")"
mkdir "$requested_out"
out=$(cd "$requested_out" && pwd)
cd "$(dirname "$0")"
root=$(git rev-parse --show-toplevel)
parent="$root/research/nist_cover_three_tests_20261116"
headers="$parent/evidence/opaque-km-primary-v2/source"
archive="$parent/evidence/kernel3-resume-v1.tar.gz"
backmap="$parent/evidence/elliptic-backmap-v1/result.json"
test "$(sha256sum "$archive" | cut -d' ' -f1)" = 0467ebe1f8ecfa93c45cda13dcca67f255211819c99cb638b718790ff4bcb748
test "$(sha256sum "$backmap" | cut -d' ' -f1)" = 72f2b79819fdb80adbf6bdd2536bec3f2906a84e629116009a24623fe8bef129
affinity=$(taskset -pc $$ | awk -F': ' '{print $2}')
cpu=${affinity%%,*}
cpu=${cpu%%-*}
test -n "$cpu"
mkdir -p "$out/source/p192_quartic_cubic_bicontact_20261209" \
    "$out/source/p192_quartic_fixed_base_20261129" \
    "$out/source/nist_cover_three_tests_20261116" "$out/source/include" \
    "$out/input/evidence" "$out/bin"
cp cubic_bicontact_control.cpp cubic_producer.cpp cubic_checker.cpp \
    expected-control.json PROTOCOL.md CAPACITY.md README.md ACCEPTANCE.md \
    seed-manifest.json build-controls.sh run.sh \
    "$out/source/p192_quartic_cubic_bicontact_20261209/"
cp "$root/research/p192_quartic_fixed_base_20261129/fixed_base_producer.cpp" \
    "$out/source/p192_quartic_fixed_base_20261129/"
cp "$parent/relation_openssl_check.cpp" "$parent/closed_fibers.cpp" \
    "$root/research/p192_quartic_fiber_degree2_20261130/fiber_census_checker.cpp" \
    "$out/source/nist_cover_three_tests_20261116/"
cp "$headers/"*.hpp "$out/source/include/"
cp "$accepted" "$out/input/accepted-result.json"
cp "$census" "$out/input/census-result.json"
cp "$backmap" "$out/input/backmap.json"
(cd "$parent/evidence" && sha256sum -c kernel3-resume-v1.archive.sha256) > "$out/archive-check.txt"
prefix=kernel3-resume-v1/replay/nist_cover_three_tests_20261116
tar -xzf "$archive" -C "$out/input" --strip-components=3 \
    "$prefix/evidence/p192-d7-kernel3-plane-quartic.json"
test "$(sha256sum "$out/input/evidence/p192-d7-kernel3-plane-quartic.json" | cut -d' ' -f1)" = 38df7f8a2635de0d241fce94e3a9ba3060d04373cee48c8d4fd73e96229ea540
printf '%s\n' "$cpu" > "$out/selected-cpu.txt"
git rev-parse HEAD > "$out/source-commit.txt"
c++ --version > "$out/compiler-version.txt"
openssl version > "$out/openssl-version.txt"
uname -a > "$out/uname.txt"
sha256sum "$out/source/"*/* "$out/input/"*.json "$out/input/evidence/"*.json \
    "$archive" > "$out/build-input-manifest.sha256"

run_timed() {
    local label=$1 limit=$2
    shift 2
    set +e
    (
        ulimit -v 1048576
        /usr/bin/time -f '{"wall_s":%e,"user_s":%U,"system_s":%S,"max_rss_kib":%M,"exit_code":%x}' \
            -o "$out/$label-cost.json" timeout "$limit" taskset -c "$cpu" "$@" \
            > "$out/$label.stdout" 2> "$out/$label.stderr"
    )
    local code=$?
    set -e
    printf '%s\n' "$code" > "$out/$label-EXIT_CODE.txt"
    jq -e --argjson code "$code" '.exit_code == $code' "$out/$label-cost.json" >/dev/null
    test "$code" -eq 0
}

producer_source="$out/source/p192_quartic_cubic_bicontact_20261209/cubic_producer.cpp"
checker_source="$out/source/p192_quartic_cubic_bicontact_20261209/cubic_checker.cpp"
algebra_source="$out/source/p192_quartic_cubic_bicontact_20261209/cubic_bicontact_control.cpp"
census_checker_source="$out/source/nist_cover_three_tests_20261116/fiber_census_checker.cpp"
run_timed algebra-build 900 c++ -std=c++17 -O2 -Wall -Wextra -Werror -pedantic \
    "$algebra_source" -o "$out/bin/algebra-control"
run_timed producer-build 900 c++ -std=c++17 -O2 -Wall -Wextra -Werror -pedantic \
    -I "$out/source/include" "$producer_source" -lgmpxx -lgmp -lcrypto \
    -o "$out/bin/producer"
run_timed checker-build 900 c++ -std=c++17 -O2 -Wall -Wextra -Werror -pedantic \
    -I "$out/source/include" "$checker_source" -lgmpxx -lgmp -lcrypto \
    -o "$out/bin/checker"
run_timed census-checker-build 900 c++ -std=c++17 -O2 -Wall -Wextra -Werror -pedantic \
    -I "$out/source/include" "$census_checker_source" -lgmpxx -lgmp -lcrypto \
    -o "$out/bin/census-checker"
run_timed producer-controls 60 "$out/bin/producer" --self-test
run_timed checker-controls 60 "$out/bin/checker" --self-test
run_timed algebra-controls 60 "$out/bin/algebra-control" --self-test
cmp "$out/algebra-controls.stdout" \
    "$out/source/p192_quartic_cubic_bicontact_20261209/expected-control.json"
jq -e '.contact_rank_eight == true and .control_rank_eight == true and
  .proper_member == true and .factor_fixture == true and
  .resultant_fixture == true and .singular_fixture == true and
  .hash_to_field == true and .mutation_rejected == true and
  .scientific_sources_read == 0 and .signed_independent_verdict == false' \
  "$out/producer-controls.stdout" >/dev/null
jq -e '.contact_rank_eight == true and .control_rank_eight == true and
  .proper_member == true and .factor_fixture == true and
  .resultant_fixture == true and .singular_fixture == true and
  .pair_field_rows == true and .mutation_rejected == true and
  .scientific_sources_read == 0 and .signed_independent_verdict == false' \
  "$out/checker-controls.stdout" >/dev/null
sha256sum "$out/source/"*/* "$out/input/"*.json "$out/input/evidence/"*.json \
    "$out/bin/"* > "$out/pre-call-manifest.sha256"
run_timed census-checker 7200 "$out/bin/census-checker" \
    "$out/input/evidence/p192-d7-kernel3-plane-quartic.json" \
    "$out/input/backmap.json" "$out/input/accepted-result.json" \
    "$out/input/census-result.json"
cp "$out/census-checker.stdout" "$out/census-checker-result.json"
run_timed producer 7200 "$out/bin/producer" \
    "$out/input/evidence/p192-d7-kernel3-plane-quartic.json" \
    "$out/input/backmap.json" "$out/input/accepted-result.json" \
    "$out/input/census-result.json" "$out/result.json"
sed -n 's/^STAGES //p' "$out/producer.stderr" > "$out/producer-stages.json"
jq -e '.stages | length == 5' "$out/producer-stages.json" >/dev/null
sha256sum "$out/result.json" > "$out/checker-input-manifest.sha256"
run_timed checker 7200 "$out/bin/checker" \
    "$out/input/evidence/p192-d7-kernel3-plane-quartic.json" \
    "$out/input/backmap.json" "$out/input/accepted-result.json" \
    "$out/input/census-result.json" "$out/result.json"
cp "$out/checker.stdout" "$out/checker-result.json"
run_timed deterministic-replay 7200 "$out/bin/producer" \
    "$out/input/evidence/p192-d7-kernel3-plane-quartic.json" \
    "$out/input/backmap.json" "$out/input/accepted-result.json" \
    "$out/input/census-result.json" "$out/result-replay.json"
cmp "$out/result.json" "$out/result-replay.json"
sed -n 's/^STAGES //p' "$out/deterministic-replay.stderr" > "$out/deterministic-replay-stages.json"
jq -S '.stages | map(.name)' "$out/producer-stages.json" > "$out/producer-stage-names.json"
jq -S '.stages | map(.name)' "$out/deterministic-replay-stages.json" > "$out/replay-stage-names.json"
cmp "$out/producer-stage-names.json" "$out/replay-stage-names.json"
sha256sum -c "$out/pre-call-manifest.sha256" > "$out/unchanged-bytes.txt"
sha256sum "$out/result.json" "$out/result-replay.json" "$out/checker-result.json" \
    > "$out/result-manifest.sha256"
jq -e '.raw_per_arm == 4096 and (.arms | length) == 2 and .arms[0].raw == 4096 and .arms[1].raw == 4096 and .arms[0].km_checks == .arms[0].admitted and .arms[1].km_checks == .arms[1].admitted and .arms[0].p192_checks == .arms[0].admitted and .arms[1].p192_checks == .arms[1].admitted' "$out/result.json" >/dev/null
jq -e '.arms[] |
  .elimination_failures ==
    (.nonproper_intersections + .wrong_contact_multiplicities +
     .y_recovery_failures + .nonsquarefree_residuals +
     .incidence_failures + .other_elimination_failures)' \
  "$out/result.json" >/dev/null
jq -e '.fiber_checks == 225 and .degree2_place_checks >= 4 and .trace_2Q_checks == .degree2_place_checks and .corruption_controls >= 6' "$out/census-checker-result.json" >/dev/null
jq -e --slurpfile producer "$out/result.json" '.rational_map_checks + .quadratic_map_checks == ($producer[0].arms | map(.rational_place_occurrences + .quadratic_place_occurrences) | add)' "$out/checker-result.json" >/dev/null
jq -e '.openssl_relation_checks == .geometry_checks and .public_BF_equals_6_checks == 4 and .signed_independent_verdict == false' "$out/checker-result.json" >/dev/null
jq -s '{step_count:length,
  total_wall_s:(map(.wall_s)|add),
  total_user_s:(map(.user_s)|add),
  total_system_s:(map(.system_s)|add),
  peak_step_rss_kib:(map(.max_rss_kib)|max)}' \
  "$out"/*-cost.json > "$out/cost-summary.json"
jq -s '{step_count:length,
  total_wall_s:(map(.wall_s)|add),
  total_user_s:(map(.user_s)|add),
  total_system_s:(map(.system_s)|add),
  peak_step_rss_kib:(map(.max_rss_kib)|max)}' \
  "$out/census-checker-cost.json" "$out/producer-cost.json" \
  "$out/checker-cost.json" "$out/deterministic-replay-cost.json" \
  > "$out/scientific-cost-summary.json"
printf '%s\n' 'result.json and result-replay.json are byte-identical' > "$out/deterministic-replay.txt"
printf '%s\n' 'producer and independent checker completed; report generation remains separate' > "$out/standing.txt"
