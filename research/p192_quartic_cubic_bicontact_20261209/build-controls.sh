#!/bin/bash
set -euo pipefail
test "$#" -eq 1
requested_out=$(realpath -m "$1")
test ! -e "$requested_out"
mkdir -p "$(dirname "$requested_out")"
mkdir "$requested_out"
out=$(cd "$requested_out" && pwd)
cd "$(dirname "$0")"
root=$(git rev-parse --show-toplevel)
headers="$root/research/nist_cover_three_tests_20261116/evidence/opaque-km-primary-v2/source"
mkdir "$out/bin"
git rev-parse HEAD > "$out/source-commit.txt"
c++ --version > "$out/compiler-version.txt"
openssl version > "$out/openssl-version.txt"
sha256sum cubic_bicontact_control.cpp cubic_producer.cpp cubic_checker.cpp \
    expected-control.json PROTOCOL.md CAPACITY.md README.md seed-manifest.json \
    ACCEPTANCE.md build-controls.sh run.sh > "$out/source-manifest.sha256"

run_timed() {
    local label=$1
    shift
    local started_ns ended_ns code
    started_ns=$(date +%s%N)
    set +e
    "$@" > "$out/$label.stdout" 2> "$out/$label.stderr"
    code=$?
    set -e
    ended_ns=$(date +%s%N)
    jq -n --argjson started "$started_ns" --argjson ended "$ended_ns" \
        --argjson code "$code" \
        '{wall_ns:($ended-$started),exit_code:$code}' \
        > "$out/$label-cost.json"
    printf '%s\n' "$code" > "$out/$label-EXIT_CODE.txt"
    test "$code" -eq 0
}

strict=(-std=c++17 -O2 -Wall -Wextra -Werror -pedantic)
sanitize=(-std=c++17 -O1 -g -Wall -Wextra -Werror -pedantic \
    -fsanitize=address,undefined -fno-sanitize-recover=all)
run_timed algebra-build c++ "${strict[@]}" cubic_bicontact_control.cpp \
    -o "$out/bin/algebra-control"
run_timed producer-build c++ "${strict[@]}" -I "$headers" \
    cubic_producer.cpp -lgmpxx -lgmp -lcrypto -o "$out/bin/producer"
run_timed checker-build c++ "${strict[@]}" cubic_checker.cpp \
    -lgmpxx -lgmp -lcrypto -o "$out/bin/checker"
run_timed algebra-control "$out/bin/algebra-control" --self-test
run_timed producer-control "$out/bin/producer" --self-test
run_timed checker-control "$out/bin/checker" --self-test
cmp "$out/algebra-control.stdout" expected-control.json
jq -e '.contact_rank_eight==true and .control_rank_eight==true and
  .proper_member==true and .factor_fixture==true and
  .resultant_fixture==true and .singular_fixture==true and
  .hash_to_field==true and
  .mutation_rejected==true and .scientific_sources_read==0 and
  .signed_independent_verdict==false' "$out/producer-control.stdout" >/dev/null
jq -e '.contact_rank_eight==true and .control_rank_eight==true and
  .proper_member==true and .factor_fixture==true and
  .resultant_fixture==true and .singular_fixture==true and
  .pair_field_rows==true and
  .mutation_rejected==true and .scientific_sources_read==0 and
  .signed_independent_verdict==false' "$out/checker-control.stdout" >/dev/null

run_timed algebra-sanitizer-build c++ "${sanitize[@]}" \
    cubic_bicontact_control.cpp -o "$out/bin/algebra-control-sanitized"
run_timed producer-sanitizer-build c++ "${sanitize[@]}" -I "$headers" \
    cubic_producer.cpp -lgmpxx -lgmp -lcrypto \
    -o "$out/bin/producer-sanitized"
run_timed checker-sanitizer-build c++ "${sanitize[@]}" cubic_checker.cpp \
    -lgmpxx -lgmp -lcrypto -o "$out/bin/checker-sanitized"
run_timed algebra-sanitizer env ASAN_OPTIONS=detect_leaks=1 \
    UBSAN_OPTIONS=halt_on_error=1 "$out/bin/algebra-control-sanitized" --self-test
run_timed producer-sanitizer env ASAN_OPTIONS=detect_leaks=1 \
    UBSAN_OPTIONS=halt_on_error=1 "$out/bin/producer-sanitized" --self-test
run_timed checker-sanitizer env ASAN_OPTIONS=detect_leaks=1 \
    UBSAN_OPTIONS=halt_on_error=1 "$out/bin/checker-sanitized" --self-test
cmp "$out/algebra-control.stdout" "$out/algebra-sanitizer.stdout"
cmp "$out/producer-control.stdout" "$out/producer-sanitizer.stdout"
cmp "$out/checker-control.stdout" "$out/checker-sanitizer.stdout"
sha256sum "$out/bin/"* > "$out/binary-manifest.sha256"
sha256sum -c "$out/source-manifest.sha256" > "$out/unchanged-source.txt"
printf '%s\n' \
    'static controls passed; no scientific source was read and no P-192 relation result was generated' \
    > "$out/standing.txt"
