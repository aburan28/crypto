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
sha256sum contact_producer.cpp contact_checker.cpp PROTOCOL.md CAPACITY.md README.md ACCEPTANCE.md seed-manifest.json build-controls.sh run.sh > "$out/source-manifest.sha256"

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
    jq -n --argjson started "$started_ns" --argjson ended "$ended_ns" --argjson code "$code" \
        '{wall_ns: ($ended - $started), user_s: "unavailable: GNU time absent", system_s: "unavailable: GNU time absent", max_rss_kib: "unavailable: GNU time absent", exit_code: $code}' > "$out/$label-cost.json"
    printf '%s\n' "$code" > "$out/$label-EXIT_CODE.txt"
    jq -e --argjson code "$code" '.exit_code == $code' "$out/$label-cost.json" >/dev/null
    test "$code" -eq 0
}

run_timed producer-build c++ -std=c++17 -O2 -Wall -Wextra -Werror -pedantic \
    -I "$headers" contact_producer.cpp -lgmpxx -lgmp -lcrypto -o "$out/bin/producer"
run_timed checker-build c++ -std=c++17 -O2 -Wall -Wextra -Werror -pedantic \
    contact_checker.cpp -lgmpxx -lgmp -lcrypto -o "$out/bin/checker"
run_timed producer-controls "$out/bin/producer" --self-test
run_timed checker-controls "$out/bin/checker" --self-test
jq -e '.contact_rank_four == true and .proper_member == true and .factor_fixture == true and .hash_to_field == true and .mutation_rejected == true and .scientific_sources_read == 0 and .signed_independent_verdict == false' "$out/producer-controls.stdout" >/dev/null
jq -e '.contact_rank_four == true and .proper_member == true and .factor_fixture == true and .pair_field_rows == true and .mutation_rejected == true and .scientific_sources_read == 0 and .signed_independent_verdict == false' "$out/checker-controls.stdout" >/dev/null
sha256sum "$out/bin/producer" "$out/bin/checker" > "$out/binary-manifest.sha256"
sha256sum -c "$out/source-manifest.sha256" > "$out/unchanged-source.txt"
printf '%s\n' 'static controls passed; no scientific input was read and no relation result was generated' > "$out/standing.txt"
