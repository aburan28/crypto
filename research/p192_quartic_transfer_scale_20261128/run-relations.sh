#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
test "$#" -eq 1
test ! -e "$1"
mkdir -p "$(dirname "$1")"
mkdir "$1"
out=$(cd "$1" && pwd)
parent=$(cd ../nist_cover_three_tests_20261116 && pwd)
cpu=$(python3 -c 'import os; print(min(os.sched_getaffinity(0)))')
mkdir "$out/source" "$out/input" "$out/bin"
cp scaled_relation.cpp scaled_checker.cpp resource_time.py PROTOCOL.md run-relations.sh "$out/source/"
cp "$parent/relation_openssl_check.cpp" "$out/source/"
cp "$parent/evidence/opaque-km-primary-v2/source/"*.hpp "$out/source/"
archive="$parent/evidence/kernel3-resume-v1.tar.gz"
(cd "$parent/evidence" && sha256sum -c kernel3-resume-v1.archive.sha256) > "$out/archive-check.txt"
prefix=kernel3-resume-v1/replay/nist_cover_three_tests_20261116
tar -xzf "$archive" -C "$out/input" --strip-components=3 \
    "$prefix/inputs/p192-d7-prym.json" \
    "$prefix/evidence/p192-d7-kernel3-plane-quartic.json"
cp "$parent/evidence/elliptic-backmap-v1/result.json" "$out/input/backmap.json"
cp "$parent/evidence/public-classes-v2/result.json" "$out/input/public-classes.json"
printf '%s\n' "$cpu" > "$out/selected-cpu.txt"
git rev-parse HEAD > "$out/source-commit.txt"
c++ --version > "$out/compiler-version.txt"
openssl version > "$out/openssl-version.txt"
sha256sum "$out/source/"* "$archive" "$out/input/"*.json "$out/input/inputs/"*.json "$out/input/evidence/"*.json > "$out/build-input-manifest.sha256"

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

run_timed producer-build 300 c++ -std=c++17 -O2 -Wall -Wextra -Werror -pedantic -I "$out/source" \
    "$out/source/scaled_relation.cpp" -lgmpxx -lgmp -lcrypto -o "$out/bin/producer"
run_timed checker-build 300 c++ -std=c++17 -O2 -Wall -Wextra -Werror -pedantic -I "$out/source" \
    "$out/source/scaled_checker.cpp" -lgmpxx -lgmp -lcrypto -o "$out/bin/checker"
chmod 0555 "$out/bin/producer" "$out/bin/checker"
sha256sum "$out/source/"* "$out/input/"*.json "$out/input/inputs/"*.json "$out/input/evidence/"*.json "$out/bin/"* > "$out/pre-call-manifest.sha256"
run_timed producer 3600 "$out/bin/producer" "$out/input" "$out/input/backmap.json" "$out/input/public-classes.json" 10000 "$out/result.json"
sha256sum "$out/result.json" > "$out/checker-input-manifest.sha256"
run_timed checker 3600 "$out/bin/checker" "$out/input/evidence/p192-d7-kernel3-plane-quartic.json" "$out/input/backmap.json" "$out/result.json"
cp "$out/checker.stdout" "$out/checker-result.json"
sha256sum scaled_relation.cpp scaled_checker.cpp resource_time.py PROTOCOL.md run-relations.sh > "$out/post-call-source-manifest.sha256"
sha256sum -c "$out/pre-call-manifest.sha256" > "$out/unchanged-bytes.txt"
