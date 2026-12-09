#!/bin/bash
# Thin build/run orchestration. User-selected local backend, fixed limits.
set -euo pipefail
cd "$(dirname "$0")"
test "$#" -eq 1 -o "$#" -eq 2
validation_mode=${2:-full}
test "$validation_mode" = full -o "$validation_mode" = syntax-only
test ! -e "$1"
for prior in graph-v1 anchors-expanded-v1 ramification-v1 shifted-six-v2 canonical-six-v1 exceptional-conic-six-v1 three-trace-six-v1 ramification-poles-v1 ramification-mixed-pole-v1; do
    test "$(cat "evidence/$prior/exit-code.txt")" = 0
done
mkdir -p "$(dirname "$1")"
mkdir "$1"
out=$(cd "$1" && pwd)
cpu=$(awk '/^Cpus_allowed_list:/ {split($2,a,/[-,]/);print a[1];exit}' /proc/self/status)
TIMEFORMAT='{"wall_seconds":%R,"user_seconds":%U,"system_seconds":%S}'
native() {
    local name=$1 limit=$2
    shift 2
    mkdir "$out/calls/$name"
    printf '%s\0' "$@" > "$out/calls/$name/argv.nul"
    set +e
    (ulimit -v 1048576; { time timeout --kill-after=3 "$limit" taskset -c "$cpu" "$@" > "$out/calls/$name/stdout.json" 2> "$out/calls/$name/stderr.txt"; } 2> "$out/calls/$name/cost.json")
    local code=$?
    set -e
    printf '%s\n' "$code" > "$out/calls/$name/exit-code.txt"
    test "$code" -eq 0
}
work() {
    mkdir "$out/source" "$out/input" "$out/bin" "$out/calls"
    cp theta-six.cpp theta-support.hpp ramification-pole-engine.hpp ramification-arithmetic.hpp ramification-support.hpp THETA_SIX_PROTOCOL.md run-theta-six.sh "$out/source/"
    cmp evidence/graph-v1/source/typed_json.hpp evidence/norms-v2/source/typed_json.hpp
    cmp evidence/graph-v1/source/rank_roots.hpp evidence/norms-v2/source/rank_roots.hpp
    cp evidence/graph-v1/source/*.hpp "$out/source/"
    cp evidence/norms-v2/source/{norms.cpp,norm_support.hpp,norm_arithmetic.hpp} "$out/source/"
    cp evidence/fibre-conics-v2/source/conics.cpp "$out/source/original_conics.cpp"
    sed '/^int main(/,$d' "$out/source/original_conics.cpp" > "$out/source/conic_arithmetic.hpp"
    cp evidence/graph-v1/input/{quartic.json,backmap.json,baseline.json,tangents.json,lifted-scan.json} "$out/input/"
    cp evidence/anchors-expanded-v1/calls/scan/stdout.json "$out/input/expanded.json"
    cp evidence/ramification-v1/calls/full/stdout.json "$out/input/ramification.json"
    cp evidence/shifted-six-v2/calls/full/stdout.json "$out/input/shifted-six.json"
    cp evidence/canonical-six-v1/calls/full/stdout.json "$out/input/canonical.json"
    cp evidence/exceptional-conic-six-v1/calls/full/stdout.json "$out/input/double-kappa.json"
    cp evidence/three-trace-six-v1/calls/full/stdout.json "$out/input/triple-kappa.json"
    for family in 0 1 2; do
        cp "evidence/ramification-poles-v1/calls/family-$family/stdout.json" "$out/input/prior-family-$family.json"
    done
    cp evidence/ramification-mixed-pole-v1/calls/family-3/stdout.json "$out/input/prior-family-3.json"
    git rev-parse HEAD > "$out/source-commit.txt"
    printf 'cpu=%s\nvirtual_memory_kib=1048576\nbuild_timeout_seconds=300\nworker_timeout_seconds=600\n' "$cpu" > "$out/resource-envelope.txt"
    c++ --version > "$out/compiler-version.txt"
    find "$out/source" "$out/input" -type f -print0 | sort -z | xargs -0 sha256sum > "$out/pre-build-manifest.sha256"
    if test "$validation_mode" = syntax-only; then
        native syntax 300 c++ -std=c++17 -Wall -Wextra -Werror -pedantic -fsyntax-only -I "$out/source" "$out/source/theta-six.cpp"
        sha256sum -c "$out/pre-build-manifest.sha256" > "$out/unchanged-subjects.txt"
        printf 'syntax-only; no binary linked and no arithmetic worker executed\n' > "$out/validation-scope.txt"
        return 0
    fi
    native build 300 c++ -std=c++17 -O2 -Wall -Wextra -Werror -pedantic -I "$out/source" "$out/source/theta-six.cpp" -lcrypto -lgmpxx -lgmp -o "$out/bin/theta-six"
    chmod 0555 "$out/bin/theta-six"
    sha256sum "$out/bin/theta-six" > "$out/binary-manifest.sha256"
    find "$out/source" "$out/input" -type f -print0 | sort -z | xargs -0 sha256sum > "$out/pre-call-manifest.sha256"
    local -a arguments=("$out/input/quartic.json" "$out/input/backmap.json" "$out/input/baseline.json" "$out/input/tangents.json" "$out/input/lifted-scan.json" "$out/input/expanded.json" "$out/input/ramification.json" "$out/input/shifted-six.json" "$out/input/canonical.json" "$out/input/double-kappa.json" "$out/input/triple-kappa.json" "$out/input/prior-family-0.json" "$out/input/prior-family-1.json" "$out/input/prior-family-2.json" "$out/input/prior-family-3.json")
    native plan 600 "$out/bin/theta-six" "${arguments[@]}" plan
    native full 600 "$out/bin/theta-six" "${arguments[@]}" full
    sha256sum "$out"/calls/*/stdout.json > "$out/result-manifest.sha256"
    find "$out/source" "$out/input" -type f -print0 | sort -z | xargs -0 sha256sum > "$out/post-call-manifest.sha256"
    sha256sum -c "$out/pre-build-manifest.sha256" > "$out/unchanged-subjects.txt"
    sha256sum -c "$out/pre-call-manifest.sha256" > "$out/unchanged-pre-call.txt"
    sha256sum -c "$out/binary-manifest.sha256" > "$out/unchanged-binary.txt"
}
set +e
{ time (set -e; work); } > "$out/stdout.txt" 2> "$out/wrapper-stderr-and-cost.txt"
code=$?
set -e
printf '%s\n' "$code" > "$out/exit-code.txt"
exit "$code"
