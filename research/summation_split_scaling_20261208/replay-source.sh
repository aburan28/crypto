#!/usr/bin/env bash
# Recheck the frozen S4 study from a checkout with rustc and GNU coreutils.
set -euo pipefail
if [[ $# != 1 || $1 != /* ]]; then
    echo "usage: $0 NEW_ABSOLUTE_OUTPUT_DIRECTORY" >&2
    exit 2
fi
out=$1
mkdir -- "$out"
cd "$(dirname "$0")/../.."
study=research/summation_split_scaling_20261208
rustc --version --verbose > "$out/rust-version.txt"
sha256sum --check --strict "$study/replay-inputs.sha256" > "$out/input-check.txt"
sha256sum --check --strict "$study/source-scaled.sha256" > "$out/source-check.txt"
sha256sum src/cryptanalysis/{f4_fp,groebner_f4,challenge_ladder}.rs src/gcd/int.rs \
    src/prime_hyperelliptic/ops.rs "$study"/{extract_helpers.rs,check_counts.rs,replay-source.sh} > "$out/sources.sha256"

flags=(--edition=2021 -C opt-level=2 -C overflow-checks=yes)
rustc "${flags[@]}" "$study/extract_helpers.rs" -o "$out/extract"
"$out/extract" > "$out/helpers.rs"
# Pin the actual definitions, independent of unrelated edits in the parent files.
(cd "$out" && sha256sum --check --strict - > helper-check.txt) <<'HASH'
9786e0352dd1c041a5fd25384d85fb2c6e68f14f6965a4c937998ed11d7d1949  helpers.rs
HASH
rustc "${flags[@]}" --crate-type rlib --crate-name crypto_lib "$out/helpers.rs" \
    -o "$out/libcrypto_lib.rlib"
rustc "${flags[@]}" "$study/instrument.rs" -o "$out/instrument"
rustc "${flags[@]}" "$study/check_counts.rs" -o "$out/check_counts"
"$out/instrument" "$out/instrumented"
flags+=(--extern "crypto_lib=$out/libcrypto_lib.rlib")
rustc "${flags[@]}" examples/split_domain_scaling_check.rs -o "$out/replay"
rustc "${flags[@]}" -A dead_code "$study/algebraic.rs" -o "$out/algebraic"
SPLIT_COUNT_DIR="$out/instrumented" rustc "${flags[@]}" "$study/count.rs" -o "$out/count"
(cd "$out" && sha256sum helpers.rs libcrypto_lib.rlib instrumented/*.rs extract instrument \
    replay algebraic count check_counts > build.sha256)

run_case() {
    local label=$1 status=0
    shift
    local output="$out/$label.csv"
    if [[ $label == accounting ]]; then output="$out/accounting.txt"; fi
    (ulimit -v 524288 && RAYON_NUM_THREADS=1 nice -n 19 timeout 120s "$@") \
        > "$output" 2> "$out/$label.log" || status=$?
    printf '%s\n' "$status" > "$out/$label.status"
    if [[ $label == mutation ]]; then
        [[ $status == 101 ]] && grep -q 'Buchberger criterion' "$out/$label.log" || {
            echo "Mutation did not fail the Buchberger check as expected" >&2
            exit 1
        }
    else
        if (( status != 0 )); then
            cat "$out/$label.log" >&2
            exit "$status"
        fi
        if [[ $label == accounting ]]; then
            cat "$output"
        else
            cmp "$study/results/$label.csv" "$output"
        fi
    fi
    printf '%s check passed (exit %s)\n' "$label" "$status"
}

unset SUMMATION_SCALE_MUTATE
run_case replay "$out/replay"
run_case algebraic "$out/algebraic"
run_case mutation env SUMMATION_SCALE_MUTATE=1 "$out/algebraic"
run_case count "$out/count"
run_case accounting "$out/check_counts" "$out/count.csv"
(cd "$out" && sha256sum replay.csv algebraic.csv count.csv accounting.txt mutation.log *.status > results.sha256)
