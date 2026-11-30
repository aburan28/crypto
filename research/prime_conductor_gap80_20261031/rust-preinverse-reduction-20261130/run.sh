#!/bin/bash
set -euo pipefail
stage=${1:?poly, polycheck, qualify or panel26}
label=${2:?fresh label}
reduction=${3:-generic}
norm=${4:-batch}
producer=${5:-$label}
[[ "$producer" =~ ^[a-zA-Z0-9_-]+$ ]] || exit 2
[[ "$stage" =~ ^(poly|polycheck|qualify|panel26)$ && "$label" =~ ^[a-zA-Z0-9_-]+$ ]] || exit 2
[[ "$reduction" =~ ^(generic|preinverse)$ && "$norm" =~ ^(batch|individual)$ ]] || exit 2
repo=$(git rev-parse --show-toplevel)
cd "$repo"
study=research/prime_conductor_gap80_20261031/rust-preinverse-reduction-20261130
runs=/workspace/recovery-tools/conductor-preinverse-runs
out="$runs/$stage-$label"
bash "$study/gate.sh" "$out"
printf 'CONDUCTOR_POLY_REDUCTION=%s\nCONDUCTOR_NORM_STRATEGY=%s\n' "$reduction" "$norm" > "$out/config.txt"
export LD_LIBRARY_PATH=/workspace/recovery-tools/native/usr/lib/x86_64-linux-gnu
export CONDUCTOR_POLY_REDUCTION="$reduction" CONDUCTOR_NORM_STRATEGY="$norm"
unset CONDUCTOR_ISOGENY_PROGRESS
ulimit -v 12582912
binary=/workspace/recovery-tools/focused-preinverse-target/release/conductor-isogeny
library=/workspace/recovery-tools/libcrypto_flint_bridge_threads4.so
library_sha=094a409e5e7ad253d55e15a2ae25ac0308aef88dc2b0cad6c8e8b7edb5b71cbf
if [[ "$stage" == poly ]]; then
  cmd=(timeout --kill-after=5s 120s /workspace/recovery-tools/focused-preinverse-target/release/conductor-poly-control "$library" "$library_sha" "$out/raw")
elif [[ "$stage" == polycheck ]]; then
  previous="$runs/poly-$producer"
  printf 'producer_label=%s\n' "$producer" >> "$out/config.txt"
  test "$(cat "$previous/exit")" = 0
  test ! -s "$previous/stderr"
  export POLYNOMIAL_INPUT="$previous/raw/vectors.gpvec"
  sha256sum "$POLYNOMIAL_INPUT" >> "$out/pre-call.sha256"
  cmd=(timeout --kill-after=5s 120s /workspace/recovery-tools/native/usr/bin/gp -q -f -s 512000000 --default datadir=/workspace/recovery-tools/native/usr/share/pari "$repo/$study/check-polynomials.gp")
else
  sha256sum -c "$study/polynomial-qualified.sha256" > "$out/polynomial-prerequisite-check.txt"
  if [[ "$stage" == qualify ]]; then
    cd /workspace/recovery-tools/qualification-cwd
    cmd=(timeout --kill-after=5s 120s /workspace/recovery-tools/conductor-qualify-frozen-20261130 "$binary" "$library" "$library_sha" "$out/raw")
  else
    sha256sum -c "$study/maps-qualified.sha256" > "$out/map-prerequisite-check.txt"
    record=$(python3 tools/benchrec.py init --slug conductor-preinverse-panel-l0 --problem isogeny:preinverse-control26)
    printf '%s\n' "$record" > "$out/bench-record.txt"
    cmd=(python3 tools/benchrec.py run "$record" -- timeout --kill-after=5s 1900s bash "$study/panel26.sh" "$out")
  fi
fi
printf '%q ' "${cmd[@]}" > "$out/command.txt"
printf '\n' >> "$out/command.txt"
set +e
"${cmd[@]}" > "$out/stdout" 2> "$out/stderr"
status=$?
set -e
printf '%s\n' "$status" > "$out/exit"
date -u '+%Y-%m-%dT%H:%M:%SZ' > "$out/end-utc.txt"
test "$status" -eq 0 || { echo "Incomplete stage retained at $out" >&2; exit "$status"; }
test ! -s "$out/stderr"
if [[ "$stage" == poly ]]; then
  test -s "$out/raw/vectors.gpvec"
  rg -q '"polynomial_cases":6240' "$out/raw/summary.json"
elif [[ "$stage" == polycheck ]]; then
  rg -q '^PASS independent polynomial remainders: cases=6240' "$out/stdout"
elif [[ "$stage" == qualify ]]; then
  rg -q '"Rust_complete_map_controls":18' "$out/stdout"
  rg -q '"PARI_reference_point_inputs":470' "$out/stdout"
  rg -q '"negative_controls":8' "$out/stdout"
  mapfile -t results < <(rg -l --glob '*.json' '"status"[[:space:]]*:[[:space:]]*"complete_evaluation"' "$out/raw")
  test "${#results[@]}" = 18
  printf '%s\n' "${results[@]}" > "$out/selected-result-files.txt"
  for result in "${results[@]}"; do
    rg -q "\"reduction_strategy\"[[:space:]]*:[[:space:]]*\"$reduction\"" "$result"
    rg -q "\"strategy\"[[:space:]]*:[[:space:]]*\"$norm\"" "$result"
  done
else
  test -s "$out/panel-complete.txt"
fi
printf '0\n' > "$out/postcheck.exit"
