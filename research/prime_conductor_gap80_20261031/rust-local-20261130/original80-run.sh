#!/bin/bash
set -euo pipefail
stage=${1:?source or map}
[[ "$stage" == source || "$stage" == map ]] || exit 2
repo=$(git rev-parse --show-toplevel)
cd "$repo"
study=research/prime_conductor_gap80_20261031
local_study="$study/rust-local-20261130"
out="/workspace/recovery-tools/conductor-local-runs/original80-$stage-a"
bash "$local_study/git-custody.sh" "$out" inverse
sha256sum -c "$local_study/original80-inputs.sha256" > "$out/original-input-check.txt"
export LD_LIBRARY_PATH=/workspace/recovery-tools/native/usr/lib/x86_64-linux-gnu
export ORIGINAL80_INPUT="$repo/$study/local-20261119/target80-33points.txt"
export ORIGINAL80_SOURCE="$repo/$study/wide-harness-20261118/inputs/target80-source.txt"
export ORIGINAL80_OUT="$out"
ulimit -v 12582912
if [[ "$stage" == source ]]; then
  cmd=(timeout --kill-after=5s 120s /workspace/recovery-tools/native/usr/bin/gp -q -f -s 512000000 --default datadir=/workspace/recovery-tools/native/usr/share/pari "$repo/$local_study/check-original80.gp")
else
  previous=/workspace/recovery-tools/conductor-local-runs/original80-source-a
  test "$(cat "$previous/exit")" = 0
  test ! -s "$previous/stderr"
  rg -q '^PASS original signed80-bit input' "$previous/stdout"
  sha256sum "$previous/stdout" "$previous/source80-certificate.gpvec" >> "$out/pre-call.sha256"
  export CONDUCTOR_ISOGENY_PROGRESS="$out/progress.jsonl"
  cmd=(timeout --kill-after=5s 60s /workspace/recovery-tools/focused-inverse-target/release/conductor-isogeny isogeny-evaluate --input "$ORIGINAL80_INPUT" --out "$out/result.json" --native-library /workspace/recovery-tools/libcrypto_flint_bridge_threads4.so --native-sha256 094a409e5e7ad253d55e15a2ae25ac0308aef88dc2b0cad6c8e8b7edb5b71cbf --twist-scale 1 --max-window 500000000000 --block 64 --projective-batch 64)
fi
sha256sum "$local_study/original80-run.sh" "$local_study/check-original80.gp" >> "$out/pre-call.sha256"
printf '%q ' "${cmd[@]}" > "$out/command.txt"
printf '\n' >> "$out/command.txt"
set +e
"${cmd[@]}" > "$out/stdout" 2> "$out/stderr"
status=$?
set -e
printf '%s\n' "$status" > "$out/exit"
date -u '+%Y-%m-%dT%H:%M:%SZ' > "$out/end-utc.txt"
test "$status" -eq 0 || { echo "Incomplete stage preserved at $out" >&2; exit "$status"; }
test ! -s "$out/stderr"
if [[ "$stage" == source ]]; then
  rg -q '^PASS original signed80-bit input' "$out/stdout"
else
  test -s "$out/result.json"
  tail -n 1 "$out/progress.jsonl" | rg -q '"phase":"map-complete"'
fi
