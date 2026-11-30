#!/bin/bash
# Serial native map / independent PARI stages after a verified complete main.
set -euo pipefail
stage=${1:?probe-map, probe-check, dual-map or dual-check}
label=${2:?fresh label}
[[ "$label" =~ ^[a-zA-Z0-9_-]+$ ]] || exit 2
[[ "$stage" == probe-map || "$stage" == probe-check || "$stage" == dual-map || "$stage" == dual-check ]] || exit 2
repo=$(git rev-parse --show-toplevel)
cd "$repo"
study=research/prime_conductor_gap80_20261031
local_study="$study/rust-local-20261130"
runs=/workspace/recovery-tools/conductor-local-runs
out="$runs/$stage-$label"
bash "$local_study/git-custody.sh" "$out" inverse
sha256sum -c "$local_study/main-verified.sha256" > "$out/main-verified-check.txt"
sha256sum "$local_study/endpoint-run.sh" "$local_study/check-probe40.gp" "$local_study/check-dual40.gp" >> "$out/pre-call.sha256"
export LD_LIBRARY_PATH=/workspace/recovery-tools/native/usr/lib/x86_64-linux-gnu
unset CONDUCTOR_ISOGENY_PROGRESS
ulimit -v 12582912
if [[ "$stage" == probe-map || "$stage" == dual-map ]]; then
  scale=1
  input="$runs/source-a/raw/probe.txt"
  if [[ "$stage" == dual-map ]]; then
    sha256sum -c "$local_study/dual-prerequisites.sha256" > "$out/dual-prerequisites-check.txt"
    scale=2
    input="$runs/probe-check-$label/raw/dual-input.txt"
  fi
  sha256sum "$input" >> "$out/pre-call.sha256"
  export CONDUCTOR_ISOGENY_PROGRESS="$out/progress.jsonl"
  cmd=(timeout --kill-after=5s 1800s /workspace/recovery-tools/focused-inverse-target/release/conductor-isogeny isogeny-evaluate --input "$input" --out "$out/result.json" --native-library /workspace/recovery-tools/libcrypto_flint_bridge_threads4.so --native-sha256 094a409e5e7ad253d55e15a2ae25ac0308aef88dc2b0cad6c8e8b7edb5b71cbf --twist-scale "$scale" --max-window 1000000 --block 1000000 --projective-batch 64)
else
  previous="$runs/probe-map-$label"
  checker="$local_study/check-probe40.gp"
  if [[ "$stage" == dual-check ]]; then
    previous="$runs/dual-map-$label"
    checker="$local_study/check-dual40.gp"
  fi
  test "$(cat "$previous/exit")" = 0
  test ! -s "$previous/stderr"
  mkdir "$out/raw"
  cp "$runs/source-a/raw/candidate-audit.gpvec" "$out/raw/candidate-audit.gpvec"
  /workspace/recovery-tools/receipt-release-target/release/prepare-map-audit "$out/raw" "$previous/result.json" > "$out/prepare.stdout" 2> "$out/prepare.stderr"
  export MAIN_AUDIT_INPUT="$runs/verify-main-a/raw/main-audit.gpvec"
  export SOURCE_CERTIFICATE="$runs/source-a/raw/source-certificate.gpvec"
  export PROBE_AUDIT_INPUT="$out/raw/main-audit.gpvec" PROBE_OUT="$out/raw"
  export DUAL_AUDIT_INPUT="$out/raw/main-audit.gpvec" DUAL_OUT="$out/raw"
  sha256sum "$previous/result.json" "$MAIN_AUDIT_INPUT" "$SOURCE_CERTIFICATE" "$out/raw/main-audit.gpvec" >> "$out/pre-call.sha256"
  cmd=(timeout --kill-after=5s 120s /workspace/recovery-tools/native/usr/bin/gp -q -f -s 512000000 --default datadir=/workspace/recovery-tools/native/usr/share/pari "$repo/$checker")
fi
printf '%q ' "${cmd[@]}" > "$out/command.txt"
printf '\n' >> "$out/command.txt"
pwd > "$out/cwd.txt"
set +e
"${cmd[@]}" > "$out/stdout" 2> "$out/stderr"
status=$?
set -e
printf '%s\n' "$status" > "$out/exit"
date -u '+%Y-%m-%dT%H:%M:%SZ' > "$out/end-utc.txt"
test "$status" -eq 0 || { echo "Incomplete stage preserved at $out" >&2; exit "$status"; }
test ! -s "$out/stderr"
if [[ "$stage" == probe-map || "$stage" == dual-map ]]; then
  test -s "$out/result.json"
  tail -n 1 "$out/progress.jsonl" | rg -q '"phase":"map-complete"'
elif [[ "$stage" == probe-check ]]; then
  rg -q '^PASS exact auxiliary quotient' "$out/stdout"
  test -s "$out/raw/dual-input.txt"
  test -s "$out/raw/probe-certificate.gpvec"
else
  rg -q '^PASS three normalized dual compositions' "$out/stdout"
  test -s "$out/raw/dual-certificate.gpvec"
fi
echo "Stage completed at declared scope: $out"
