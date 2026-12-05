#!/bin/bash
# Frozen actual-map protocol, following successful native/source/control stages.
set -euo pipefail
stage=${1:?main, probe, dual, check-main, check-probe or check-dual}
label=${2:?fresh label}
[[ "$stage" =~ ^(main|probe|dual|check-main|check-probe|check-dual)$ && "$label" =~ ^[a-zA-Z0-9_-]+$ ]] || exit 2
repo=$(git rev-parse --show-toplevel)
cd "$repo"
study=research/prime_conductor_gap80_20261031
local_study="$study/rust-candidate44-20261130"
runs=/workspace/recovery-tools/conductor44-runs
out="$runs/$stage-$label"
bash "$local_study/gate.sh" "$out"
sha256sum -c "$local_study/prerequisites.sha256" > "$out/qualification-check.txt"
sha256sum -c "$local_study/source-verified.sha256" > "$out/source-prerequisite-check.txt"
export LD_LIBRARY_PATH=/workspace/recovery-tools/native/usr/lib/x86_64-linux-gnu
export CONDUCTOR_NORM_STRATEGY=batch CONDUCTOR_POLY_REDUCTION=preinverse
ulimit -v 12582912
printf '%s\n' "$$" > "$out/supervisor.pid"
if [[ "$stage" == check-* ]]; then
  map=${stage#check-}
  test "$(cat "$runs/$map-$label/exit")" = 0
  test ! -s "$runs/$map-$label/stderr"
  mkdir "$out/raw"
  cp "$runs/generate-a/raw/candidate-audit.gpvec" "$out/raw/"
  result="$runs/$map-$label/result.json"
  /workspace/recovery-tools/receipt-release-target/release/prepare-map-audit "$out/raw" "$result" > "$out/prepare.stdout" 2> "$out/prepare.stderr"
  test ! -s "$out/prepare.stderr"
  export MAP_AUDIT_INPUT="$out/raw/main-audit.gpvec"
  if [[ "$map" == probe ]]; then
    export MAIN_AUDIT_INPUT="$runs/check-main-$label/raw/main-audit.gpvec"
    export PROBE_AUDIT_INPUT="$MAP_AUDIT_INPUT"
    export SOURCE_CERTIFICATE="$runs/verify-a/raw/source-certificate.gpvec" PROBE_OUT="$out/raw"
    sha256sum -c "$local_study/main-success.sha256" > "$out/main-prerequisite-check.txt"
    sha256sum "$MAIN_AUDIT_INPUT" "$SOURCE_CERTIFICATE" >> "$out/pre-call.sha256"
  elif [[ "$map" == dual ]]; then
    export MAIN_AUDIT_INPUT="$runs/check-main-$label/raw/main-audit.gpvec"
    export DUAL_AUDIT_INPUT="$MAP_AUDIT_INPUT" DUAL_OUT="$out/raw"
    sha256sum -c "$local_study/probe-success.sha256" > "$out/probe-prerequisite-check.txt"
    sha256sum "$MAIN_AUDIT_INPUT" >> "$out/pre-call.sha256"
  fi
  sha256sum "$result" "$MAP_AUDIT_INPUT" >> "$out/pre-call.sha256"
  cmd=(timeout --kill-after=5s 120s /workspace/recovery-tools/native/usr/bin/gp -q -f -s 512000000 --default datadir=/workspace/recovery-tools/native/usr/share/pari "$repo/$local_study/check-$map.gp")
else
  input="$runs/generate-a/raw/main.txt"
  scale=2
  if [[ "$stage" == probe ]]; then
    sha256sum -c "$local_study/main-success.sha256" > "$out/main-prerequisite-check.txt"
    input="$runs/verify-a/raw/probe.txt"
    scale=1
  elif [[ "$stage" == dual ]]; then
    sha256sum -c "$local_study/probe-success.sha256" > "$out/probe-prerequisite-check.txt"
    input="$runs/check-probe-$label/raw/dual-input.txt"
  fi
  sha256sum "$input" >> "$out/pre-call.sha256"
  export CONDUCTOR_ISOGENY_PROGRESS="$out/progress.jsonl"
  cmd=(timeout --kill-after=5s 3600s /workspace/recovery-tools/focused-preinverse-target/release/conductor-isogeny isogeny-evaluate --input "$input" --out "$out/result.json" --native-library /workspace/recovery-tools/libcrypto_flint_bridge_threads4.so --native-sha256 094a409e5e7ad253d55e15a2ae25ac0308aef88dc2b0cad6c8e8b7edb5b71cbf --twist-scale "$scale" --max-window 2200000 --block 2200000 --projective-batch 64)
fi
if [[ "$stage" != check-* ]]; then
  record=$(python3 tools/benchrec.py init --slug "conductor44-$stage-$label-l0" --problem "conductor44:$stage-construction")
  printf '%s\n' "$record" > "$out/bench-record.txt"
  cmd=(python3 tools/benchrec.py run "$record" -- "${cmd[@]}")
fi
printf '%q ' "${cmd[@]}" > "$out/command.txt"
printf '\n' >> "$out/command.txt"
TIMEFORMAT=$'real_s=%R\nuser_s=%U\nsys_s=%S'
set +e
{ time "${cmd[@]}" > "$out/stdout" 2> "$out/stderr"; } 2> "$out/process-time.txt"
status=$?
set -e
printf '%s\n' "$status" > "$out/exit"
date -u '+%Y-%m-%dT%H:%M:%SZ' > "$out/end-utc.txt"
test "$status" -eq 0 || { echo "Incomplete stage retained at $out" >&2; exit "$status"; }
test ! -s "$out/stderr"
if [[ "$stage" == check-* ]]; then
  rg -q '^PASS ' "$out/stdout"
else
  test -s "$out/result.json"
  rg -q '"name":"rust_prepared_flint_preinverse_reduction_v4"' "$out/result.json"
  rg -q '"reduction_strategy":"preinverse"' "$out/result.json"
  rg -q '"strategy":"batch"' "$out/result.json"
  tail -n 1 "$out/progress.jsonl" | rg -q '"phase":"map-complete"'
fi
