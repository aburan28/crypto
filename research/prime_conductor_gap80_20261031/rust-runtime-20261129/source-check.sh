#!/bin/bash
# Thin orchestration only. Receipt serialization is Rust; verification is PARI.
set -euo pipefail
label=${1:?usage: source-check.sh fresh-label}
[[ "$label" =~ ^[a-zA-Z0-9_-]+$ ]] || { echo 'invalid fresh label' >&2; exit 2; }
repo=$(git rev-parse --show-toplevel)
cd "$repo"
runtime=research/prime_conductor_gap80_20261031/rust-runtime-20261129
candidate=research/prime_conductor_gap80_20261031/rust-cm40-20261129
out="$repo/$runtime/attempts/$label"
test ! -e "$out" || { echo 'fresh output required' >&2; exit 2; }

# Never checkpoint the unrelated lane's tracked root resume as this experiment.
if ! rg -q '^# Rust local-run recovery$' .resume/RESUME.md; then
  echo "Root resume is not this task. Preserve it and populate it from $candidate/README.md before checkpointing." >&2
  exit 2
fi
bash scripts/checkpoint.sh gate
sha256sum -c "$runtime/source-check-executables.sha256"
sha256sum -c "$runtime/pari-data.sha256"

mkdir -p "$runtime/attempts"
/workspace/recovery-tools/receipt-release-target/release/prepare-candidate-audit "$out"
sha256sum "$candidate/candidate.json" "$candidate/main.txt" "$candidate/check-candidate.gp" \
  "$runtime/source-check-executables.sha256" "$runtime/pari-data.sha256" \
  "$runtime/source-check.sh" "$out/candidate-audit.gpvec" > "$out/pre-call.sha256"
export CANDIDATE_AUDIT_INPUT="$out/candidate-audit.gpvec"
export CANDIDATE_OUT="$out"
ulimit -v 12582912
set +e
timeout --kill-after=5s 120s /workspace/recovery-tools/native/usr/bin/gp \
  -q -f -s 512000000 \
  --default datadir=/workspace/recovery-tools/native/usr/share/pari \
  "$candidate/check-candidate.gp" > "$out/stdout" 2> "$out/stderr"
status=$?
set -e
printf '%s\n' "$status" > "$out/exit"
if [ "$status" -ne 0 ]; then
  echo "Independent check did not complete; retained $out" >&2
  exit "$status"
fi
if [ -s "$out/stderr" ] || ! rg -q '^PASS recovered source/' "$out/stdout" \
  || [ ! -s "$out/source-certificate.gpvec" ] || [ ! -s "$out/probe.txt" ]; then
  echo "Independent check receipt incomplete; retained $out" >&2
  exit 2
fi
sha256sum "$out/source-certificate.gpvec" "$out/probe.txt" "$out/stdout" \
  "$out/stderr" "$out/exit" > "$out/post-call.sha256"
bash scripts/checkpoint.sh push
echo "Independent source check completed; no quotient or ECDLP run is implied: $out"
