#!/usr/bin/env bash
set -euo pipefail

study_dir=$(cd "$(dirname "$0")" && pwd)
repo_dir=$(cd "$study_dir/../.." && pwd)
native_dir="$study_dir/native"
evidence_dir=${1:-"$study_dir/evidence-local"}
scratch_dir=$(mktemp -d /dev/shm/pplus-s5-special-resultant-replay.XXXXXX)
case "$scratch_dir" in
  /dev/shm/pplus-s5-special-resultant-replay.*) ;;
  *)
    printf 'unexpected replay scratch path: %s\n' "$scratch_dir" >&2
    exit 2
    ;;
esac
trap 'rm -rf -- "$scratch_dir"' EXIT

(
  cd "$repo_dir"
  sha256sum -c "$study_dir/SOURCE_SHA256SUMS"
)
(
  cd "$evidence_dir"
  sha256sum -c PRIMARY_SHA256SUMS
)

run_field() {
  local key=$1
  test "$(grep -c "^${key}=" "$evidence_dir/RUN.txt")" -eq 1
  sed -n "s/^${key}=//p" "$evidence_dir/RUN.txt"
}

test "$(run_field custody_mode)" = \
  "$(jq -er '.custody_mode' "$evidence_dir/custody-preflight.json")"
test "$(run_field registered)" = \
  "$(jq -er '.registered' "$evidence_dir/custody-preflight.json")"
test "$(run_field checkpoint_s3_admitted)" = \
  "$(jq -er '.checkpoint_s3_admitted' "$evidence_dir/custody-preflight.json")"
test "$(run_field custody_preflight_sha256)" = \
  "$(sha256sum "$evidence_dir/custody-preflight.json" | awk '{print $1}')"
test "$(run_field execution_commit)" = \
  "$(jq -er '.head' "$evidence_dir/custody-preflight.json")"

for transcript in candidate-g candidate-g17 verifier-g verifier-g17; do
  gzip -cd "$evidence_dir/$transcript.txt.gz" > "$scratch_dir/$transcript.txt"
  test "$(sha256sum "$scratch_dir/$transcript.txt" | awk '{print $1}')" = \
    "$(tr -d '\n' < "$evidence_dir/$transcript.uncompressed.sha256")"
  test "$(wc -c < "$scratch_dir/$transcript.txt")" = \
    "$(tr -d '\n' < "$evidence_dir/$transcript.uncompressed.bytes")"
done

export CARGO_BUILD_JOBS=1
export RAYON_NUM_THREADS=1
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export CARGO_TARGET_DIR="$scratch_dir/target"
cargo build --release --locked --offline --manifest-path "$native_dir/Cargo.toml" \
  > "$scratch_dir/build.txt" 2>&1

candidate="$scratch_dir/target/release/special-resultant-candidate"
verifier="$scratch_dir/target/release/special-resultant-verify"
analyzer="$scratch_dir/target/release/special-resultant-analyze"

replay() {
  local stdout_path=$1
  shift
  (
    ulimit -v 1048576
    timeout --foreground --signal=TERM --kill-after=10s 1200s \
      "$@" > "$stdout_path" 2> "$stdout_path.stderr"
  )
}

replay "$scratch_dir/candidate-g.replay.txt" "$candidate" --target g
cmp "$scratch_dir/candidate-g.replay.txt" "$scratch_dir/candidate-g.txt"
replay "$scratch_dir/verifier-g.replay.txt" \
  "$verifier" "$scratch_dir/candidate-g.replay.txt"
cmp "$scratch_dir/verifier-g.replay.txt" "$scratch_dir/verifier-g.txt"

replay "$scratch_dir/candidate-g17.replay.txt" "$candidate" --target g17
cmp "$scratch_dir/candidate-g17.replay.txt" "$scratch_dir/candidate-g17.txt"
replay "$scratch_dir/verifier-g17.replay.txt" \
  "$verifier" "$scratch_dir/candidate-g17.replay.txt"
cmp "$scratch_dir/verifier-g17.replay.txt" "$scratch_dir/verifier-g17.txt"

replay "$scratch_dir/analysis.replay.txt" \
  "$analyzer" \
  "$scratch_dir/candidate-g.replay.txt" "$scratch_dir/verifier-g.replay.txt" \
  "$scratch_dir/candidate-g17.replay.txt" "$scratch_dir/verifier-g17.replay.txt"
cmp "$scratch_dir/analysis.replay.txt" "$evidence_dir/analysis.txt"

printf 'schema=pplus-s5-special-resultant/replay/v1\n'
printf 'source_hashes_ok=1\n'
printf 'primary_hashes_ok=1\n'
printf 'candidate_g_byte_replay=1\n'
printf 'verifier_g_byte_replay=1\n'
printf 'candidate_g17_byte_replay=1\n'
printf 'verifier_g17_byte_replay=1\n'
printf 'analysis_byte_replay=1\n'
printf 'custody_preflight_bound=1\n'
printf 'seed_manifest=null\n'
printf 'zkp=0\n'
printf 'proof_model=public_replay\n'
