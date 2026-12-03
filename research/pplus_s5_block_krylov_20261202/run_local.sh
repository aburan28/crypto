#!/usr/bin/env bash
set -euo pipefail

study_dir=$(cd "$(dirname "$0")" && pwd)
repo_dir=$(cd "$study_dir/../.." && pwd)
native_dir="$study_dir/native"
evidence_dir=${1:-"$study_dir/evidence-local"}
target_dir=${PPLUS_S5_BLOCK_TARGET_DIR:-/dev/shm/pplus-s5-block-krylov-release}
time_binary=${PPLUS_S5_BLOCK_TIME_BINARY:-/usr/bin/time}
custody_mode=${PPLUS_S5_BLOCK_CUSTODY:-missing}
preflight_dir=$(mktemp -d /dev/shm/pplus-s5-block-krylov-preflight.XXXXXX)
case "$preflight_dir" in
  /dev/shm/pplus-s5-block-krylov-preflight.*) ;;
  *) printf 'unexpected preflight path\n' >&2; exit 2 ;;
esac
trap 'rm -rf -- "$preflight_dir"' EXIT

case "$target_dir" in
  /dev/shm/*) ;;
  *) printf 'refusing non-memory-backed target directory: %s\n' "$target_dir" >&2; exit 2 ;;
esac
test ! -e "$evidence_dir" || { printf 'refusing existing evidence directory\n' >&2; exit 2; }

write_partial_hashes() {
  (
    cd "$evidence_dir"
    find . -maxdepth 1 -type f ! -name SHA256SUMS ! -name PRIMARY_SHA256SUMS \
      ! -name PARTIAL_SHA256SUMS -printf '%P\n' | LC_ALL=C sort |
      while IFS= read -r artifact; do sha256sum "$artifact"; done > PARTIAL_SHA256SUMS
  )
}

(
  cd "$repo_dir"
  sha256sum -c "$study_dir/SOURCE_SHA256SUMS"
)
source_commit=$(jq -er '.source_tree_commit' "$study_dir/SOURCE_MANIFEST.json")
git -C "$repo_dir" merge-base --is-ancestor "$source_commit" HEAD || {
  printf 'frozen source commit is not an ancestor of HEAD\n' >&2
  exit 2
}

export CARGO_BUILD_JOBS=1 RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 CARGO_TARGET_DIR="$target_dir"
cargo build --release --locked --offline --manifest-path "$native_dir/Cargo.toml" \
  > "$preflight_dir/build.txt" 2>&1

candidate="$target_dir/release/dickson-krylov-candidate"
verifier="$target_dir/release/dickson-krylov-verify"
analyzer="$target_dir/release/dickson-krylov-analyze"
for executable in "$candidate" "$verifier" "$analyzer" "$time_binary"; do test -x "$executable"; done

test "$custody_mode" = git_only_owner_override_20261202 || {
  printf 'unsupported custody mode: %s\n' "$custody_mode" >&2
  exit 2
}
PPLUS_S5_BLOCK_CUSTODY="$custody_mode" \
PPLUS_S5_BLOCK_TARGET_DIR="$target_dir" \
PPLUS_S5_BLOCK_TIME_BINARY="$time_binary" \
  "$study_dir/git_custody_gate.sh" > "$preflight_dir/custody-preflight.json"

mkdir -p "$evidence_dir"
mv "$preflight_dir/build.txt" "$evidence_dir/build.txt"
mv "$preflight_dir/custody-preflight.json" "$evidence_dir/custody-preflight.json"

run_limited() {
  local label=$1 stdout_path=$2
  shift 2
  local time_path="$evidence_dir/$label.time.txt"
  local stderr_path="$evidence_dir/$label.stderr.txt"
  local status_path="$evidence_dir/$label.status.txt"
  local status stdout_bytes
  set +e
  (
    ulimit -v 1048576
    exec "$time_binary" -v -o "$time_path" \
      timeout --foreground --signal=TERM --kill-after=10s 1200s \
      "$@" > "$stdout_path" 2> "$stderr_path"
  )
  status=$?
  set -e
  stdout_bytes=$(wc -c < "$stdout_path")
  {
    printf 'exit_code=%s\n' "$status"
    printf 'stdout_bytes=%s\n' "$stdout_bytes"
    printf 'stdout_cap_bytes=33554432\n'
    printf 'virtual_memory_cap_kib=1048576\n'
    printf 'wall_cap_seconds=1200\n'
    if test "$stdout_bytes" -gt 33554432; then printf 'stdout_cap_exceeded=1\n'; else printf 'stdout_cap_exceeded=0\n'; fi
  } > "$status_path"
  if test "$status" -ne 0 || test "$stdout_bytes" -gt 33554432; then
    write_partial_hashes
    return 125
  fi
}

run_limited candidate-g "$evidence_dir/candidate-g.txt" "$candidate" --target g
run_limited verifier-g "$evidence_dir/verifier-g.txt" "$verifier" --target g
run_limited candidate-g17 "$evidence_dir/candidate-g17.txt" "$candidate" --target g17
run_limited verifier-g17 "$evidence_dir/verifier-g17.txt" "$verifier" --target g17
run_limited analyzer "$evidence_dir/analysis.txt" "$analyzer" \
  "$evidence_dir/candidate-g.txt" "$evidence_dir/verifier-g.txt" \
  "$evidence_dir/candidate-g17.txt" "$evidence_dir/verifier-g17.txt"

sed '0,/q_digest=/{s/q_digest=./q_digest=f/}' "$evidence_dir/candidate-g.txt" \
  > "$preflight_dir/candidate-g-corrupt.txt"
set +e
"$analyzer" "$preflight_dir/candidate-g-corrupt.txt" "$evidence_dir/verifier-g.txt" \
  "$evidence_dir/candidate-g17.txt" "$evidence_dir/verifier-g17.txt" \
  > "$evidence_dir/corruption.stdout.txt" 2> "$evidence_dir/corruption.stderr.txt"
corruption_status=$?
set -e
printf 'exit_code=%s\nexpected_nonzero=1\n' "$corruption_status" > "$evidence_dir/corruption.status.txt"
test "$corruption_status" -ne 0 || { write_partial_hashes; exit 1; }

for transcript in candidate-g candidate-g17 verifier-g verifier-g17; do
  sha256sum "$evidence_dir/$transcript.txt" | awk '{print $1}' > "$evidence_dir/$transcript.uncompressed.sha256"
  wc -c < "$evidence_dir/$transcript.txt" > "$evidence_dir/$transcript.uncompressed.bytes"
  gzip -n "$evidence_dir/$transcript.txt"
done

{
  printf 'schema=pplus-s5-block-krylov/run/v1\n'
  printf 'backend=local\n'
  printf 'custody_mode=%s\n' "$custody_mode"
  printf 'registered=false\ncheckpoint_s3_admitted=false\n'
  printf 'custody_preflight_sha256=%s\n' "$(sha256sum "$evidence_dir/custody-preflight.json" | awk '{print $1}')"
  printf 'execution_commit=%s\n' "$(git -C "$repo_dir" rev-parse HEAD)"
  printf 'frozen_source_commit=%s\n' "$source_commit"
  printf 'rustc=%s\ncargo=%s\nkernel=%s\n' "$(rustc --version)" "$(cargo --version)" "$(uname -srmo)"
  printf 'candidate_binary_sha256=%s\n' "$(sha256sum "$candidate" | awk '{print $1}')"
  printf 'verifier_binary_sha256=%s\n' "$(sha256sum "$verifier" | awk '{print $1}')"
  printf 'analyzer_binary_sha256=%s\n' "$(sha256sum "$analyzer" | awk '{print $1}')"
  printf 'seed_manifest=null\nzkp=0\nproof_model=public_replay\n'
  printf 'cross_target_amortization=0\nroot_grid_materialized=0\n'
  printf 'pair_tensor_materialized=0\noperator_dense_materialized=0\ns3_oracle=0\n'
  printf 'process_order=candidate-g,verifier-g,candidate-g17,verifier-g17,analyzer\n'
} > "$evidence_dir/RUN.txt"

(
  cd "$evidence_dir"
  find . -maxdepth 1 -type f ! -name SHA256SUMS ! -name PRIMARY_SHA256SUMS \
    ! -name PARTIAL_SHA256SUMS ! -name REPLAY.txt -printf '%P\n' | LC_ALL=C sort |
    while IFS= read -r artifact; do sha256sum "$artifact"; done > PRIMARY_SHA256SUMS
)

if ! "$study_dir/verify_evidence.sh" "$evidence_dir" > "$evidence_dir/REPLAY.txt.tmp" 2>&1; then
  mv "$evidence_dir/REPLAY.txt.tmp" "$evidence_dir/REPLAY.txt"
  write_partial_hashes
  exit 1
fi
mv "$evidence_dir/REPLAY.txt.tmp" "$evidence_dir/REPLAY.txt"
(
  cd "$evidence_dir"
  find . -maxdepth 1 -type f ! -name SHA256SUMS ! -name PARTIAL_SHA256SUMS \
    -printf '%P\n' | LC_ALL=C sort |
    while IFS= read -r artifact; do sha256sum "$artifact"; done > SHA256SUMS
)
printf 'local evidence and deterministic replay written to %s\n' "$evidence_dir"
