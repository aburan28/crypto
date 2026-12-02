#!/usr/bin/env bash
set -euo pipefail

study_dir=$(cd "$(dirname "$0")" && pwd)
repo_dir=$(cd "$study_dir/../.." && pwd)
native_dir="$study_dir/native"
evidence_dir=${1:-"$study_dir/evidence-local"}
target_dir=${PPLUS_S5_TARGET_DIR:-/dev/shm/pplus-s5-special-resultant-release}

case "$target_dir" in
  /dev/shm/*) ;;
  *)
    printf 'refusing non-memory-backed target directory: %s\n' "$target_dir" >&2
    exit 2
    ;;
esac

if test -e "$evidence_dir"; then
  printf 'refusing existing evidence directory: %s\n' "$evidence_dir" >&2
  exit 2
fi
mkdir -p "$evidence_dir"

write_partial_hashes() {
  (
    cd "$evidence_dir"
    find . -maxdepth 1 -type f \
      ! -name SHA256SUMS \
      ! -name PRIMARY_SHA256SUMS \
      ! -name PARTIAL_SHA256SUMS \
      -printf '%P\n' \
      | LC_ALL=C sort \
      | while IFS= read -r artifact; do
          sha256sum "$artifact"
        done > PARTIAL_SHA256SUMS
  )
}

(
  cd "$repo_dir"
  sha256sum -c "$study_dir/SOURCE_SHA256SUMS"
)

frozen_source_commit=$(sed -n 's/^[[:space:]]*"source_tree_commit": "\([0-9a-f]*\)",$/\1/p' \
  "$study_dir/SOURCE_MANIFEST.json")
if test -z "$frozen_source_commit" \
  || ! git -C "$repo_dir" merge-base --is-ancestor "$frozen_source_commit" HEAD; then
  printf 'frozen source commit is missing or not an ancestor of HEAD\n' >&2
  exit 2
fi

export CARGO_BUILD_JOBS=1
export RAYON_NUM_THREADS=1
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export CARGO_TARGET_DIR="$target_dir"

if ! cargo build --release --locked --offline --manifest-path "$native_dir/Cargo.toml" \
  > "$evidence_dir/build.txt" 2>&1; then
  write_partial_hashes
  exit 1
fi

candidate="$target_dir/release/special-resultant-candidate"
verifier="$target_dir/release/special-resultant-verify"
analyzer="$target_dir/release/special-resultant-analyze"
for executable in "$candidate" "$verifier" "$analyzer"; do
  test -x "$executable"
done

run_limited() {
  local label=$1
  local stdout_path=$2
  shift 2
  local time_path="$evidence_dir/$label.time.txt"
  local stderr_path="$evidence_dir/$label.stderr.txt"
  local status_path="$evidence_dir/$label.status.txt"
  local status
  local stdout_bytes

  set +e
  (
    ulimit -v 1048576
    exec /usr/bin/time -v -o "$time_path" \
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
  } > "$status_path"
  if test "$stdout_bytes" -gt 33554432; then
    printf 'stdout_cap_exceeded=1\n' >> "$status_path"
    write_partial_hashes
    return 125
  fi
  printf 'stdout_cap_exceeded=0\n' >> "$status_path"
  if test "$status" -ne 0; then
    write_partial_hashes
    return "$status"
  fi
}

run_limited candidate-g "$evidence_dir/candidate-g.txt" \
  "$candidate" --target g
run_limited verifier-g "$evidence_dir/verifier-g.txt" \
  "$verifier" "$evidence_dir/candidate-g.txt"
run_limited candidate-g17 "$evidence_dir/candidate-g17.txt" \
  "$candidate" --target g17
run_limited verifier-g17 "$evidence_dir/verifier-g17.txt" \
  "$verifier" "$evidence_dir/candidate-g17.txt"
run_limited analyzer "$evidence_dir/analysis.txt" \
  "$analyzer" \
  "$evidence_dir/candidate-g.txt" "$evidence_dir/verifier-g.txt" \
  "$evidence_dir/candidate-g17.txt" "$evidence_dir/verifier-g17.txt"

for transcript in candidate-g candidate-g17 verifier-g verifier-g17; do
  sha256sum "$evidence_dir/$transcript.txt" | awk '{print $1}' \
    > "$evidence_dir/$transcript.uncompressed.sha256"
  wc -c < "$evidence_dir/$transcript.txt" \
    > "$evidence_dir/$transcript.uncompressed.bytes"
  gzip -n "$evidence_dir/$transcript.txt"
done

{
  printf 'schema=pplus-s5-special-resultant/run/v1\n'
  printf 'backend=local\n'
  printf 'execution_commit=%s\n' "$(git -C "$repo_dir" rev-parse HEAD)"
  printf 'frozen_source_commit=%s\n' "$frozen_source_commit"
  printf 'rustc=%s\n' "$(rustc --version)"
  printf 'cargo=%s\n' "$(cargo --version)"
  printf 'kernel=%s\n' "$(uname -srmo)"
  printf 'candidate_binary_sha256=%s\n' "$(sha256sum "$candidate" | awk '{print $1}')"
  printf 'verifier_binary_sha256=%s\n' "$(sha256sum "$verifier" | awk '{print $1}')"
  printf 'analyzer_binary_sha256=%s\n' "$(sha256sum "$analyzer" | awk '{print $1}')"
  printf 'seed_manifest=null\n'
  printf 'zkp=0\n'
  printf 'proof_model=public_replay\n'
  printf 'cross_target_amortization=0\n'
  printf 'root_grid_materialized=0\n'
  printf 'pair_tensor_materialized=0\n'
  printf 's3_oracle=0\n'
  printf 'process_order=candidate-g,verifier-g,candidate-g17,verifier-g17,analyzer\n'
} > "$evidence_dir/RUN.txt"

(
  cd "$evidence_dir"
  find . -maxdepth 1 -type f \
    ! -name SHA256SUMS \
    ! -name PRIMARY_SHA256SUMS \
    ! -name PARTIAL_SHA256SUMS \
    ! -name REPLAY.txt \
    -printf '%P\n' \
    | LC_ALL=C sort \
    | while IFS= read -r artifact; do
        sha256sum "$artifact"
      done > PRIMARY_SHA256SUMS
)

if ! "$study_dir/verify_evidence.sh" "$evidence_dir" \
  > "$evidence_dir/REPLAY.txt.tmp" 2>&1; then
  mv "$evidence_dir/REPLAY.txt.tmp" "$evidence_dir/REPLAY.txt"
  write_partial_hashes
  exit 1
fi
mv "$evidence_dir/REPLAY.txt.tmp" "$evidence_dir/REPLAY.txt"

(
  cd "$evidence_dir"
  find . -maxdepth 1 -type f \
    ! -name SHA256SUMS \
    ! -name PARTIAL_SHA256SUMS \
    -printf '%P\n' \
    | LC_ALL=C sort \
    | while IFS= read -r artifact; do
        sha256sum "$artifact"
      done > SHA256SUMS
)

printf 'local evidence and deterministic replay written to %s\n' "$evidence_dir"
