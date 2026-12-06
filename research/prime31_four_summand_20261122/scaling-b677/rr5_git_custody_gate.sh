#!/usr/bin/env bash
# Owner-authorized Git-only gate for the 2026-11-29 RR5/B677 continuation.
# This path never registers evidence under the historical S3/EKS protocol.
set -euo pipefail

required_mode=git_only_owner_override_20261129
[ "${PRIME31_RR5_CUSTODY:-}" = "$required_mode" ] || {
  echo "RR5 Git custody gate requires PRIME31_RR5_CUSTODY=$required_mode" >&2
  exit 2
}

repo="$(git rev-parse --show-toplevel)"
cd "$repo"
study=research/prime31_four_summand_20261122/scaling-b677
receipt="$study/toolchain/rr5-git-custody-receipt-20261129.json"
binary="${PRIME31_RR5_BINARY:-}"
source_manifest="${PRIME31_RR5_SOURCE_MANIFEST:-}"
time_binary="${PRIME31_TIME_BINARY:-}"

[ -f "$receipt" ] || { echo "missing RR5 Git custody receipt" >&2; exit 2; }
[ -n "$binary" ] || { echo "RR5 Git custody gate requires PRIME31_RR5_BINARY" >&2; exit 2; }
[ -x "$binary" ] || { echo "RR5 binary is not executable: $binary" >&2; exit 2; }
[ -n "$source_manifest" ] || {
  echo "RR5 Git custody gate requires PRIME31_RR5_SOURCE_MANIFEST" >&2
  exit 2
}
[ -f "$source_manifest" ] || { echo "missing RR5 source manifest: $source_manifest" >&2; exit 2; }
[ -n "$time_binary" ] || { echo "RR5 Git custody gate requires PRIME31_TIME_BINARY" >&2; exit 2; }
[ -x "$time_binary" ] || { echo "GNU Time is not executable: $time_binary" >&2; exit 2; }

jq -e '
  .schema == "prime31.rr5-b677-git-custody/v1" and
  .custody_mode == "git_only_owner_override_20261129" and
  .registered == false and .checkpoint_s3_admitted == false and
  .authorization.positive_structured == true and
  .authorization.positive_cofactor == true and
  .authorization.conditional_h0_structured == true and
  .authorization.conditional_w0_structured == true and
  .authorization.retries == false and
  .pre_data_controls.native_release_tests == "46/46 pass" and
  .pre_data_controls.public_example_release_tests == "8/8 pass"
' "$receipt" >/dev/null

dirty="$(git status --porcelain=v1 --untracked-files=all)"
[ -z "$dirty" ] || {
  echo "RR5 Git custody gate requires a clean worktree before each call" >&2
  printf '%s\n' "$dirty" >&2
  exit 2
}

head="$(git rev-parse HEAD)"
branch="$(git symbolic-ref --quiet --short HEAD || true)"
[ -n "$branch" ] || { echo "RR5 Git custody gate refuses detached HEAD" >&2; exit 2; }
remote_head="$(git ls-remote --heads origin "refs/heads/$branch" | awk 'NR == 1 {print $1}')"
if [ "$remote_head" != "$head" ]; then
  git fetch -q origin main
  git merge-base --is-ancestor "$head" origin/main || {
    echo "HEAD $head is neither the published branch head nor merged origin/main" >&2
    exit 2
  }
fi

check_hash() {
  local file="$1" expected="$2" actual
  [ -f "$file" ] || { echo "missing RR5 custody-bound file: $file" >&2; exit 2; }
  actual="$(sha256sum "$file" | cut -d' ' -f1)"
  [ "$actual" = "$expected" ] || {
    echo "RR5 custody hash mismatch for $file: $actual != $expected" >&2
    exit 2
  }
}

check_hash "$binary" "$(jq -er '.binary.sha256' "$receipt")"
check_hash "$source_manifest" "$(jq -er '.build_source_manifest.sha256' "$receipt")"
check_hash "$time_binary" "$(jq -er '.gnu_time.binary_sha256' "$receipt")"

jq -e '
  .schema == "rr5-original-f4-source-manifest/v1" and
  .candidate_source_included == true and .f4_solver_included == true and
  .algorithm_substitutions == false and .counter_stubs == false and
  .correctness_qualification_only == true and
  .complete_hermetic_build_manifest == false
' "$source_manifest" >/dev/null

# Check every production/path-dependency file named by the exact build
# manifest. Duplicate F4 layout entries are folded before hashing.
while IFS=$'\t' read -r file expected; do
  check_hash "$file" "$expected"
done < <(jq -r '
  ([.extracted_production_ranges[] | {path, sha:.whole_source_sha256}] +
   [.whole_files[] | {path, sha:.sha256}] +
   [.layout_preserving_f4_copy.copied_files[] |
      {path, sha:.source_and_copy_sha256}]) |
  unique_by(.path)[] | [.path, .sha] | @tsv
' "$source_manifest")

# Bind integration files intentionally absent from the historical manifest and
# the prospective custody boundary itself.
while IFS=$'\t' read -r file expected; do
  check_hash "$file" "$expected"
done < <(jq -r '.bound_files[] | [.path, .sha256] | @tsv' "$receipt")

binary_sha256="$(sha256sum "$binary" | cut -d' ' -f1)"
manifest_sha256="$(sha256sum "$source_manifest" | cut -d' ' -f1)"
time_sha256="$(sha256sum "$time_binary" | cut -d' ' -f1)"

jq -cn \
  --arg schema prime31.rr5-b677-git-custody-preflight/v1 \
  --arg custody_mode "$required_mode" --arg head "$head" --arg branch "$branch" \
  --arg binary_path "$binary" --arg binary_sha256 "$binary_sha256" \
  --arg source_manifest_path "$source_manifest" --arg source_manifest_sha256 "$manifest_sha256" \
  --arg time_binary_path "$time_binary" --arg time_binary_sha256 "$time_sha256" \
  '{schema:$schema,custody_mode:$custody_mode,registered:false,
    checkpoint_s3_admitted:false,head:$head,branch:$branch,worktree_clean:true,
    published_or_merged:true,binary_path:$binary_path,binary_sha256:$binary_sha256,
    source_manifest_path:$source_manifest_path,
    source_manifest_sha256:$source_manifest_sha256,
    time_binary_path:$time_binary_path,time_binary_sha256:$time_binary_sha256,
    frozen_limits_verified:true,source_closure_verified:true,
    positive_structured_authorized:true,positive_cofactor_authorized:true,
    conditional_h0_w0_authorized:true,retries_authorized:false,
    scientific_admission:false,accounting_complete:false,pcc:"unverified"}'
