#!/usr/bin/env bash
set -euo pipefail

required_mode=git_only_owner_override_20261202
if test "${PPLUS_S5_BLOCK_CUSTODY:-}" != "$required_mode"; then
  printf 'git custody gate requires PPLUS_S5_BLOCK_CUSTODY=%s\n' "$required_mode" >&2
  exit 2
fi

study_dir=$(cd "$(dirname "$0")" && pwd)
repo_dir=$(cd "$study_dir/../.." && pwd)
receipt="$study_dir/GIT_CUSTODY_RECEIPT_20261202.json"
resume="$study_dir/RESUME_GIT_CUSTODY_20261202.md"
target_dir=${PPLUS_S5_BLOCK_TARGET_DIR:-/dev/shm/pplus-s5-block-krylov-release}
time_binary=${PPLUS_S5_BLOCK_TIME_BINARY:-/usr/bin/time}

cd "$repo_dir"
test -f "$receipt" || { printf 'missing Git custody receipt\n' >&2; exit 2; }
jq -e '.schema == "pplus-s5-block-krylov/git-custody-receipt/v1"' "$receipt" >/dev/null

dirty=$(git status --porcelain=v1 --untracked-files=all)
if test -n "$dirty"; then
  printf 'Git custody gate requires a clean worktree\n%s\n' "$dirty" >&2
  exit 2
fi
branch=$(git symbolic-ref --quiet --short HEAD || true)
test -n "$branch" || { printf 'detached HEAD is not admitted\n' >&2; exit 2; }
expected_branch=$(jq -er '.branch' "$receipt")
test "$branch" = "$expected_branch" || {
  printf 'branch mismatch: %s != %s\n' "$branch" "$expected_branch" >&2
  exit 2
}
git fetch --quiet origin "refs/heads/$branch:refs/remotes/origin/$branch"
head=$(git rev-parse HEAD)
remote_head=$(git rev-parse "refs/remotes/origin/$branch")
test "$head" = "$remote_head" || {
  printf 'HEAD is not the published remote branch head\n' >&2
  exit 2
}

for section in 'Goal' 'Lead / hypothesis' 'Spec' 'State' 'Next steps' \
  'Runs in flight' 'Stop and success conditions'; do
  grep -Fxq "## $section" "$resume" || {
    printf 'resume record lacks section: %s\n' "$section" >&2
    exit 2
  }
done

expected_sums=$(jq -er '.source_sha256sums_sha256' "$receipt")
actual_sums=$(sha256sum "$study_dir/SOURCE_SHA256SUMS" | cut -d' ' -f1)
test "$actual_sums" = "$expected_sums" || {
  printf 'SOURCE_SHA256SUMS hash mismatch\n' >&2
  exit 2
}
sha256sum -c "$study_dir/SOURCE_SHA256SUMS" >/dev/null

check_hash() {
  local file=$1 field=$2 expected actual
  test -f "$file" || { printf 'missing custody-bound file: %s\n' "$file" >&2; exit 2; }
  expected=$(jq -er ".$field" "$receipt")
  actual=$(sha256sum "$file" | cut -d' ' -f1)
  test "$actual" = "$expected" || {
    printf 'custody hash mismatch for %s\n' "$file" >&2
    exit 2
  }
}

check_hash "$study_dir/SOURCE_MANIFEST.json" source_manifest_sha256
candidate="$target_dir/release/dickson-krylov-candidate"
verifier="$target_dir/release/dickson-krylov-verify"
analyzer="$target_dir/release/dickson-krylov-analyze"
for executable in "$candidate" "$verifier" "$analyzer" "$time_binary"; do
  test -x "$executable" || { printf 'missing executable: %s\n' "$executable" >&2; exit 2; }
done
check_hash "$candidate" candidate_binary_sha256
check_hash "$verifier" verifier_binary_sha256
check_hash "$analyzer" analyzer_binary_sha256
check_hash "$time_binary" gnu_time_binary_sha256

test "$(rustc --version)" = "$(jq -er '.rustc' "$receipt")"
test "$(cargo --version)" = "$(jq -er '.cargo' "$receipt")"
source_commit=$(jq -er '.source_tree_commit' "$study_dir/SOURCE_MANIFEST.json")
git merge-base --is-ancestor "$source_commit" "$head" || {
  printf 'frozen source commit is not an ancestor of execution HEAD\n' >&2
  exit 2
}

jq -cn \
  --arg schema pplus-s5-block-krylov/git-custody-preflight/v1 \
  --arg custody_mode "$required_mode" \
  --arg head "$head" --arg remote_head "$remote_head" --arg branch "$branch" \
  --arg receipt_sha256 "$(sha256sum "$receipt" | cut -d' ' -f1)" \
  --arg source_sha256sums_sha256 "$actual_sums" \
  --arg candidate_binary_sha256 "$(sha256sum "$candidate" | cut -d' ' -f1)" \
  --arg verifier_binary_sha256 "$(sha256sum "$verifier" | cut -d' ' -f1)" \
  --arg analyzer_binary_sha256 "$(sha256sum "$analyzer" | cut -d' ' -f1)" \
  --arg gnu_time_binary_sha256 "$(sha256sum "$time_binary" | cut -d' ' -f1)" \
  '{schema:$schema,custody_mode:$custody_mode,registered:false,
    checkpoint_s3_admitted:false,head:$head,remote_head:$remote_head,
    branch:$branch,worktree_clean:true,published_head:true,
    receipt_sha256:$receipt_sha256,source_sha256sums_sha256:$source_sha256sums_sha256,
    candidate_binary_sha256:$candidate_binary_sha256,
    verifier_binary_sha256:$verifier_binary_sha256,
    analyzer_binary_sha256:$analyzer_binary_sha256,
    gnu_time_binary_sha256:$gnu_time_binary_sha256,
    seed_manifest:null,zkp:0,proof_model:"public_replay",pcc:"unverified"}'
