#!/usr/bin/env bash
set -euo pipefail

required_mode=git_only_owner_override_20261202
if test "${PPLUS_S5_CUSTODY:-}" != "$required_mode"; then
  printf 'Git custody gate requires PPLUS_S5_CUSTODY=%s\n' "$required_mode" >&2
  exit 2
fi

study_dir=$(cd "$(dirname "$0")" && pwd)
repo_dir=$(cd "$study_dir/../.." && pwd)
receipt="$study_dir/GIT_CUSTODY_RECEIPT_DICKSON.json"
resume="$study_dir/RESUME_GIT_CUSTODY_DICKSON.md"
sums="$study_dir/SOURCE_SHA256SUMS_DICKSON"
target_dir=${PPLUS_S5_TARGET_DIR:-$study_dir/native/target}

cd "$repo_dir"
test -f "$receipt" || { printf 'missing Git custody receipt\n' >&2; exit 2; }
jq -e '.schema == "pplus-s5-dickson-basis/git-custody-receipt/v1"' "$receipt" >/dev/null

dirty=$(git status --porcelain=v1 --untracked-files=all)
test -z "$dirty" || { printf 'Git custody gate requires a clean worktree\n%s\n' "$dirty" >&2; exit 2; }
branch=$(git symbolic-ref --quiet --short HEAD || true)
expected_branch=$(jq -er '.branch' "$receipt")
test "$branch" = "$expected_branch" || { printf 'branch mismatch\n' >&2; exit 2; }
git -c submodule.recurse=false fetch --quiet origin \
  "refs/heads/$branch:refs/remotes/origin/$branch"
head=$(git rev-parse HEAD)
remote_head=$(git rev-parse "refs/remotes/origin/$branch")
test "$head" = "$remote_head" || { printf 'HEAD is not the published branch head\n' >&2; exit 2; }

for section in 'Goal' 'Lead / hypothesis' 'Spec' 'State' 'Next steps' 'Runs in flight' 'Stop and success conditions'; do
  grep -Fxq "## $section" "$resume" || { printf 'resume record lacks section: %s\n' "$section" >&2; exit 2; }
done
! grep -q 'TODO(checkpoint)' "$resume" || { printf 'resume record contains placeholder\n' >&2; exit 2; }

expected_sums=$(jq -er '.source_sha256sums_sha256' "$receipt")
actual_sums=$(sha256sum "$sums" | cut -d' ' -f1)
test "$actual_sums" = "$expected_sums" || { printf 'source hash-list mismatch\n' >&2; exit 2; }
sha256sum -c "$sums" >/dev/null

candidate="$target_dir/release/nonlinear-orbit-candidate"
verifier="$target_dir/release/nonlinear-orbit-verify"
test -x "$candidate" && test -x "$verifier" || { printf 'missing release binaries\n' >&2; exit 2; }
test "$(sha256sum "$candidate" | cut -d' ' -f1)" = "$(jq -er '.candidate_binary_sha256' "$receipt")" || { printf 'candidate binary hash mismatch\n' >&2; exit 2; }
test "$(sha256sum "$verifier" | cut -d' ' -f1)" = "$(jq -er '.verifier_binary_sha256' "$receipt")" || { printf 'verifier binary hash mismatch\n' >&2; exit 2; }
test "$(rustc --version)" = "$(jq -er '.rustc' "$receipt")" || { printf 'rustc version mismatch\n' >&2; exit 2; }
test "$(cargo --version)" = "$(jq -er '.cargo' "$receipt")" || { printf 'cargo version mismatch\n' >&2; exit 2; }

source_commit=$(jq -er '.source_tree_commit' "$study_dir/SOURCE_MANIFEST_DICKSON.json")
git merge-base --is-ancestor "$source_commit" "$head" || { printf 'source freeze is not an ancestor\n' >&2; exit 2; }

jq -cn \
  --arg schema pplus-s5-dickson-basis/git-custody-preflight/v1 \
  --arg custody_mode "$required_mode" \
  --arg head "$head" --arg remote_head "$remote_head" --arg branch "$branch" \
  --arg receipt_sha256 "$(sha256sum "$receipt" | cut -d' ' -f1)" \
  --arg source_sha256sums_sha256 "$actual_sums" \
  --arg candidate_binary_sha256 "$(sha256sum "$candidate" | cut -d' ' -f1)" \
  --arg verifier_binary_sha256 "$(sha256sum "$verifier" | cut -d' ' -f1)" \
  '{schema:$schema,custody_mode:$custody_mode,registered:false,
    checkpoint_s3_admitted:false,head:$head,remote_head:$remote_head,
    branch:$branch,worktree_clean:true,published_head:true,
    receipt_sha256:$receipt_sha256,
    source_sha256sums_sha256:$source_sha256sums_sha256,
    candidate_binary_sha256:$candidate_binary_sha256,
    verifier_binary_sha256:$verifier_binary_sha256,
    seed_manifest:null,zkp:0,proof_model:"public_replay",pcc:"unverified"}'
