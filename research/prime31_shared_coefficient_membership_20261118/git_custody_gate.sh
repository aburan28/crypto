#!/usr/bin/env bash
# Owner-authorized Git-only custody gate for the 2026-11-29 selector-SAT
# continuation. This does not make a row registered under the S3 protocol.
set -euo pipefail

required_mode=git_only_owner_override_20261129
[ "${PRIME31_SELECTOR_CUSTODY:-}" = "$required_mode" ] || {
  echo "git custody gate requires PRIME31_SELECTOR_CUSTODY=$required_mode" >&2
  exit 2
}

repo="$(git rev-parse --show-toplevel)"
cd "$repo"
study=research/prime31_shared_coefficient_membership_20261118
selector_receipt="$study/toolchain/selector-build-receipt-20261128.json"
custody_receipt="$study/toolchain/git-custody-receipt-20261129.json"
time_binary="${PRIME31_TIME_BINARY:-}"

[ -f "$selector_receipt" ] || { echo "missing selector build receipt" >&2; exit 2; }
[ -f "$custody_receipt" ] || { echo "missing Git custody receipt" >&2; exit 2; }
[ -n "$time_binary" ] || { echo "Git custody gate requires PRIME31_TIME_BINARY" >&2; exit 2; }
[ -x "$time_binary" ] || { echo "Git custody GNU time is not executable: $time_binary" >&2; exit 2; }
jq -e '.schema == "prime31.selector-git-custody/v1"' "$custody_receipt" >/dev/null

dirty="$(git status --porcelain=v1 --untracked-files=all)"
[ -z "$dirty" ] || {
  echo "Git custody gate requires a clean worktree before each row" >&2
  printf '%s\n' "$dirty" >&2
  exit 2
}

head="$(git rev-parse HEAD)"
branch="$(git symbolic-ref --quiet --short HEAD || true)"
[ -n "$branch" ] || { echo "Git custody gate refuses detached HEAD" >&2; exit 2; }
remote_head="$(git ls-remote --heads origin "refs/heads/$branch" | awk 'NR == 1 {print $1}')"
if [ "$remote_head" != "$head" ]; then
  git fetch -q origin main
  git merge-base --is-ancestor "$head" origin/main || {
    echo "HEAD $head is neither the published branch head nor merged origin/main" >&2
    exit 2
  }
fi

check_hash() {
  local file="$1" field="$2" receipt="$3" expected actual
  [ -f "$file" ] || { echo "missing custody-bound file: $file" >&2; exit 2; }
  expected="$(jq -er ".$field" "$receipt")"
  actual="$(sha256sum "$file" | cut -d' ' -f1)"
  [ "$actual" = "$expected" ] || {
    echo "custody hash mismatch for $file: $actual != $expected" >&2
    exit 2
  }
}

check_hash "$study/native/target/release/prime31-selector-sat" selector_binary_sha256 "$selector_receipt"
check_hash "$study/native/target/release/prime31_selector_grader" grader_binary_sha256 "$selector_receipt"
check_hash "$study/native-solver/target/release/prime31-selector-native-solver" native_solver_binary_sha256 "$selector_receipt"
check_hash "$study/PROTOCOL_SELECTOR_SAT_20261120.md" protocol_sha256 "$selector_receipt"
check_hash "$study/protocol-selector-sat-v1.json" machine_protocol_sha256 "$selector_receipt"
check_hash "$study/run_registered_case.sh" case_runner_sha256 "$custody_receipt"
check_hash "$study/run_registered_grader.sh" grader_runner_sha256 "$custody_receipt"
check_hash "$study/git_custody_gate.sh" git_custody_gate_sha256 "$custody_receipt"
check_hash "$study/pack_git_artifacts.sh" artifact_packager_sha256 "$custody_receipt"
check_hash "$study/GIT_CUSTODY_AMENDMENT_20261129.md" amendment_sha256 "$custody_receipt"
check_hash "$time_binary" gnu_time_binary_sha256 "$custody_receipt"
time_binary_sha256="$(sha256sum "$time_binary" | cut -d' ' -f1)"

jq -cn \
  --arg schema prime31.selector-git-custody-preflight/v1 \
  --arg custody_mode "$required_mode" --arg head "$head" --arg branch "$branch" \
  --arg time_binary_path "$time_binary" --arg time_binary_sha256 "$time_binary_sha256" \
  '{schema:$schema,custody_mode:$custody_mode,registered:false,
    checkpoint_s3_admitted:false,head:$head,branch:$branch,worktree_clean:true,
    published_or_merged:true,time_binary_path:$time_binary_path,
    time_binary_sha256:$time_binary_sha256,pcc:"unverified"}'
