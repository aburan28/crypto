#!/usr/bin/env bash
set -euo pipefail

repo="$(git rev-parse --show-toplevel)"
cd "$repo"
root="research/prime31_shared_coefficient_membership_20261118"
receipt="$root/toolchain/kummer-tensor-heldout-git-custody-receipt-20261129.json"
expected_mode="git_only_owner_override_20261129"

[ "${PRIME31_KUMMER_TENSOR_CUSTODY:-}" = "$expected_mode" ] || {
  echo "PRIME31_KUMMER_TENSOR_CUSTODY must equal $expected_mode" >&2
  exit 2
}
[ -f "$receipt" ] || { echo "missing Kummer tensor custody receipt" >&2; exit 2; }
[ -z "$(git status --porcelain)" ] || { echo "worktree must be clean before a row" >&2; exit 2; }

branch="$(git symbolic-ref --quiet --short HEAD)" || {
  echo "detached HEAD is not admitted" >&2
  exit 2
}
expected_branch="$(jq -er '.branch' "$receipt")"
[ "$branch" = "$expected_branch" ] || {
  echo "branch mismatch: $branch != $expected_branch" >&2
  exit 2
}
git fetch --quiet origin "refs/heads/$branch:refs/remotes/origin/$branch"
head="$(git rev-parse HEAD)"
remote_head="$(git rev-parse "refs/remotes/origin/$branch")"
[ "$head" = "$remote_head" ] || {
  echo "HEAD is not the published remote branch head: $head != $remote_head" >&2
  exit 2
}

check_source() {
  local key="$1" file="$2" expected actual
  expected="$(jq -er --arg key "$key" '.source_sha256[$key]' "$receipt")"
  actual="$(sha256sum "$file" | cut -d' ' -f1)"
  [ "$actual" = "$expected" ] || {
    echo "source hash mismatch for $file: $actual != $expected" >&2
    exit 2
  }
}

check_binary() {
  local field="$1" file="$2" expected actual
  [ -x "$file" ] || { echo "missing executable: $file" >&2; exit 2; }
  expected="$(jq -er ".$field" "$receipt")"
  actual="$(sha256sum "$file" | cut -d' ' -f1)"
  [ "$actual" = "$expected" ] || {
    echo "binary hash mismatch for $file: $actual != $expected" >&2
    exit 2
  }
}

check_source cargo_toml "$root/native/Cargo.toml"
check_source cargo_lock "$root/native/Cargo.lock"
check_source algebra_rs "$root/native/src/algebra.rs"
check_source circuit_rs "$root/native/src/circuit.rs"
check_source ir_rs "$root/native/src/ir.rs"
check_source kummer_rs "$root/native/src/kummer.rs"
check_source kummer_tensor_rs "$root/native/src/kummer_tensor.rs"
check_source lib_rs "$root/native/src/lib.rs"
check_source main_rs "$root/native/src/main.rs"
check_source panel_rs "$root/native/src/panel.rs"
check_source protocol_md "$root/PROTOCOL_KUMMER_TENSOR_20261129.md"
check_source protocol_json "$root/protocol-kummer-tensor-v1.json"
check_source seeds_json "$root/kummer-tensor-seeds-v1.json"
check_source holdout_amendment "$root/amendment-kummer-tensor-holdout-v1.json"
check_source custody_gate "$root/kummer_tensor_git_custody_gate.sh"
check_source case_runner "$root/run_kummer_tensor_case.sh"

candidate="$repo/$root/native/target/release/prime31-selector-sat"
time_binary="${PRIME31_TIME_BINARY:-}"
check_binary candidate_binary_sha256 "$candidate"
check_binary gnu_time_binary_sha256 "$time_binary"

jq -n \
  --arg schema "prime31.kummer-tensor-git-custody-preflight/v1" \
  --arg custody_mode "$expected_mode" --arg branch "$branch" \
  --arg head "$head" --arg remote_head "$remote_head" \
  --arg receipt_sha256 "$(sha256sum "$receipt" | cut -d' ' -f1)" \
  --arg candidate_sha256 "$(sha256sum "$candidate" | cut -d' ' -f1)" \
  --arg time_sha256 "$(sha256sum "$time_binary" | cut -d' ' -f1)" \
  '{schema:$schema,custody_mode:$custody_mode,branch:$branch,head:$head,
    remote_head:$remote_head,receipt_sha256:$receipt_sha256,
    candidate_binary_sha256:$candidate_sha256,gnu_time_binary_sha256:$time_sha256,
    registered:false,checkpoint_s3_admitted:false,pcc:"unverified"}'

