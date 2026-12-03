#!/usr/bin/env bash
# Owner-authorized Git-only custody gate for the 2026-11-29 common-support
# RR9/F4 continuation. This does not register evidence under the S3 protocol.
set -euo pipefail

required_mode=git_only_owner_override_20261129
[ "${PRIME31_RR9_CUSTODY:-}" = "$required_mode" ] || {
  echo "RR9 Git custody gate requires PRIME31_RR9_CUSTODY=$required_mode" >&2
  exit 2
}

repo="$(git rev-parse --show-toplevel)"
cd "$repo"
study=research/prime31_shared_coefficient_membership_20261118
receipt="$study/toolchain/rr9-git-custody-receipt-20261129.json"
time_binary="${PRIME31_TIME_BINARY:-}"

[ -f "$receipt" ] || { echo "missing RR9 Git custody receipt" >&2; exit 2; }
[ -n "$time_binary" ] || { echo "RR9 Git custody gate requires PRIME31_TIME_BINARY" >&2; exit 2; }
[ -x "$time_binary" ] || { echo "RR9 Git custody GNU time is not executable: $time_binary" >&2; exit 2; }
jq -e '.schema == "prime31.rr9-git-custody/v1"' "$receipt" >/dev/null

dirty="$(git status --porcelain=v1 --untracked-files=all)"
[ -z "$dirty" ] || {
  echo "RR9 Git custody gate requires a clean worktree before each action" >&2
  printf '%s\n' "$dirty" >&2
  exit 2
}

head="$(git rev-parse HEAD)"
branch="$(git symbolic-ref --quiet --short HEAD || true)"
[ -n "$branch" ] || { echo "RR9 Git custody gate refuses detached HEAD" >&2; exit 2; }
remote_head="$(git ls-remote --heads origin "refs/heads/$branch" | awk 'NR == 1 {print $1}')"
if [ "$remote_head" != "$head" ]; then
  git fetch -q origin main
  git merge-base --is-ancestor "$head" origin/main || {
    echo "HEAD $head is neither the published branch head nor merged origin/main" >&2
    exit 2
  }
fi

check_hash() {
  local file="$1" field="$2" expected actual
  [ -f "$file" ] || { echo "missing RR9 custody-bound file: $file" >&2; exit 2; }
  expected="$(jq -er ".$field" "$receipt")"
  actual="$(sha256sum "$file" | cut -d' ' -f1)"
  [ "$actual" = "$expected" ] || {
    echo "RR9 custody hash mismatch for $file: $actual != $expected" >&2
    exit 2
  }
}

check_hash "$study/native/target/release/prime31-selector-sat" binaries.selector_binary_sha256
check_hash "$study/native/target/release/prime31_rr9_grader" binaries.rr9_grader_binary_sha256
check_hash "$study/rr9-f4/target/release/prime31-rr9-f4" binaries.rr9_f4_binary_sha256
check_hash "$study/native/Cargo.toml" sources.native_cargo_toml_sha256
check_hash "$study/native/Cargo.lock" sources.native_cargo_lock_sha256
check_hash "$study/native/src/lib.rs" sources.native_lib_rs_sha256
check_hash "$study/native/src/main.rs" sources.native_main_rs_sha256
check_hash "$study/native/src/algebra.rs" sources.algebra_rs_sha256
check_hash "$study/native/src/ir.rs" sources.ir_rs_sha256
check_hash "$study/native/src/rr9.rs" sources.rr9_rs_sha256
check_hash "$study/native/src/rr9_panel.rs" sources.rr9_panel_rs_sha256
check_hash "$study/native/src/bin/prime31_rr9_grader.rs" sources.rr9_grader_rs_sha256
check_hash "$study/rr9-f4/Cargo.toml" sources.rr9_f4_cargo_toml_sha256
check_hash "$study/rr9-f4/Cargo.lock" sources.rr9_f4_cargo_lock_sha256
check_hash "$study/rr9-f4/build.rs" sources.rr9_f4_build_rs_sha256
check_hash "$study/rr9-f4/src/lib.rs" sources.rr9_f4_bridge_rs_sha256
check_hash "$study/rr9-f4/src/main.rs" sources.rr9_f4_main_rs_sha256
check_hash "src/cryptanalysis/f4_fp.rs" sources.repository_f4_fp_rs_sha256
check_hash "src/cryptanalysis/f4_fp/reuse.rs" sources.repository_f4_reuse_rs_sha256
check_hash "src/cryptanalysis/f4_fp/canonical_row.rs" sources.repository_f4_canonical_row_rs_sha256
check_hash "src/cryptanalysis/f4_fp/pair_certificate.rs" sources.repository_f4_pair_certificate_rs_sha256
check_hash "src/cryptanalysis/fp_gemm.rs" sources.repository_fp_gemm_rs_sha256
check_hash "$study/PROTOCOL_RR9_F4_20261120.md" sources.protocol_sha256
check_hash "$study/protocol-rr9-f4-v1.json" sources.machine_protocol_sha256
check_hash "$study/RR9_GIT_CUSTODY_AMENDMENT_20261129.md" sources.amendment_sha256
check_hash "$study/run_registered_rr9_case.sh" sources.case_runner_sha256
check_hash "$study/run_registered_rr9_grader.sh" sources.grader_runner_sha256
check_hash "$study/rr9_git_custody_gate.sh" sources.custody_gate_sha256
check_hash "$study/pack_git_artifacts.sh" sources.artifact_packager_sha256
check_hash "problems/rr9-f4-whole-collector-accounting.md" sources.accounting_problem_sha256
check_hash "$time_binary" gnu_time.binary_sha256
time_binary_sha256="$(sha256sum "$time_binary" | cut -d' ' -f1)"

jq -cn \
  --arg schema prime31.rr9-git-custody-preflight/v1 \
  --arg custody_mode "$required_mode" --arg head "$head" --arg branch "$branch" \
  --arg time_binary_path "$time_binary" --arg time_binary_sha256 "$time_binary_sha256" \
  '{schema:$schema,custody_mode:$custody_mode,registered:false,
    checkpoint_s3_admitted:false,head:$head,branch:$branch,worktree_clean:true,
    published_or_merged:true,time_binary_path:$time_binary_path,
    time_binary_sha256:$time_binary_sha256,
    isolated_graders_authorized:true,known_chart_degree4_preflight_authorized:true,
    natural_solver_rows_authorized:false,scientific_solver_rows_authorized:false,
    accounting_complete:false,pcc:"unverified"}'
