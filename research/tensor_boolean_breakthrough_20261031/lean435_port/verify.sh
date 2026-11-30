#!/usr/bin/env bash
set -euo pipefail

base_commit=16a5ce41304fcdaea4e0be7c132e1c361dc26da5
patch_sha=a38c01d859efea9b766332b2840d6a1c8de2103a48726f3ab582bc1e32579182
script_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
patch_file="$script_dir/formal-math-16a5ce-to-lean435.patch"
verify_dir=$(mktemp -d /tmp/formal-math-lean435-verify-XXXXXX)

cleanup() {
  if [[ "${KEEP_VERIFY_DIR:-0}" == 1 ]]; then
    printf 'kept verification directory: %s\n' "$verify_dir"
  else
    rm -rf -- "$verify_dir"
  fi
}
trap cleanup EXIT

printf '%s  %s\n' "$patch_sha" "$patch_file" | sha256sum --check --status
git clone --quiet https://github.com/anthropics/formal-math "$verify_dir"
git -C "$verify_dir" checkout --quiet --detach "$base_commit"
git -C "$verify_dir" apply --unidiff-zero --check "$patch_file"
git -C "$verify_dir" apply --unidiff-zero "$patch_file"

cd "$verify_dir/eth"
lake --fail-fast build ExplicitCost.GroupingLemma CountedRecursion.Main
printf '%s\n' \
  'import ExplicitCost.GroupingLemma' \
  'import CountedRecursion.Main' \
  '' \
  '#print axioms ExplicitCost.groupingExplicit' \
  '#print axioms ExplicitCost.recursionSolves' > Audit435.lean
lake env lean Audit435.lean
