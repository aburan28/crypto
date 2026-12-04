#!/usr/bin/env bash
# Source-closure controls only; no build, image, job or measurement.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=$(realpath "$here/../../..")
contract="$root/research/ghs_frontier_3_7_20261119/ws5_matched_ghs/measurement_contract.json"
digest=$("$here/validate-ghs-v2-source-closure" "$root" "$contract")
[[ "$digest" == "$(sha256sum "$contract" | cut -d' ' -f1)" ]]
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cp "$contract" "$tmp/contract.json"
jq '.identity.source_closure[0].sha256=("0"*64)' "$tmp/contract.json" > "$tmp/tampered.json"
if "$here/validate-ghs-v2-source-closure" "$root" "$tmp/tampered.json" >/dev/null 2>&1; then
  echo 'tampered GHS source closure was accepted' >&2
  exit 1
fi
ln -s "$contract" "$tmp/contract-link.json"
if "$here/validate-ghs-v2-source-closure" "$root" "$tmp/contract-link.json" >/dev/null 2>&1; then
  echo 'symlinked GHS measurement contract was accepted' >&2
  exit 1
fi
echo 'GHS V2 source closure: valid contract accepted; tampered hash and symlink rejected'
