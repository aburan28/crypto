#!/usr/bin/env bash
# Prepare the public dependencies as in REPORT.md. No cloud storage is used.
set -euo pipefail
cd "$(dirname "$0")"
case "$#:${1-}" in
  0:|1:--build) ;;
  *) echo "usage: ./replay.sh [--build]" >&2; exit 2 ;;
esac
sha256sum --quiet -c SHA256SUMS
sha256sum --quiet -c sources.sha256
unset LEAN_PATH
export LEAN_NUM_THREADS=${LEAN_NUM_THREADS:-2}
lean --version | grep -F 'commit eb6cafb7290e8bd5f2937522d8d804f58f02bafc'
prefix=$(lean --print-prefix)
export PATH="$prefix/bin:$PATH"
up=.lake/packages/mathlib
[[ $(git -C "$up" rev-parse HEAD) == 56a005855ea17e0b0958f73ec801ae140b0a1679 ]]
git -C "$up" diff --quiet HEAD -- Mathlib
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
rustc --edition=2021 -D warnings -C overflow-checks=yes controls.rs -o "$work/count"
"$work/count" > "$work/observed.csv"
cmp controls.csv "$work/observed.csv"
rustc --edition=2021 -D warnings -C overflow-checks=yes verify_prefix.rs -o "$work/prefix"
"$work/prefix" > "$work/secondary.csv"
tail -n +2 "$work/observed.csv" | cut -d, -f4,20 > "$work/primary.csv"
cmp "$work/primary.csv" "$work/secondary.csv"
echo "Both polynomial calculations and the finite controls matched"
modules=(Width Order SumRoots Local Bound Jets Signs Compare Prefix Slots Controls PopulationLink Separation)
lake build "${modules[@]}" > "$work/build" 2>&1 || { tail -40 "$work/build"; exit 1; }
tail -1 "$work/build"
if [[ ${1-} == --build ]]; then exit 0; fi
# Each module imports substantial dependencies. Check them on one thread.
export LEAN_NUM_THREADS=1
lake env printenv LEAN_PATH > "$work/path"
export LEAN_PATH="$(cat "$work/path")"
lean --run ../../tools/lean/AuditAxioms.lean -- "${modules[@]}" > "$work/raw" ||
  { tail -40 "$work/raw"; exit 1; }
sed -n '/^ok    /,$p' "$work/raw" > "$work/result"
cmp audit.log "$work/result"
tail -1 "$work/result"
leanchecker -v "${modules[@]}"
