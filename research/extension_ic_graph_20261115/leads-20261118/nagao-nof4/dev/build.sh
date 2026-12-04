#!/usr/bin/env bash
# build.sh OUTNAME [v3|v4] : counted dev build of the nagao-nof4 tree (DEV, not frozen).
# Rebuilds the patched tree from the base (nagao-early-abort dev tree, f4_fp.rs 70a19e...) every time:
#   v3: stepstat, prune, prune_diag, prune_done, prune_redo, backskip (must give e1d8f76d...)
#   v4: v3 + spancheck (F1 span check, F9 mask clearing, redo-rank log) + shadow (basis hashes, shadow replay)
#       + backskip_only (F4_BACKSKIP=1: the back-substitution skip alone, no pruning)
# Default v4. Output: $D/OUTNAME and $D/OUTNAME.sha256 (binary and patched-source hashes).
set -euo pipefail
SP=/tmp/claude-0/-home-user/53beab17-35e6-5dd9-bf91-c8753a71ee81/scratchpad; D=$SP/nagao-nof4
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); V=${2:-v4}; BASE=$SP/wf-nagao/build
avail=$(df --output=avail -BM / | tail -1 | tr -dc 0-9); [ "$avail" -lt 600 ] && { echo "refusing: ${avail}M free"; exit 3; }
T=$D/build-$V; [ -n "$T" ] && rm -rf "${T:?}"; mkdir -p "$T"
cp -r "$BASE/mini23" "$T/"; cp "$BASE/l1c1_cost.rs" "$T/"
sed -i "s#^path = \".*/l1c1_cost.rs\"#path = \"$T/l1c1_cost.rs\"#" "$T/mini23/Cargo.toml"
F=$T/mini23/src/cryptanalysis/f4_fp.rs
[ "$(sha256sum < "$F" | cut -c1-64)" = 70a19e3265dbe1d7ac0cc35ce700503eb7024fd6d554aea6e3ee491cb16d2317 ] || { echo "base f4_fp.rs differs"; exit 5; }
for p in stepstat prune prune_diag prune_done prune_redo backskip; do python3 -I "$HERE/patches/$p.py" "$F" > /dev/null; done
[ "$(sha256sum < "$F" | cut -c1-64)" = e1d8f76d9c979d739c8375b6911a91d007c7e1ac0bf04052bb3664cb28f6ce59 ] || { echo "v3 f4_fp.rs differs"; exit 5; }
if [ "$V" = v4 ]; then for p in spancheck shadow backskip_only; do python3 -I "$HERE/patches/$p.py" "$F" > /dev/null; done; fi
export RUSTUP_TOOLCHAIN=1.98 CARGO_TARGET_DIR=$D/target CARGO_INCREMENTAL=0
cd "$T/mini23"
flock $SP/heavy.lock cargo build --offline --locked --release -j 2 --bins --features counted 2>&1 | grep -E "^(error|warning: unused)|^\s+-->|Finished|error\[" | head -40
cp "$D/target/release/l1c1_cost" "$D/$1"
(cd "$T/mini23" && sha256sum src/cryptanalysis/f4_fp.rs src/cryptanalysis/jv_cover.rs ../l1c1_cost.rs "$D/$1") | tee "$D/$1.sha256"
