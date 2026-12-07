#!/usr/bin/env bash
# relcut build (frozen; PROTOCOL.md section 2). Assemble the l1c1-cost mini23 tree, apply the full merged
# relation-collection chain relroots..qsplit (the current frozen baseline), then crossmul, and build TWO
# binaries from the same patched tree:
#   relcut_prepare         - the frozen l1c1-cost driver (p = 1009 only), for the held-out p1009 cohort;
#   relcut_prepare_ladder  - the driver through ../ladder/build/patch_ladder.py (p <= 2039), for the ladder rows.
# CROSSMUL=1 at runtime selects the no-inverse peeling path; unset = the qsplit baseline. Relations-phase
# bitops are emitted by prepare regardless of the `counted` cargo feature, so this is a plain build.
# The patched sources are pinned to the reviewed dev build (dev/build.sha256), so crossmul is applied over
# exactly the reviewed ten-flag baseline. Usage: SCRATCH=/dir OUT=/dir build.sh
set -euo pipefail
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); lane=$(cd "$here/../.." && pwd)
: "${SCRATCH:?set SCRATCH}" "${OUT:?set OUT}"
export RUSTUP_TOOLCHAIN=${RUSTUP_TOOLCHAIN:-1.98} CARGO_TARGET_DIR=${CARGO_TARGET_DIR:-$SCRATCH/cargo-target} CARGO_INCREMENTAL=0
mkdir -p "$SCRATCH" "$OUT"
D=$SCRATCH
# reviewed patched-source hashes (dev/build.sha256): the qsplit baseline plus crossmul.
DP_SHA=f776b8d1ccb98d0c0941c1553aed4417e8161f6f5a23314303420f6f8e590bef   # src/run50/jv_extension_deferred_pair_dlp.rs
SV_SHA=7c24046ffddc301004824bc23aa1de7ac15041ab02085d8ed55bd5fd14330020   # src/cryptanalysis/jv_sieve.rs (qsplit)
CV_SHA=dd1229a6c780e06ad9fbde545ef542a561dcaec150e321071407497498c2e7d2   # src/cryptanalysis/jv_cover.rs
CM_SHA=27b7081ba9603ac343e498de3bd4d78739ef41e2a480c5d823ff5b95895ea52f   # build/patches/crossmul.py
[ "$(sha256sum < "$here/patches/crossmul.py" | cut -c1-64)" = "$CM_SHA" ] || { echo "crossmul.py differs from the reviewed patch"; exit 6; }

# assembly, exactly as the dev build (relcut/dev/build.sh) and quadtab/build.sh do it.
SCRATCH="$D" bash "$lane/l1-steps-2-3/build/fetch.sh"
python3 -I "$lane/l1-steps-2-3/build/assemble.py" "$D"
python3 -I "$lane/l1c1-cost/build/overlay_counted.py" "$D"
python3 -I "$lane/relroots/build/patch_relroots.py" "$D"
python3 -I "$lane/frobsplit/build/patch_frobsplit.py" "$D/mini23"
python3 -I "$lane/invtab/build/patch_invtab.py" "$D/mini23"
python3 -I "$lane/fdsq/build/patch_fdsq.py" "$D/mini23"
python3 -I "$lane/lasmall/build/patch_lasmall.py" "$D/mini23"
python3 -I "$lane/divlead/build/patch_divlead.py" "$D/mini23"
python3 -I "$lane/quadtab/build/patch_quadtab.py" "$D/mini23"
python3 -I "$lane/fqkara/build/patch_fqkara.py" "$D/mini23"
python3 -I "$lane/qsplit/build/patch_qsplit.py" "$D/mini23"
# the frozen cut, byte copy of dev/patches/crossmul.py.
python3 -I "$here/patches/crossmul.py" "$D/mini23"
# pin the patched sources to the reviewed dev build before compiling.
cd "$D/mini23"
[ "$(sha256sum < src/run50/jv_extension_deferred_pair_dlp.rs | cut -c1-64)" = "$DP_SHA" ] || { echo "patched jv_extension_deferred_pair_dlp.rs differs from the reviewed dev build"; exit 7; }
[ "$(sha256sum < src/cryptanalysis/jv_sieve.rs | cut -c1-64)" = "$SV_SHA" ] || { echo "jv_sieve.rs differs from the reviewed qsplit baseline"; exit 7; }
[ "$(sha256sum < src/cryptanalysis/jv_cover.rs | cut -c1-64)" = "$CV_SHA" ] || { echo "jv_cover.rs differs from the reviewed baseline"; exit 7; }
sed "s#LANE#$lane/l1c1-cost#g" "$lane/l1c1-cost/build/Cargo.toml.in" > "$D/mini23/Cargo.toml"
cp "$lane/l1-steps-2-3/build/Cargo.lock" "$D/mini23/Cargo.lock"

# 1) p1009 binary (frozen l1c1-cost driver).
(cd "$D/mini23" && cargo build --offline --locked --release -j 1 --bins 2>&1 | grep -E "^(error|warning)|^\s+-->|Finished|error\[" | head -80)
cp "$CARGO_TARGET_DIR/release/l1c1_cost" "$OUT/relcut_prepare"

# 2) ladder binary (driver through ../ladder/build/patch_ladder.py; p <= 2039). Same patched tree, driver re-pointed.
# The ladder driver #[path]-includes ../l1-steps-2-3/ffield.rs, so stage it exactly as ../ladder/build/build.sh does.
mkdir -p "$D/ladder" "$D/l1-steps-2-3"
cp "$lane/l1-steps-2-3/ffield.rs" "$D/l1-steps-2-3/ffield.rs"
python3 -I "$lane/ladder/build/patch_ladder.py" "$lane/l1c1-cost/l1c1_cost.rs" "$D/ladder/l1c1_cost_ladder.rs"
sed -i "s#^path = \".*/l1c1_cost.rs\"#path = \"$D/ladder/l1c1_cost_ladder.rs\"#" "$D/mini23/Cargo.toml"
grep -q "^path = \"$D/ladder/l1c1_cost_ladder.rs\"" "$D/mini23/Cargo.toml" || { echo "Cargo.toml not re-pointed to the ladder driver"; exit 5; }
(cd "$D/mini23" && cargo build --offline --locked --release -j 1 --bins 2>&1 | grep -E "^(error|warning)|^\s+-->|Finished|error\[" | head -80)
cp "$CARGO_TARGET_DIR/release/l1c1_cost" "$OUT/relcut_prepare_ladder"

cmp -s "$OUT/relcut_prepare" "$OUT/relcut_prepare_ladder" && { echo "ladder binary identical to the p1009 binary: driver patch not applied"; exit 4; }
(cd "$D/mini23" && sha256sum src/run50/jv_extension_deferred_pair_dlp.rs src/cryptanalysis/jv_sieve.rs src/cryptanalysis/jv_cover.rs) | tee "$OUT/relcut_build.sha256"
sha256sum "$D/ladder/l1c1_cost_ladder.rs" "$OUT/relcut_prepare" "$OUT/relcut_prepare_ladder" | tee -a "$OUT/relcut_build.sha256"
echo "BUILD OK"
