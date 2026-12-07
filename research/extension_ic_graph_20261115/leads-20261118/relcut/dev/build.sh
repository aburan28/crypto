#!/usr/bin/env bash
# relcut dev build (DEV, not frozen): assemble the l1c1-cost mini23 tree, apply the full merged
# relation-collection chain relroots..qsplit (the current frozen baseline), then crossmul, and build
# ONE l1c1_cost binary. CROSSMUL=1 at runtime selects the no-inverse peeling path; unset = baseline.
# Relations-phase bitops are emitted by prepare regardless of the `counted` cargo feature, so this is
# a plain (frozen-config) build. Usage: build.sh  -> writes $D/relcut_prepare and $D/relcut_prepare.sha256
set -euo pipefail
SP=/tmp/claude-0/-home-user/53beab17-35e6-5dd9-bf91-c8753a71ee81/scratchpad
D=$SP/relcut-dev
lane=/home/user/crypto/research/extension_ic_graph_20261115/leads-20261118
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
avail=$(df --output=avail -BM / | tail -1 | tr -dc 0-9); [ "$avail" -lt 700 ] && { echo "refusing: ${avail}M free"; exit 3; }
mkdir -p "$D"
export RUSTUP_TOOLCHAIN=1.98 CARGO_TARGET_DIR=$D/cargo-target CARGO_INCREMENTAL=0
# assembly, exactly as quadtab/build.sh does it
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
# the dev cut
python3 -I "$here/patches/crossmul.py" "$D/mini23"
sed "s#LANE#$lane/l1c1-cost#g" "$lane/l1c1-cost/build/Cargo.toml.in" > "$D/mini23/Cargo.toml"
cp "$lane/l1-steps-2-3/build/Cargo.lock" "$D/mini23/Cargo.lock"
cd "$D/mini23"
flock "$SP/heavy.lock" cargo build --offline --locked --release -j 2 --bins 2>&1 | grep -E "^(error|warning: unused)|^\s+-->|Finished|error\[" | head -60
cp "$CARGO_TARGET_DIR/release/l1c1_cost" "$D/relcut_prepare"
(cd "$D/mini23" && sha256sum src/run50/jv_extension_deferred_pair_dlp.rs src/cryptanalysis/jv_sieve.rs src/cryptanalysis/jv_cover.rs) | tee "$D/relcut_prepare.sha256"
sha256sum "$D/relcut_prepare" | tee -a "$D/relcut_prepare.sha256"
echo "BUILD OK"
