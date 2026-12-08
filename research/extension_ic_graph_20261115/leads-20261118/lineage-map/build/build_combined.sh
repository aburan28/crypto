#!/usr/bin/env bash
# build_combined.sh — builds the combined-round candidate binary (cube-root
# goal 3, PROTOCOL.md §4: the combined arm carries all passing flags).
#
#   arm_combined_prepare  the frozen chainB tree + patch_w8.py +
#                        patch_sharedbfast.py — the C1+C2+C3 recipe
#                        (STICK=1 + W8=1 + SHAREDBFAST=1 available).
#                        (If the C3 primary does not pass, the combined arm
#                        is C1+C2 and this script runs without the
#                        sharedbfast step — the flag-off path is inert, so
#                        the tree is the same either way.)
#
# The control binary is NOT rebuilt here: the runner reuses the frozen
# arm_bc_prepare (hash-verified at run start — the C2/C3 precedent).
#
# Usage: REPO=<worktree root> FROZEN_TREE=<frozen chainB mini23 dir> \
#        FROZEN_SIEVE_SHA=<committed chainB_jv_sieve.rs sha> \
#        SCRATCH=<dir> OUT=<dir> [NO_SHARED=1] bash build_combined.sh
# Writes $OUT/arm_combined_prepare, $OUT/build_record.json.
set -euo pipefail
: "${REPO:?set REPO}" "${FROZEN_TREE:?set FROZEN_TREE}" "${FROZEN_SIEVE_SHA:?set FROZEN_SIEVE_SHA}" "${SCRATCH:?set SCRATCH}" "${OUT:?set OUT}"
LANE=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
mkdir -p "$SCRATCH" "$OUT"
export RUSTUP_TOOLCHAIN=${RUSTUP_TOOLCHAIN:-1.98.0}
export CARGO_INCREMENTAL=0

die() { echo "STOP: $*" | tee -a "$SCRATCH/build_combined.log" >&2; exit 1; }

# 1. integrity of the frozen tree + the lane pin.
ACTUAL=$(sha256sum "$FROZEN_TREE/src/cryptanalysis/jv_sieve.rs" | cut -d' ' -f1)
[ "$ACTUAL" = "$FROZEN_SIEVE_SHA" ] || die "frozen tree jv_sieve.rs differs from the committed build record ($ACTUAL != $FROZEN_SIEVE_SHA)"
(cd "$REPO/research/extension_ic_graph_20261115/leads-20261118/l1c1-cost" && sha256sum -c --quiet SOURCES.sha256) \
  || die "l1c1-cost lane sources differ from SOURCES.sha256"

# 2. pre-patch hashes (provenance)
PRE_DRIVER=$(sha256sum "$FROZEN_TREE/src/run50/jv_extension_deferred_pair_dlp.rs" | cut -d' ' -f1)

# 3. the combined tree + the patches, in the round order (facc+stick are
#    already in the frozen chainB tree; w8 then sharedbfast — the anchors
#    are disjoint: w8's flag block and sharedbfast's flag block both insert
#    before the entry-point comment, each leaving the other's anchor intact).
rm -rf "$SCRATCH/chainCB"
mkdir -p "$SCRATCH/chainCB"
cp -r "$FROZEN_TREE" "$SCRATCH/chainCB/mini23"
python3 -I "$LANE/build/patch_w8.py" "$SCRATCH/chainCB/mini23" "$REPO"
if [ "${NO_SHARED:-0}" != "1" ]; then
  python3 -I "$LANE/build/patch_sharedbfast.py" "$SCRATCH/chainCB/mini23"
fi

# 4. one build, frozen configuration
(cd "$SCRATCH/chainCB/mini23" && CARGO_TARGET_DIR="$SCRATCH/chainCB/cargo-target" \
  cargo build --offline --locked --release -j 4 --bins 2>&1 \
  | grep -E "^(error|warning)|^\s+-->|Finished|error\[" | head -60)
[ -f "$SCRATCH/chainCB/cargo-target/release/l1c1_cost" ] || die "build produced no binary"
cp "$SCRATCH/chainCB/cargo-target/release/l1c1_cost" "$OUT/arm_combined_prepare"

# 5. provenance record
python3 - "$SCRATCH" "$OUT" "$LANE" "$REPO" "$PRE_DRIVER" "${NO_SHARED:-0}" <<'EOF'
import hashlib, json, os, subprocess, sys
scratch, out, lane, repo, pre_driver, no_shared = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5], sys.argv[6]
def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()
cb = os.path.join(scratch, "chainCB", "mini23")
rec = {
    "toolchain": subprocess.run(["rustc", "+1.98.0", "--version"], capture_output=True, text=True).stdout.strip(),
    "base": "frozen chainB tree (C1 record) + patch_w8.py" + ("" if no_shared == "1" else " + patch_sharedbfast.py"),
    "binary": sha(f"{out}/arm_combined_prepare"),
    "pre_patch_driver": pre_driver,
    "patched_sources": {
        "chainCB_jv_sieve.rs": sha(f"{cb}/src/cryptanalysis/jv_sieve.rs"),
        "chainCB_jv_extension_deferred_pair_dlp.rs": sha(f"{cb}/src/run50/jv_extension_deferred_pair_dlp.rs"),
        "chainCB_jv_sparse_markowitz.rs": sha(f"{cb}/src/cryptanalysis/jv_sparse_markowitz.rs"),
        "repo_jv_sparse_markowitz.rs": sha(f"{repo}/src/cryptanalysis/jv_sparse_markowitz.rs"),
        "chainCB_l1c1_cost_w8.rs": sha(f"{cb}/l1c1_cost_w8.rs"),
        "repo_l1c1_cost.rs": sha(f"{repo}/research/extension_ic_graph_20261115/leads-20261118/l1c1-cost/l1c1_cost.rs"),
    },
    "execution_patch_hashes": {
        "patch_w8.py": sha(f"{lane}/build/patch_w8.py"),
        **({"patch_sharedbfast.py": sha(f"{lane}/build/patch_sharedbfast.py")} if no_shared != "1" else {}),
    },
}
json.dump(rec, open(f"{out}/build_record.json", "w"), indent=1)
print(json.dumps(rec, indent=1))
EOF
echo "build_combined: OK ($OUT/arm_combined_prepare)"