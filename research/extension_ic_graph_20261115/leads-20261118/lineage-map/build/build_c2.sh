#!/usr/bin/env bash
# build_c2.sh — builds the C2 candidate binary (cube-root goal 3, cut W8).
#
#   arm_c2w8_prepare  the frozen chainB tree (chain + patch_facc.py +
#                     patch_stick.py, the C1 record's arm-B/C binary source)
#                     + patch_w8.py — the C recipe with W8=1 available.
#
# The control binary is NOT rebuilt here: the C2 runner reuses the frozen
# arm_bc_prepare (hash-verified against the committed build record at run
# start — AMENDMENT_2 A4).
#
# Usage: REPO=<worktree root> FROZEN_TREE=<frozen chainB mini23 dir> \
#        FROZEN_SIEVE_SHA=<committed chainB_jv_sieve.rs sha> \
#        SCRATCH=<dir> OUT=<dir> bash build_c2.sh
# Writes $OUT/arm_c2w8_prepare, $OUT/build_record.json.
set -euo pipefail
: "${REPO:?set REPO}" "${FROZEN_TREE:?set FROZEN_TREE}" "${FROZEN_SIEVE_SHA:?set FROZEN_SIEVE_SHA}" "${SCRATCH:?set SCRATCH}" "${OUT:?set OUT}"
LANE=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
mkdir -p "$SCRATCH" "$OUT"
export RUSTUP_TOOLCHAIN=${RUSTUP_TOOLCHAIN:-1.98.0}
export CARGO_INCREMENTAL=0

die() { echo "STOP: $*" | tee -a "$SCRATCH/build_c2.log" >&2; exit 1; }

# 1. integrity of the frozen tree: jv_sieve.rs must equal the committed
#    build record's chainB_jv_sieve.rs, and the l1c1-cost lane pin must hold.
ACTUAL=$(sha256sum "$FROZEN_TREE/src/cryptanalysis/jv_sieve.rs" | cut -d' ' -f1)
[ "$ACTUAL" = "$FROZEN_SIEVE_SHA" ] || die "frozen tree jv_sieve.rs differs from the committed build record ($ACTUAL != $FROZEN_SIEVE_SHA)"
(cd "$REPO/research/extension_ic_graph_20261115/leads-20261118/l1c1-cost" && sha256sum -c --quiet SOURCES.sha256) \
  || die "l1c1-cost lane sources differ from SOURCES.sha256"

# 2. pre-patch hashes (provenance)
PRE_DRIVER=$(sha256sum "$FROZEN_TREE/src/run50/jv_extension_deferred_pair_dlp.rs" | cut -d' ' -f1)

# 3. the candidate tree + the patch
rm -rf "$SCRATCH/chainC2"
mkdir -p "$SCRATCH/chainC2"
cp -r "$FROZEN_TREE" "$SCRATCH/chainC2/mini23"
python3 -I "$LANE/build/patch_w8.py" "$SCRATCH/chainC2/mini23" "$REPO"

# 4. one build, frozen configuration
(cd "$SCRATCH/chainC2/mini23" && CARGO_TARGET_DIR="$SCRATCH/chainC2/cargo-target" \
  cargo build --offline --locked --release -j 4 --bins 2>&1 \
  | grep -E "^(error|warning)|^\s+-->|Finished|error\[" | head -60)
[ -f "$SCRATCH/chainC2/cargo-target/release/l1c1_cost" ] || die "build produced no binary"
cp "$SCRATCH/chainC2/cargo-target/release/l1c1_cost" "$OUT/arm_c2w8_prepare"

# 5. provenance record
python3 - "$SCRATCH" "$OUT" "$LANE" "$REPO" "$PRE_DRIVER" <<'EOF'
import hashlib, json, os, subprocess, sys
scratch, out, lane, repo, pre_driver = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5]
def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()
c2 = os.path.join(scratch, "chainC2", "mini23")
rec = {
    "toolchain": subprocess.run(["rustc", "+1.98.0", "--version"], capture_output=True, text=True).stdout.strip(),
    "base": "frozen chainB tree (C1 record) + patch_w8.py",
    "binary": sha(f"{out}/arm_c2w8_prepare"),
    "pre_patch_driver": pre_driver,
    "patched_sources": {
        "chainC2_jv_sieve.rs": sha(f"{c2}/src/cryptanalysis/jv_sieve.rs"),
        "chainC2_jv_extension_deferred_pair_dlp.rs": sha(f"{c2}/src/run50/jv_extension_deferred_pair_dlp.rs"),
        "chainC2_jv_sparse_markowitz.rs": sha(f"{c2}/src/cryptanalysis/jv_sparse_markowitz.rs"),
        "repo_jv_sparse_markowitz.rs": sha(f"{repo}/src/cryptanalysis/jv_sparse_markowitz.rs"),
        "chainC2_l1c1_cost_w8.rs": sha(f"{c2}/l1c1_cost_w8.rs"),
        "repo_l1c1_cost.rs": sha(f"{repo}/research/extension_ic_graph_20261115/leads-20261118/l1c1-cost/l1c1_cost.rs"),
    },
    "execution_patch_hashes": {
        "patch_w8.py": sha(f"{lane}/build/patch_w8.py"),
    },
}
json.dump(rec, open(f"{out}/build_record.json", "w"), indent=1)
print(json.dumps(rec, indent=1))
EOF
echo "build_c2: OK ($OUT/arm_c2w8_prepare)"