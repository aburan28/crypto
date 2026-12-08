#!/usr/bin/env bash
# build_c3.sh — builds the C3 candidate binary (cube-root goal 3, cut C3).
#
#   arm_c3_prepare  the frozen chainB tree (chain + patch_facc.py +
#                   patch_stick.py, the C1 record's arm-B/C binary source)
#                   + patch_sharedbfast.py — the C recipe with SHAREDBFAST=1
#                   available. No bin change: the C3 arm needs no summary
#                   extension, and the frozen l1c1-cost lane's [[bin]] path
#                   is used as-is.
#
# The control binary is NOT rebuilt here: the C3 runner reuses the frozen
# arm_bc_prepare (hash-verified against the committed build record at run
# start — the C2 precedent).
#
# Usage: REPO=<worktree root> FROZEN_TREE=<frozen chainB mini23 dir> \
#        FROZEN_SIEVE_SHA=<committed chainB_jv_sieve.rs sha> \
#        SCRATCH=<dir> OUT=<dir> bash build_c3.sh
# Writes $OUT/arm_c3_prepare, $OUT/build_record.json.
set -euo pipefail
: "${REPO:?set REPO}" "${FROZEN_TREE:?set FROZEN_TREE}" "${FROZEN_SIEVE_SHA:?set FROZEN_SIEVE_SHA}" "${SCRATCH:?set SCRATCH}" "${OUT:?set OUT}"
LANE=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
mkdir -p "$SCRATCH" "$OUT"
export RUSTUP_TOOLCHAIN=${RUSTUP_TOOLCHAIN:-1.98.0}
export CARGO_INCREMENTAL=0

die() { echo "STOP: $*" | tee -a "$SCRATCH/build_c3.log" >&2; exit 1; }

# 1. integrity of the frozen tree + the lane pin.
ACTUAL=$(sha256sum "$FROZEN_TREE/src/cryptanalysis/jv_sieve.rs" | cut -d' ' -f1)
[ "$ACTUAL" = "$FROZEN_SIEVE_SHA" ] || die "frozen tree jv_sieve.rs differs from the committed build record ($ACTUAL != $FROZEN_SIEVE_SHA)"
(cd "$REPO/research/extension_ic_graph_20261115/leads-20261118/l1c1-cost" && sha256sum -c --quiet SOURCES.sha256) \
  || die "l1c1-cost lane sources differ from SOURCES.sha256"

# 2. pre-patch hashes (provenance)
PRE_DRIVER=$(sha256sum "$FROZEN_TREE/src/run50/jv_extension_deferred_pair_dlp.rs" | cut -d' ' -f1)
PRE_SIEVE="$ACTUAL"

# 3. the candidate tree + the patch
rm -rf "$SCRATCH/chainC3"
mkdir -p "$SCRATCH/chainC3"
cp -r "$FROZEN_TREE" "$SCRATCH/chainC3/mini23"
python3 -I "$LANE/build/patch_sharedbfast.py" "$SCRATCH/chainC3/mini23"

# 4. one build, frozen configuration
(cd "$SCRATCH/chainC3/mini23" && CARGO_TARGET_DIR="$SCRATCH/chainC3/cargo-target" \
  cargo build --offline --locked --release -j 4 --bins 2>&1 \
  | grep -E "^(error|warning)|^\s+-->|Finished|error\[" | head -60)
[ -f "$SCRATCH/chainC3/cargo-target/release/l1c1_cost" ] || die "build produced no binary"
cp "$SCRATCH/chainC3/cargo-target/release/l1c1_cost" "$OUT/arm_c3_prepare"

# 5. provenance record
python3 - "$SCRATCH" "$OUT" "$LANE" "$PRE_DRIVER" "$PRE_SIEVE" <<'EOF'
import hashlib, json, os, subprocess, sys
scratch, out, lane, pre_driver, pre_sieve = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5]
def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()
c3 = os.path.join(scratch, "chainC3", "mini23")
rec = {
    "toolchain": subprocess.run(["rustc", "+1.98.0", "--version"], capture_output=True, text=True).stdout.strip(),
    "base": "frozen chainB tree (C1 record) + patch_sharedbfast.py",
    "binary": sha(f"{out}/arm_c3_prepare"),
    "pre_patch_driver": pre_driver,
    "pre_patch_jv_sieve": pre_sieve,
    "patched_sources": {
        "chainC3_jv_sieve.rs": sha(f"{c3}/src/cryptanalysis/jv_sieve.rs"),
        "chainC3_jv_extension_deferred_pair_dlp.rs": sha(f"{c3}/src/run50/jv_extension_deferred_pair_dlp.rs"),
    },
    "execution_patch_hashes": {
        "patch_sharedbfast.py": sha(f"{lane}/build/patch_sharedbfast.py"),
    },
}
json.dump(rec, open(f"{out}/build_record.json", "w"), indent=1)
print(json.dumps(rec, indent=1))
EOF
echo "build_c3: OK ($OUT/arm_c3_prepare)"