#!/usr/bin/env bash
# build_exec.sh — builds the two binaries of the composition run.
#
#   arm_a_prepare  the frozen chain (build_chain.sh: fetch/assemble/overlay +
#                  the nine lane patches), frozen configuration, no F-acc,
#                  no STICK — the PC1 reproduction subject.
#   arm_bc_prepare chain tree + patch_facc.py + patch_stick.py — arms B (no
#                  STICK env) and C (STICK=1).
#
# Usage: REPO=<worktree root> SCRATCH=<dir> OUT=<dir> bash build_exec.sh
# Writes $OUT/arm_a_prepare, $OUT/arm_bc_prepare, $OUT/build_record.json.
set -euo pipefail
: "${REPO:?set REPO}" "${SCRATCH:?set SCRATCH}" "${OUT:?set OUT}"
LANE=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
mkdir -p "$OUT" "$SCRATCH"
export RUSTUP_TOOLCHAIN=${RUSTUP_TOOLCHAIN:-1.98.0}
export CARGO_INCREMENTAL=0

# NOTE: bash assigns command-prefix env vars left to right, so the child's
# OUT must reference a variable the reassignment does not touch.
BASE_SCRATCH="$SCRATCH"

# arm A: the frozen chain
REPO="$REPO" SCRATCH="$BASE_SCRATCH/chainA" OUT="$BASE_SCRATCH/binA" bash "$LANE/build/build_chain.sh" > "$OUT/build_chain.log" 2>&1 \
  || { tail -20 "$OUT/build_chain.log"; echo "STOP: chain build failed"; exit 1; }
cp "$BASE_SCRATCH/binA/arm_a_prepare" "$OUT/arm_a_prepare"

# arms B/C: chain tree + the two execution patches
rm -rf "$SCRATCH/chainB"
mkdir -p "$SCRATCH/chainB"
cp -r "$SCRATCH/chainA/mini23" "$SCRATCH/chainB/mini23"
python3 -I "$LANE/build/patch_facc.py" "$SCRATCH/chainB/mini23"
python3 -I "$LANE/build/patch_stick.py" "$SCRATCH/chainB/mini23"
(cd "$SCRATCH/chainB/mini23" && CARGO_TARGET_DIR="$SCRATCH/chainB/cargo-target" \
  cargo build --offline --locked --release -j 4 --bins 2>&1 | grep -E "^(error|warning)|Finished" | head -40)
cp "$SCRATCH/chainB/cargo-target/release/l1c1_cost" "$OUT/arm_bc_prepare"

# provenance record
python3 - "$SCRATCH" "$OUT" "$LANE" <<'EOF'
import hashlib, json, os, subprocess, sys
scratch, out, lane = sys.argv[1], sys.argv[2], sys.argv[3]
def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()
rec = {
    "toolchain": subprocess.run(["rustc", "+1.98.0", "--version"], capture_output=True, text=True).stdout.strip(),
    "binaries": {
        "arm_a_prepare": sha(f"{out}/arm_a_prepare"),
        "arm_bc_prepare": sha(f"{out}/arm_bc_prepare"),
    },
    "patched_sources": {
        "chainB_jv_sieve.rs": sha(f"{scratch}/chainB/mini23/src/cryptanalysis/jv_sieve.rs"),
        "chainA_jv_sieve.rs": sha(f"{scratch}/chainA/mini23/src/cryptanalysis/jv_sieve.rs"),
    },
    "execution_patch_hashes": {
        "patch_facc.py": sha(f"{lane}/build/patch_facc.py"),
        "patch_stick.py": sha(f"{lane}/build/patch_stick.py"),
    },
}
json.dump(rec, open(f"{out}/build_record.json", "w"), indent=1)
print(json.dumps(rec, indent=1))
EOF
echo "build_exec: OK"
