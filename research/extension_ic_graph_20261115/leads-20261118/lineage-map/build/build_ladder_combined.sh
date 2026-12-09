#!/usr/bin/env bash
# build_ladder_combined.sh — the exponent ladder's instrument (cube-root
# goal 3, conductor T-65; ladder/amendment-combined/AMENDMENT.md).
#
#   arm_ladder_combined  the combined recipe (C1+C2+C3: the frozen chainB
#                        tree + patch_w8.py + patch_sharedbfast.py) with the
#                        frozen ladder instrument (ladder/build/patch_ladder.py's
#                        two substitutions) applied to the w8 bin copy — the
#                        prepare driver runs off p=1009 at the ladder sizes.
#
# Frozen build (no --features counted), matching build_combined.sh and
# ladder/build/build.sh — the build the combined verdict (PR #7333) and C2
# (PR #7242/#7261) were measured on. The counted phase metrics come from the
# jv_bitops hooks (enabled by the prepare driver), independent of that
# feature.
#
# Usage: REPO=<worktree root> FROZEN_TREE=<frozen chainB mini23 dir> \
#        FROZEN_SIEVE_SHA=<committed chainB_jv_sieve.rs sha> \
#        SCRATCH=<dir> OUT=<dir> bash build_ladder_combined.sh
# Writes $OUT/arm_ladder_combined, $OUT/build_record.json.
set -euo pipefail
: "${REPO:?set REPO}" "${FROZEN_TREE:?set FROZEN_TREE}" "${FROZEN_SIEVE_SHA:?set FROZEN_SIEVE_SHA}" "${SCRATCH:?set SCRATCH}" "${OUT:?set OUT}"
LANE=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
LEADS=$(cd "$LANE/.." && pwd)
L1C1="$LEADS/l1c1-cost"
LADDER="$LEADS/ladder"
mkdir -p "$SCRATCH" "$OUT"
export RUSTUP_TOOLCHAIN=${RUSTUP_TOOLCHAIN:-1.98.0}
export CARGO_INCREMENTAL=0

die() { echo "STOP: $*" | tee -a "$SCRATCH/build_ladder_combined.log" >&2; exit 1; }

# 1. integrity of the frozen tree + the lane pins.
ACTUAL=$(sha256sum "$FROZEN_TREE/src/cryptanalysis/jv_sieve.rs" | cut -d' ' -f1)
[ "$ACTUAL" = "$FROZEN_SIEVE_SHA" ] || die "frozen tree jv_sieve.rs differs from the committed build record ($ACTUAL != $FROZEN_SIEVE_SHA)"
(cd "$L1C1" && sha256sum -c --quiet SOURCES.sha256) || die "l1c1-cost lane sources differ from SOURCES.sha256"

# 2. pre-patch hashes (provenance)
PRE_DRIVER=$(sha256sum "$FROZEN_TREE/src/run50/jv_extension_deferred_pair_dlp.rs" | cut -d' ' -f1)
PRE_SIEVE="$ACTUAL"

# 3. the combined tree + the patches (the build_combined.sh round order:
#    w8 then sharedbfast; the anchors are disjoint).
rm -rf "$SCRATCH/chainCB-ladder"
mkdir -p "$SCRATCH/chainCB-ladder"
cp -r "$FROZEN_TREE" "$SCRATCH/chainCB-ladder/mini23"
python3 -I "$LANE/build/patch_w8.py" "$SCRATCH/chainCB-ladder/mini23" "$REPO"
python3 -I "$LANE/build/patch_sharedbfast.py" "$SCRATCH/chainCB-ladder/mini23"

# 4. the ladder instrument on the w8 bin copy: patch_ladder.py's two exact
#    substitutions (the p!=1009 guard -> p>2039; b_count Some -> None), then
#    repoint the package [[bin]] from the w8 copy to the ladder copy. The w8
#    copy's #[path] to ffield.rs is already absolute (patch_w8.py rewrote it),
#    so no ffield.rs copy is needed.
python3 -I "$LADDER/build/patch_ladder.py" \
  "$SCRATCH/chainCB-ladder/mini23/l1c1_cost_w8.rs" \
  "$SCRATCH/chainCB-ladder/mini23/l1c1_cost_ladder.rs"
sed -i 's#^path = "l1c1_cost_w8.rs"$#path = "l1c1_cost_ladder.rs"#' "$SCRATCH/chainCB-ladder/mini23/Cargo.toml"
grep -q '^path = "l1c1_cost_ladder.rs"$' "$SCRATCH/chainCB-ladder/mini23/Cargo.toml" || die "Cargo.toml not re-pointed to the ladder driver"

# 5. one build, frozen configuration (no --features counted)
(cd "$SCRATCH/chainCB-ladder/mini23" && CARGO_TARGET_DIR="$SCRATCH/chainCB-ladder/cargo-target" \
  cargo build --offline --locked --release -j 4 --bins 2>&1 \
  | grep -E "^(error|warning)|^\s+-->|Finished|error\[" | head -60)
[ -f "$SCRATCH/chainCB-ladder/cargo-target/release/l1c1_cost" ] || die "build produced no binary"
cp "$SCRATCH/chainCB-ladder/cargo-target/release/l1c1_cost" "$OUT/arm_ladder_combined"

# 6. provenance record
python3 - "$SCRATCH" "$OUT" "$LANE" "$REPO" "$LADDER" "$PRE_DRIVER" "$PRE_SIEVE" <<'EOF'
import hashlib, json, os, subprocess, sys
scratch, out, lane, repo, ladder, pre_driver, pre_sieve = sys.argv[1:8]
def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()
cb = os.path.join(scratch, "chainCB-ladder", "mini23")
rec = {
    "toolchain": subprocess.run(["rustc", "+1.98.0", "--version"], capture_output=True, text=True).stdout.strip(),
    "base": "frozen chainB tree (C1 record) + patch_w8.py + patch_sharedbfast.py + ladder patch_ladder.py on the w8 bin copy",
    "build": "frozen (no --features counted), matching build_combined.sh + ladder/build/build.sh",
    "binary": sha(f"{out}/arm_ladder_combined"),
    "pre_patch_driver": pre_driver,
    "pre_patch_jv_sieve": pre_sieve,
    "patched_sources": {
        "chainCB_ladder_jv_sieve.rs": sha(f"{cb}/src/cryptanalysis/jv_sieve.rs"),
        "chainCB_ladder_jv_extension_deferred_pair_dlp.rs": sha(f"{cb}/src/run50/jv_extension_deferred_pair_dlp.rs"),
        "chainCB_ladder_jv_sparse_markowitz.rs": sha(f"{cb}/src/cryptanalysis/jv_sparse_markowitz.rs"),
        "chainCB_ladder_l1c1_cost_ladder.rs": sha(f"{cb}/l1c1_cost_ladder.rs"),
    },
    "execution_patch_hashes": {
        "patch_w8.py": sha(f"{lane}/build/patch_w8.py"),
        "patch_sharedbfast.py": sha(f"{lane}/build/patch_sharedbfast.py"),
        "patch_ladder.py": sha(f"{ladder}/build/patch_ladder.py"),
    },
}
json.dump(rec, open(f"{out}/build_record.json", "w"), indent=1)
print(json.dumps(rec, indent=1))
EOF
echo "build_ladder_combined: OK ($OUT/arm_ladder_combined)"