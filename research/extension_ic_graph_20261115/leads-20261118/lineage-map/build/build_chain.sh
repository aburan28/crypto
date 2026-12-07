#!/usr/bin/env bash
# build_chain.sh — rebuild the arm-A configuration tree on any host.
#
# The frozen chain (relroots -> frobsplit -> invtab -> fdsq -> lasmall ->
# divlead -> quadtab -> fqkara -> qsplit, per each lane's build.sh) hard-codes
# /home/user/crypto in three helpers (l1-steps-2-3/build/fetch.sh,
# assemble.py; l1c1-cost/build/overlay_counted.py) — the runner defect the
# 2026-12-04 07:30 audit recorded. /home/user cannot be created on this host,
# so this script copies the three helpers into $SCRATCH/tooling with the repo
# root substituted. The frozen scripts in the repo are NOT modified (evidence
# preservation); the substitution is recorded in $OUT/build_record.json.
#
# Usage: REPO=<worktree root> SCRATCH=<dir> OUT=<dir> bash build_chain.sh
#
# Outputs:
#   $OUT/arm_a_prepare            the chain binary (frozen configuration, no
#                                 `counted` feature, exactly as the sibling
#                                 lanes' build.sh build it)
#   $OUT/build_record.json        helper substitutions, patched-source hashes,
#                                 binary hash, toolchain
set -euo pipefail
: "${REPO:?set REPO}" "${SCRATCH:?set SCRATCH}" "${OUT:?set OUT}"
LANE=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
LEADS=$(cd "$LANE/.." && pwd)
STEPS="$LEADS/l1-steps-2-3"
L1C1="$LEADS/l1c1-cost"
export RUSTUP_TOOLCHAIN=${RUSTUP_TOOLCHAIN:-1.98.0}
export CARGO_TARGET_DIR=${CARGO_TARGET_DIR:-$SCRATCH/cargo-target}
export CARGO_INCREMENTAL=0
mkdir -p "$SCRATCH" "$OUT" "$SCRATCH/tooling"

die() { echo "STOP: $*" | tee -a "$SCRATCH/build_chain.log" >&2; exit 1; }

# 1. verify every lane's pinned sources that this chain touches
for d in relroots frobsplit invtab fdsq lasmall divlead quadtab fqkara qsplit l1c1-cost; do
  if [ -f "$LEADS/$d/SOURCES.sha256" ]; then
    (cd "$LEADS/$d" && sha256sum -c --quiet SOURCES.sha256) \
      || die "$d lane sources differ from SOURCES.sha256"
  fi
done
# the lineage-map lane's own pin (covers the cited sources of the map)
(cd "$LANE" && sha256sum -c --quiet SOURCES.sha256) || die "lineage-map SOURCES differ"

# 2. path-fixed helper copies (recorded, not in-place edits)
sed "s#/home/user/crypto#$REPO#g" "$STEPS/build/fetch.sh" > "$SCRATCH/tooling/fetch.sh"
sed "s#/home/user/crypto#$REPO#g" "$STEPS/build/assemble.py" > "$SCRATCH/tooling/assemble.py"
sed "s#/home/user/crypto#$REPO#g" "$L1C1/build/overlay_counted.py" > "$SCRATCH/tooling/overlay_counted.py"
cp "$STEPS/build/extract_helper.py" "$SCRATCH/tooling/extract_helper.py"
chmod +x "$SCRATCH/tooling/fetch.sh"
grep -q "/home/user/crypto" "$SCRATCH/tooling/fetch.sh" "$SCRATCH/tooling/assemble.py" "$SCRATCH/tooling/overlay_counted.py" \
  && die "path substitution incomplete" || true

# 3. the frozen chain, in the sibling lanes' order
bash "$SCRATCH/tooling/fetch.sh" 2>&1 | tail -1
python3 -I "$SCRATCH/tooling/assemble.py" "$SCRATCH"
python3 -I "$SCRATCH/tooling/overlay_counted.py" "$SCRATCH"
python3 -I "$LEADS/relroots/build/patch_relroots.py" "$SCRATCH"
python3 -I "$LEADS/frobsplit/build/patch_frobsplit.py" "$SCRATCH/mini23"
python3 -I "$LEADS/invtab/build/patch_invtab.py" "$SCRATCH/mini23"
python3 -I "$LEADS/fdsq/build/patch_fdsq.py" "$SCRATCH/mini23"
python3 -I "$LEADS/lasmall/build/patch_lasmall.py" "$SCRATCH/mini23"
python3 -I "$LEADS/divlead/build/patch_divlead.py" "$SCRATCH/mini23"
python3 -I "$LEADS/quadtab/build/patch_quadtab.py" "$SCRATCH/mini23"
python3 -I "$LEADS/fqkara/build/patch_fqkara.py" "$SCRATCH/mini23"
python3 -I "$LEADS/qsplit/build/patch_qsplit.py" "$SCRATCH/mini23"
sed "s#LANE#$L1C1#g" "$L1C1/build/Cargo.toml.in" > "$SCRATCH/mini23/Cargo.toml"
cp "$STEPS/build/Cargo.lock" "$SCRATCH/mini23/Cargo.lock"

# 4. one build, frozen configuration, -j 1 exactly as the sibling build.sh
(cd "$SCRATCH/mini23" && cargo build --offline --locked --release -j 1 --bins 2>&1 \
  | grep -E "^(error|warning)|^\s+-->|Finished|error\[" | head -80)
[ -f "$CARGO_TARGET_DIR/release/l1c1_cost" ] || die "build produced no binary"
cp "$CARGO_TARGET_DIR/release/l1c1_cost" "$OUT/arm_a_prepare"

# 5. build record
python3 - "$SCRATCH" "$OUT" "$REPO" <<'EOF'
import hashlib, json, os, subprocess, sys
scratch, out, repo = sys.argv[1], sys.argv[2], sys.argv[3]
def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()
mini = os.path.join(scratch, "mini23")
rec = {
    "repo": repo,
    "toolchain": subprocess.run(["rustc", "+1.98.0", "--version"], capture_output=True, text=True).stdout.strip(),
    "helper_substitutions": ["fetch.sh", "assemble.py", "overlay_counted.py"],
    "patched_sources": {
        "jv_sieve.rs": sha(os.path.join(mini, "src/cryptanalysis/jv_sieve.rs")),
        "jv_cover.rs": sha(os.path.join(mini, "src/cryptanalysis/jv_cover.rs")),
        "jv_sparse_kernel.rs": sha(os.path.join(mini, "src/run50/jv_sparse_kernel.rs")),
        "jv_extension_deferred_pair_dlp.rs": sha(os.path.join(mini, "src/run50/jv_extension_deferred_pair_dlp.rs")),
    },
    "binary": sha(os.path.join(out, "arm_a_prepare")),
}
json.dump(rec, open(os.path.join(out, "build_record.json"), "w"), indent=1)
print(json.dumps(rec, indent=1))
EOF
echo "build_chain: OK ($OUT/arm_a_prepare)"
