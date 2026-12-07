#!/usr/bin/env bash
# reconstruct_s1.sh — rebuild the l1c1-cost run-1 input tree from git-committed
# records, on any host, and verify it against the committed custody hashes.
#
# Usage: S1=<target dir> bash reconstruct_s1.sh
#
# Inputs (all committed, all hash-pinned):
#   ../l1c1-cost/runs/publics.jsonl   128 public instances, one JSON per line
#   ../l1c1-cost/runs/targets.tsv     128 primary rows, row i <-> public i
#   ../l1c1-cost/runs/nonce.txt       drand nonce for the collect seeds
#   ../l1c1-cost/runs/RAW.sha256.part*  hashes of targets/p1009/public-XXXX/public.json
#   ../fresh-scaling/gen/             the seed generator (source pinned in
#                                     ../l1c1-cost/SOURCES.sha256)
#
# Outputs:
#   $S1/targets/p1009/public-XXXX/public.json  (byte-exact jsonl lines, no
#       trailing newline; verified against RAW.sha256 and targets.tsv)
#   $S1/out/measured.txt                      target indices 0..127
#   $S1/bin/fresh-scaling-gen                 built from the pinned sources
#   $S1/log/reconstruct.json                  verification record
#
# The run-1 raw OUTPUT tree (per-target pipeline.summary.json) is not in git;
# the frozen protocol's PC1 gate uses the qsplit run's committed results.tsv
# instead (lineage-map/PROTOCOL.md section 3), so no run-1 outputs are needed.
set -euo pipefail
: "${S1:?set S1}"
LANE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
RUNS1="$LANE/../l1c1-cost/runs"
GENSRC="$LANE/../fresh-scaling/gen"
export RUSTUP_TOOLCHAIN=${RUSTUP_TOOLCHAIN:-1.98.0}
export CARGO_INCREMENTAL=0

mkdir -p "$S1/targets/p1009" "$S1/out" "$S1/bin" "$S1/log"

# 1. verify the generator sources against the l1c1-cost pin
(cd "$LANE/../l1c1-cost" && grep "fresh-scaling/gen" SOURCES.sha256 > "$S1/log/gen_sources.sha256")
python3 - "$LANE" "$S1" <<'EOF'
import hashlib, sys
lane, s1 = sys.argv[1], sys.argv[2]
bad = 0
n = 0
for line in open(f"{lane}/../l1c1-cost/SOURCES.sha256"):
    if "fresh-scaling/gen" not in line:
        continue
    h, p = line.split("  ", 1)
    # path is relative to l1c1-cost: ../fresh-scaling/gen/...
    import os
    full = os.path.normpath(os.path.join(lane, "..", "l1c1-cost", p.strip()))
    got = hashlib.sha256(open(full, "rb").read()).hexdigest()
    n += 1
    if got != h:
        bad += 1
        print(f"MISMATCH {p}: {got} != {h}")
print(f"gen sources: {n} checked, {bad} mismatched")
sys.exit(1 if bad else 0)
EOF

# 2. reconstruct public.json files and measured.txt; verify against RAW + targets.tsv
python3 - "$RUNS1" "$S1" <<'EOF'
import hashlib, json, os, subprocess, sys
runs1, s1 = sys.argv[1], sys.argv[2]
lines = [l for l in open(f"{runs1}/publics.jsonl").read().split("\n") if l.strip()]
assert len(lines) == 128, len(lines)
rows = [l.rstrip("\n").split("\t") for l in open(f"{runs1}/targets.tsv") if l.startswith("primary")]
assert len(rows) == 128, len(rows)
raw = subprocess.run(["cat"] + [f"{runs1}/RAW.sha256.part{i:02d}" for i in range(14)],
                     capture_output=True, text=True).stdout
rawmap = {}
for l in raw.split("\n"):
    if "/public.json" in l and " targets/p1009/public-" in l:
        h, p = l.split("  ", 1)
        rawmap[p.strip()] = h
ok_t = ok_r = 0
for i, l in enumerate(lines):
    b = l.encode()
    h = hashlib.sha256(b).hexdigest()
    if rows[i][1] == h:
        ok_t += 1
    d = f"{s1}/targets/p1009/public-{i:04d}"
    os.makedirs(d, exist_ok=True)
    with open(f"{d}/public.json", "wb") as f:
        f.write(b)  # byte-exact: no trailing newline
    if rawmap.get(f"targets/p1009/public-{i:04d}/public.json") == h:
        ok_r += 1
assert ok_t == 128 and ok_r == 128, (ok_t, ok_r)
with open(f"{s1}/out/measured.txt", "w") as f:
    f.write("".join(f"{i}\n" for i in range(128)))
rec = {"publics": 128, "targets_tsv_match": ok_t, "raw_sha256_match": ok_r,
       "measured": "0..127"}
json.dump(rec, open(f"{s1}/log/reconstruct_inputs.json", "w"), indent=1)
print(f"reconstructed 128 public.json files; targets.tsv match {ok_t}/128; RAW.sha256 match {ok_r}/128")
EOF

# 3. build the pinned seed generator
(cd "$GENSRC" && CARGO_TARGET_DIR="$S1/cargo-target" cargo build --offline --locked --release 2>&1 | tail -2)
cp "$S1/cargo-target/release/fresh-scaling-gen" "$S1/bin/fresh-scaling-gen"
sha256sum "$S1/bin/fresh-scaling-gen" > "$S1/log/gen_binary.sha256"

# 4. seed-derivation sanity (deterministic; the frozen PC1 gate is the real check)
NONCE=$(sed -n 's/^nonce=//p' "$RUNS1/nonce.txt")
"$S1/bin/fresh-scaling-gen" seed --nonce "$NONCE" --p 1009 --index 0 --role l1c1-collect > "$S1/log/seed_t0000.txt"
echo "reconstruct_s1: OK (S1=$S1)"
