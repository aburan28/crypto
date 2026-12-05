#!/usr/bin/env bash
# runarm.sh BIN TAG IDX... : run counted arms (ARMS, default l1c1) on l1c1-cost frozen-run p1009 targets
# (read-only copies of their prepare outputs), outputs runs/tNNNN/<tag>-<arm>.*  DEV, not frozen.
# The F4_PRUNE, F4_PRUNE_CHECK, F4_PRUNE_SEED, F4_PRUNE_SHADOW and F4_BASIS_HASH values come from the
# caller's environment (F4_BASIS_HASH=1 means: write <tag>-<arm>.bhash.tsv). Each run writes
# <tag>-<arm>.run.json (REDTEAM F2): binary path and sha256, the F4_* values, argv, and the det/log sha256.
SP=/tmp/claude-0/-home-user/53beab17-35e6-5dd9-bf91-c8753a71ee81/scratchpad; D=$SP/nagao-nof4; SRC=$SP/l1c1-cost-run
BIN=$1; TAG=$2; shift 2; ARMS=${ARMS:-l1c1}; BSHA=$(sha256sum < "$BIN" | cut -c1-64); WANTHASH=${F4_BASIS_HASH:-}
for i in "$@"; do id=$(printf %04d "$i"); R=$D/runs/t$id; O=$SRC/out/t$id
  if [ ! -f "$R/quotient.json" ] || [ ! -f "$R/pipeline.summary.json" ] || [ ! -f "$R/dexact.jsonl" ]; then mkdir -p "$R"; cp "$O/pipeline.summary.json" "$O/quotient.json" "$R/"; zcat "$O/dexact.jsonl.gz" > "$R/dexact.jsonl"; fi
  pub=$SRC/targets/p1009/public-$id/public.json
  sha=$(sha256sum < "$pub" | cut -c1-64); want=$(awk -F'\t' 'NR==2{print $2}' "$O/target.primary.tsv"); [ "$sha" = "$want" ] || { echo "PUBLIC MISMATCH $i"; continue; }
  cs=$(awk -F'\t' 'NR==2{print $4}' "$O/target.primary.tsv")
  for a in $ARMS; do
    for ext in prof.jsonl det.json time.json run.json bhash.tsv; do f="$D/runs/t$id/$TAG-$a.$ext"; [ -e "$f" ] && rm -f -- "$f"; done
    if [ -n "${PROF:-}" ]; then export NAGAO_PROF=$R/$TAG-$a.prof.jsonl; else unset NAGAO_PROF; fi
    if [ -n "$WANTHASH" ]; then export F4_BASIS_HASH=$R/$TAG-$a.bhash.tsv; else unset F4_BASIS_HASH; fi
    flock "$SP/heavy.lock" "$BIN" arm "$pub" "$cs" "$cs" 8192 - "$R" "$a" 1 "$R/$TAG-$a" > "$R/$TAG-$a.log" 2>&1; rc=$?
    [ "$rc" = 0 ] || echo "FAIL $i $a"
    python3 -I - "$R/$TAG-$a" "$BIN" "$BSHA" "$rc" "$pub" "$cs" "$a" <<'PY'
import hashlib, json, os, sys
pre, b, bsha, rc, pub, cs, arm = sys.argv[1:]
h = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest() if os.path.exists(f) else None
env = {k: os.environ.get(k) for k in ("F4_PRUNE", "F4_PRUNE_CHECK", "F4_PRUNE_SEED", "F4_PRUNE_SHADOW", "F4_BASIS_HASH")}
json.dump({"schema": "nagao-nof4.devrun/v1", "pcc": "unverified", "binary": b, "binary_sha256": bsha, "exit": int(rc),
           "argv": [b, "arm", pub, cs, cs, "8192", "-", os.path.dirname(pre), arm, "1", pre], "env": env,
           "public_sha256": h(pub), "det_sha256": h(pre + ".det.json"), "log_sha256": h(pre + ".log"),
           "bhash_sha256": h(pre + ".bhash.tsv")}, open(pre + ".run.json", "w"), indent=1)
PY
  done
done
