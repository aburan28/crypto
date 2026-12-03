#!/usr/bin/env bash
# runarm.sh BIN TAG IDX... : run counted arms (ARMS, default l1c1) on l1c1-cost frozen-run p1009 targets
# (read-only copies of their prepare outputs), outputs runs/tNNNN/<tag>-<arm>.*  DEV, not frozen.
SP=/tmp/claude-0/-home-user/53beab17-35e6-5dd9-bf91-c8753a71ee81/scratchpad; D=$SP/nagao-nof4; SRC=$SP/l1c1-cost-run
BIN=$1; TAG=$2; shift 2; ARMS=${ARMS:-l1c1}
for i in "$@"; do id=$(printf %04d "$i"); R=$D/runs/t$id; O=$SRC/out/t$id
  if [ ! -f "$R/quotient.json" ]; then mkdir -p "$R"; cp "$O/pipeline.summary.json" "$O/quotient.json" "$R/"; zcat "$O/dexact.jsonl.gz" > "$R/dexact.jsonl"; fi
  pub=$SRC/targets/p1009/public-$id/public.json
  sha=$(sha256sum < "$pub" | cut -c1-64); want=$(awk -F'\t' 'NR==2{print $2}' "$O/target.primary.tsv"); [ "$sha" = "$want" ] || { echo "PUBLIC MISMATCH $i"; continue; }
  cs=$(awk -F'\t' 'NR==2{print $4}' "$O/target.primary.tsv")
  for a in $ARMS; do
    for ext in prof.jsonl det.json time.json; do f="$D/runs/t$id/$TAG-$a.$ext"; [ -e "$f" ] && rm -f -- "$f"; done
    if [ -n "${PROF:-}" ]; then export NAGAO_PROF=$R/$TAG-$a.prof.jsonl; else unset NAGAO_PROF; fi
    flock "$SP/heavy.lock" "$BIN" arm "$pub" "$cs" "$cs" 8192 - "$R" "$a" 1 "$R/$TAG-$a" > "$R/$TAG-$a.log" 2>&1 || echo "FAIL $i $a"
  done
done
