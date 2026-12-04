#!/usr/bin/env bash
# relroots frozen runner (PROTOCOL.md). Usage: S1=<l1c1-cost run-1 scratch> S=<empty scratch> bash run.sh
set -uo pipefail
: "${S1:?}" "${S:?}"
LANE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); RUNS1="$LANE/../l1c1-cost/runs"
mkdir -p "$S" && [ -z "$(ls -A "$S")" ] || { echo "S must be empty"; exit 2; }
mkdir -p "$S/log" "$S/out"
die() { echo "STOP: $*" | tee -a "$S/log/stop.txt"; exit 1; }
(cd "$LANE" && sha256sum -c SOURCES.sha256 > "$S/log/sources.check") || die "lane sources differ from SOURCES.sha256"
A="$S1/bin/l1c1_cost_frozen"; GEN="$S1/bin/fresh-scaling-gen"
grep -q "$(sha256sum < "$A" | cut -c1-64) .*/l1c1_cost_frozen\$" "$RUNS1/build.log" || die "frozen binary differs from run-1 build.log"
grep -q "$(sha256sum < "$GEN" | cut -c1-64) .*/fresh-scaling-gen\$" "$RUNS1/build.log" || die "generator differs from run-1 build.log"
cat "$RUNS1"/RAW.sha256.part* > "$S/log/raw1.sha256"
(cd "$S1" && grep -E '  (out/t[0-9]{4}/pipeline\.summary\.json|targets/p1009/public-[0-9]{4}/public\.json)$' "$S/log/raw1.sha256" | sha256sum -c --quiet) || die "run-1 inputs differ from RAW.sha256"
timed() { local name=$1; shift; local TIMEFORMAT='%U %S %R'; { time "$@" > "$S/log/$name.out" 2> "$S/log/$name.err" ; } 2> "$S/log/$name.time"; }
SCRATCH="$S/build" OUT="$S/bin" bash "$LANE/build/build.sh" > "$S/log/build.out" 2> "$S/log/build.err" || die "build failed"
B="$S/bin/relroots_prepare"
NONCE=$(sed -n 's/^nonce=//p' "$RUNS1/nonce.txt")
cp "$S1/out/measured.txt" "$S/measured.txt"
# PC0: the patched binary with RELROOTS unset equals the frozen binary byte for byte, costs included (first 2 targets)
# per target: arms A (frozen) and B (RELROOTS=1); order A,B on even positions and B,A on odd
cmpdirs() { local x=$1 y=$2 f; for f in $(ls "$x"); do [ "$f" = pipeline.summary.json ] && continue; cmp -s "$x/$f" "$y/$f" || return 1; done
  python3 -I -c 'import json,sys
k=("phases","rank_checks","pipeline_wall_ns_practicality_only")
a,b=[{q:v for q,v in json.load(open(f)).items() if q not in k} for f in sys.argv[1:3]]
sys.exit(0 if a==b else 1)' "$x/pipeline.summary.json" "$y/pipeline.summary.json"; }
pos=0
while read -r i; do
  id=$(printf %04d "$i"); pub="$S1/targets/p1009/public-$id/public.json"; D="$S/out/t$id"; mkdir -p "$D/A" "$D/B"
  cs=$("$GEN" seed --nonce "$NONCE" --p 1009 --index "$i" --role l1c1-collect)
  if [ $((pos % 2)) = 0 ]; then order="A B"; else order="B A"; fi
  for arm in $order; do
    if [ "$arm" = A ]; then timed "t$id-A" "$A" prepare "$pub" "$cs" "$D/A" || die "arm A failed on t$id"
    else timed "t$id-B" env RELROOTS=1 "$B" prepare "$pub" "$cs" "$D/B" || die "arm B failed on t$id"; fi
  done
  cmpdirs "$D/A" "$D/B" || die "KILL-CORRECTNESS: arm B output differs from arm A on t$id"
  python3 -I -c 'import json,sys
def strip(o):
    if isinstance(o,dict): return {q:strip(v) for q,v in o.items() if not q.endswith("wall_ns") and q!="pipeline_wall_ns_practicality_only"}
    if isinstance(o,list): return [strip(v) for v in o]
    return o
a,b=[strip(json.load(open(f))) for f in sys.argv[1:3]]
sys.exit(0 if a==b else 1)' "$D/A/pipeline.summary.json" "$S1/out/t$id/pipeline.summary.json" || die "PC1: arm A does not reproduce run 1 on t$id"
  if [ "$pos" -lt 2 ]; then
    mkdir -p "$D/B0"; timed "t$id-B0" "$B" prepare "$pub" "$cs" "$D/B0" || die "PC0 run failed on t$id"
    cmpdirs "$D/A" "$D/B0" || die "PC0: patched binary without RELROOTS differs from frozen on t$id"
    python3 -I -c 'import json,sys
a,b=[json.load(open(f))["phases"] for f in sys.argv[1:3]]; sys.exit(0 if a==b else 1)' "$D/A/pipeline.summary.json" "$D/B0/pipeline.summary.json" || die "PC0: costs differ without RELROOTS on t$id"
  fi
  python3 -I -c 'import json,sys
out=[sys.argv[1]]
for arm in "AB":
    d=json.load(open(sys.argv[2]+"/"+arm+"/pipeline.summary.json"))
    ph={p["phase"]:int(p["diagnostic_priced_bitops"]) for p in d["phases"]}
    t=open(sys.argv[3]+"-"+arm+".time").read().split()
    out+= [str(ph["relations"]), str(sum(v for k,v in ph.items() if k!="descent")), str(ph["descent"]), d["pipeline_wall_ns_practicality_only"], str(round(float(t[0])+float(t[1]),3))]
out.append(d["public_sha256"])
print("\t".join(out))' "$i" "$D" "$S/log/t$id" >> "$S/out/results.tsv" || die "extract failed on t$id"
  for arm in A B B0; do [ -d "$D/$arm" ] && gzip -n -9 "$D/$arm"/*.jsonl 2>/dev/null; done; true
  pos=$((pos + 1)); echo "$pos t$id" > "$S/log/progress.txt"
done < "$S/measured.txt"
[ "$pos" = 128 ] || die "measured $pos targets, expected 128"
echo "pc0=pass" > "$S/out/controls.kv"; echo "pc1=pass" >> "$S/out/controls.kv"; echo "identity=pass" >> "$S/out/controls.kv"
python3 -I "$LANE/analyze.py" "$S/out/results.tsv" "$RUNS1/targets.tsv" "$S/out/analysis.json" || die "analysis failed"
cat "$S/out/analysis.json"
