#!/usr/bin/env bash
# qsplit frozen runner (PROTOCOL.md).
# Usage: S1=<l1c1-cost run-1 scratch> SF=<fqkara run scratch> S=<empty scratch> bash run.sh
set -uo pipefail
: "${S1:?}" "${SF:?}" "${S:?}"
LANE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); RUNS1="$LANE/../l1c1-cost/runs"; RRUN="$LANE/../relroots/runs"; FRUN="$LANE/../fqkara/runs"
mkdir -p "$S" && [ -z "$(ls -A "$S")" ] || { echo "S must be empty"; exit 2; }
mkdir -p "$S/log" "$S/out"
die() { echo "STOP: $*" | tee -a "$S/log/stop.txt"; exit 1; }
(cd "$LANE" && sha256sum -c SOURCES.sha256 > "$S/log/sources.check") || die "lane sources differ from SOURCES.sha256"
A="$SF/bin/fqkara_prepare"; GEN="$S1/bin/fresh-scaling-gen"
grep -q "^$(sha256sum < "$A" | cut -c1-64) .*/fqkara_prepare\$" "$FRUN/build.out" || die "arm A binary differs from fqkara runs/build.out"
grep -q "$(sha256sum < "$GEN" | cut -c1-64) .*/fresh-scaling-gen\$" "$RUNS1/build.log" || die "generator differs from run-1 build.log"
cat "$RUNS1"/RAW.sha256.part* > "$S/log/raw1.sha256"
(cd "$S1" && grep -E '  (out/t[0-9]{4}/pipeline\.summary\.json|targets/p1009/public-[0-9]{4}/public\.json)$' "$S/log/raw1.sha256" | sha256sum -c --quiet) || die "run-1 inputs differ from RAW.sha256"
timed() { local name=$1; shift; local TIMEFORMAT='%U %S %R'; { time "$@" > "$S/log/$name.out" 2> "$S/log/$name.err" ; } 2> "$S/log/$name.time"; }
SCRATCH="$S/build" OUT="$S/bin" bash "$LANE/build/build.sh" > "$S/log/build.out" 2> "$S/log/build.err" || die "build failed"
B="$S/bin/qsplit_prepare"
NONCE=$(sed -n 's/^nonce=//p' "$RUNS1/nonce.txt")
cp "$S1/out/measured.txt" "$S/measured.txt"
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
    if [ "$arm" = A ]; then timed "t$id-A" env RELROOTS=1 FROBSPLIT=1 INVTAB=1 FDSQ=1 LASMALL=1 DIVLEAD=1 QUADTAB=1 FQKARA=1 "$A" prepare "$pub" "$cs" "$D/A" || die "arm A failed on t$id"
    else timed "t$id-B" env RELROOTS=1 FROBSPLIT=1 INVTAB=1 FDSQ=1 LASMALL=1 DIVLEAD=1 QUADTAB=1 FQKARA=1 QSPLIT=1 DEGSKIP=1 "$B" prepare "$pub" "$cs" "$D/B" || die "arm B failed on t$id"; fi
  done
  cmpdirs "$D/A" "$D/B" || die "KILL-CORRECTNESS: arm B output differs from arm A on t$id"
  # RANK: the rank checks are equal in full except wall-clock fields (qsplit changes only how F_p polynomial powers are computed and skips work that yields no line)
  python3 -I -c 'import json,sys
def strip(o):
    if isinstance(o,dict): return {q:strip(v) for q,v in o.items() if not q.endswith("wall_ns")}
    if isinstance(o,list): return [strip(v) for v in o]
    return o
a,b=[strip(json.load(open(f))["rank_checks"]) for f in sys.argv[1:3]]
sys.exit(0 if a==b else 1)' "$D/A/pipeline.summary.json" "$D/B/pipeline.summary.json" || die "KILL-RANK: rank checks differ on t$id"
  # PC1: arm A reproduces run 1's summary (costs and timings removed) and the fqkara run's committed arm B costs
  python3 -I -c 'import json,sys
def strip(o):
    if isinstance(o,dict): return {q:strip(v) for q,v in o.items() if not q.endswith("wall_ns") and q not in ("phases","rank_checks","pipeline_wall_ns_practicality_only")}
    if isinstance(o,list): return [strip(v) for v in o]
    return o
a,b=[strip(json.load(open(f))) for f in sys.argv[1:3]]
if a!=b: sys.exit(1)
d=json.load(open(sys.argv[1])); ph={p["phase"]:int(p["diagnostic_priced_bitops"]) for p in d["phases"]}
got=[ph["relations"], sum(v for k,v in ph.items() if k!="descent"), ph["descent"]]
row=[l.rstrip("\n").split("\t") for l in open(sys.argv[3]) if l.split("\t")[0]==sys.argv[4]]
sys.exit(0 if len(row)==1 and [int(x) for x in row[0][6:9]]==got else 1)' "$D/A/pipeline.summary.json" "$S1/out/t$id/pipeline.summary.json" "$FRUN/results.tsv" "$i" || die "PC1: arm A does not reproduce run 1 / the fqkara run on t$id"
  if [ "$pos" -lt 2 ]; then
    mkdir -p "$D/B0"; timed "t$id-B0" env RELROOTS=1 FROBSPLIT=1 INVTAB=1 FDSQ=1 LASMALL=1 DIVLEAD=1 QUADTAB=1 FQKARA=1 "$B" prepare "$pub" "$cs" "$D/B0" || die "PC0 run failed on t$id"
    cmpdirs "$D/A" "$D/B0" || die "PC0: patched binary without QSPLIT/DEGSKIP differs from arm A on t$id"
    python3 -I -c 'import json,sys
a,b=[json.load(open(f))["phases"] for f in sys.argv[1:3]]; sys.exit(0 if a==b else 1)' "$D/A/pipeline.summary.json" "$D/B0/pipeline.summary.json" || die "PC0: costs differ without QSPLIT/DEGSKIP on t$id"
  fi
  python3 -I -c 'import json,sys
out=[sys.argv[1]]
for arm in "AB":
    d=json.load(open(sys.argv[2]+"/"+arm+"/pipeline.summary.json"))
    ph={p["phase"]:int(p["diagnostic_priced_bitops"]) for p in d["phases"]}
    t=open(sys.argv[3]+"-"+arm+".time").read().split()
    out+= [str(ph["relations"]), str(sum(v for k,v in ph.items() if k!="descent")), str(ph["descent"]), d["pipeline_wall_ns_practicality_only"], str(round(float(t[0])+float(t[1]),3))]
out.append(d["public_sha256"])
for arm in "AB":
    d=json.load(open(sys.argv[2]+"/"+arm+"/pipeline.summary.json"))
    out.append(str({p["phase"]:int(p["diagnostic_priced_bitops"]) for p in d["phases"]}["linear_algebra"]))
print("\t".join(out))' "$i" "$D" "$S/log/t$id" >> "$S/out/results.tsv" || die "extract failed on t$id"
  for arm in A B B0; do [ -d "$D/$arm" ] && gzip -n -9 "$D/$arm"/*.jsonl 2>/dev/null; done; true
  pos=$((pos + 1)); echo "$pos t$id" > "$S/log/progress.txt"
done < "$S/measured.txt"
[ "$pos" = 128 ] || die "measured $pos targets, expected 128"
echo "pc0=pass" > "$S/out/controls.kv"; echo "pc1=pass" >> "$S/out/controls.kv"; echo "identity=pass" >> "$S/out/controls.kv"; echo "rank=pass" >> "$S/out/controls.kv"
python3 -I "$LANE/analyze.py" "$S/out/results.tsv" "$RUNS1/targets.tsv" "$RRUN/results.tsv" "$S/out/analysis.json" || die "analysis failed"
cat "$S/out/analysis.json"
