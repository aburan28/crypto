#!/usr/bin/env bash
# lineage-map C3 runner (PROTOCOL.md §3-§6 + H3; the C2 runner's pattern).
#
# Usage: S1=<reconstructed run-1 tree> SCRATCH=<dir> OUT=<fresh dir> REPO=<worktree root> bash run_c3.sh
#
# Two arms per target (128, indices from $S1/out/measured.txt), rotating
# order: K (control: the frozen arm_bc_prepare binary — hash-verified against
# the committed runs/frozen-20261207 build record — C recipe, STICK=1) and W
# (candidate: arm_c3_prepare, C recipe + SHAREDBFAST=1 — batched with C1 per
# H3). Gates: REPRODUCE (K's counted values == the frozen C rows), IDENTITY
# (W's dexact + quotient byte-identical to K's — the mechanism must be a pure
# computation optimization), NONCOST (summaries equal minus
# phases/rank_checks/wall), RANK (rank_checks equal, wall-stripped), and the
# built-in controls: the LA phase and the descent phase equal per target
# (C3 touches neither). Analysis: exec_analyze_c3.rs, primary R_relations
# with the frozen decision rule, paired cluster bootstrap seed 20261223+6 =
# 20261229 (frozen before the run; the protocol's C3 prediction is
# R_relations ≈ 0.99-1.00 — an honest near-null result is a valid outcome).
set -uo pipefail
: "${S1:?}" "${SCRATCH:?}" "${OUT:?}" "${REPO:?}"
LANE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); LEADS=$(cd "$LANE/.." && pwd)
RUNS1="$LEADS/l1c1-cost/runs"
FROZEN="$LANE/runs/frozen-20261207"
BOOTSTRAP_SEED=20261229
CONTROL_SHA=5d24a54d6969e4cae431726bc4f4f9430bb77192fd270f09b9fec61474dd9897
FL10="RELROOTS=1 FROBSPLIT=1 INVTAB=1 FDSQ=1 LASMALL=1 DIVLEAD=1 QUADTAB=1 FQKARA=1 QSPLIT=1 DEGSKIP=1 STICK=1"

mkdir -p "$OUT"
[ -e "$OUT/out/results.tsv" ] && { echo "STOP: OUT is not fresh ($OUT/out/results.tsv exists)"; exit 2; }
mkdir -p "$OUT/log" "$OUT/out"
die() { echo "STOP: $*" | tee -a "$OUT/log/stop.txt"; exit 1; }

# 0. provenance
[ -f "$S1/log/reconstruct_inputs.json" ] || die "S1 not reconstructed (run reconstruct_s1.sh)"
grep -q '"raw_sha256_match": 128' "$S1/log/reconstruct_inputs.json" || die "S1 inputs not hash-verified"
[ -f "$FROZEN/results.tsv" ] || die "frozen C1 record missing"
GEN="$S1/bin/fresh-scaling-gen"
[ -x "$GEN" ] || die "seed generator missing at $GEN"

# 1. binaries: the control is the frozen bit-identical one; the candidate is
#    this round's build (hash recorded in its build_record.json).
K="$SCRATCH/bin/arm_bc_prepare"; W="$SCRATCH/bin/arm_c3_prepare"
[ -x "$K" ] && [ -x "$W" ] || die "binaries missing (control: $K, candidate: $W)"
KSHA=$(sha256sum "$K" | cut -d' ' -f1)
[ "$KSHA" = "$CONTROL_SHA" ] || die "control binary hash differs from the frozen record ($KSHA != $CONTROL_SHA)"
WSHA=$(sha256sum "$W" | cut -d' ' -f1)
WREC_SHA=$(python3 -c "import json;print(json.load(open('$SCRATCH/bin/build_record.json'))['binary'])")
[ "$WSHA" = "$WREC_SHA" ] || die "candidate binary hash differs from its build record ($WSHA != $WREC_SHA)"
rustc --edition 2021 -O -C overflow-checks=on -o "$OUT/out/exec_analyze_c3" "$LANE/exec_analyze_c3.rs" \
  || die "exec_analyze_c3 compile failed"

timed() { local name=$1; shift; local TIMEFORMAT='%U %S %R'; { time "$@" > "$OUT/log/$name.out" 2> "$OUT/log/$name.err"; } 2> "$OUT/log/$name.time"; }

# REPRODUCE: K's counted values == the frozen C rows
# (frozen results.tsv: col 13 rel_C, 14 front_C, 15 desc_C, 16 la_C, 19 sha).
reproduce() { python3 -I -c '
import json,sys
d=json.load(open(sys.argv[1]+"/pipeline.summary.json"))
ph={p["phase"]:int(p["diagnostic_priced_bitops"]) for p in d["phases"]}
row=[l.rstrip("\n").split("\t") for l in open(sys.argv[2]) if l.split("\t")[0]==sys.argv[3]]
if len(row)!=1: sys.exit(1)
r=row[0]
ok=(int(r[13])==ph["relations"] and int(r[14])==sum(ph.values())-ph["descent"]
    and int(r[15])==ph["descent"] and int(r[16])==ph["linear_algebra"]
    and r[19]==d.get("public_sha256"))
sys.exit(0 if ok else 1)' "$1" "$FROZEN/results.tsv" "$2"; }

# NONCOST: summaries equal minus phases/rank_checks/wall.
noncost() { python3 -I -c '
import json,sys
k=("phases","rank_checks","pipeline_wall_ns_practicality_only")
a,b=[{q:v for q,v in json.load(open(f)).items() if q not in k} for f in sys.argv[1:3]]
sys.exit(0 if a==b else 1)' "$1/pipeline.summary.json" "$2/pipeline.summary.json"; }

# RANK: rank_checks equal, wall-stripped.
rankeq() { python3 -I -c '
import json,sys
def strip(o):
    if isinstance(o,dict): return {q:strip(v) for q,v in o.items() if not q.endswith("wall_ns")}
    if isinstance(o,list): return [strip(v) for v in o]
    return o
a,b=[strip(json.load(open(f))["rank_checks"]) for f in sys.argv[1:3]]
sys.exit(0 if a==b else 1)' "$1/pipeline.summary.json" "$2/pipeline.summary.json"; }

# Built-in controls: the LA phase and the descent phase equal per target.
phasecontrols() { python3 -I -c '
import json,sys
a=json.load(open(sys.argv[1]+"/pipeline.summary.json"))
b=json.load(open(sys.argv[2]+"/pipeline.summary.json"))
pa={p["phase"]:int(p["diagnostic_priced_bitops"]) for p in a["phases"]}
pb={p["phase"]:int(p["diagnostic_priced_bitops"]) for p in b["phases"]}
sys.exit(0 if pa["linear_algebra"]==pb["linear_algebra"] and pa["descent"]==pb["descent"] else 1)' "$1" "$2"; }

# row extraction (15 columns, header documented in exec_analyze_c3.rs)
rowout() { python3 -I -c '
import json,sys
i,idD,D,log=sys.argv[1],sys.argv[2],sys.argv[3],sys.argv[4]
def ph(p):
    d=json.load(open(p+"/pipeline.summary.json"))
    m={x["phase"]:int(x["diagnostic_priced_bitops"]) for x in d["phases"]}
    return d, m, sum(m.values())-m["descent"], m["descent"], m["linear_algebra"]
out=[i]; shas=None
for arm in "KW":
    d,m,front,desc,la=ph(f"{D}/{arm}")
    t=open(f"{log}/t{idD}-{arm}.time").read().split()
    out += [str(m["relations"]), str(front), str(desc), str(la),
            str(d["pipeline_wall_ns_practicality_only"]),
            str(round(float(t[0])+float(t[1]),3))]
    if shas is None: shas=d["public_sha256"]
_,mk,_,_,_=ph(f"{D}/K"); _,mw,_,_,_=ph(f"{D}/W")
out.append(shas)
out.append(str(mw["relations"]-mk["relations"]))
print("\t".join(out))' "$1" "$2" "$3" "$4"; }

pos=0
while read -r i; do
  id=$(printf %04d "$i"); pub="$S1/targets/p1009/public-$id/public.json"
  D="$OUT/out/t$id"; mkdir -p "$D/K" "$D/W"
  cs=$("$GEN" seed --nonce "$(sed -n 's/^nonce=//p' "$RUNS1/nonce.txt")" --p 1009 --index "$i" --role l1c1-collect) \
    || die "seed generation failed on t$id"
  if [ $((pos % 2)) -eq 0 ]; then order="K W"; else order="W K"; fi
  for arm in $order; do
    case $arm in
      K) timed "t$id-K" env $FL10 "$K" prepare "$pub" "$cs" "$D/K" || die "arm K failed on t$id";;
      W) timed "t$id-W" env $FL10 SHAREDBFAST=1 "$W" prepare "$pub" "$cs" "$D/W" || die "arm W failed on t$id";;
    esac
  done
  reproduce "$D/K" "$i" || die "REPRODUCE: arm K does not reproduce the frozen C row on t$id"
  cmp -s "$D/K/dexact.jsonl" "$D/W/dexact.jsonl" || die "IDENTITY: dexact differs W vs K on t$id"
  cmp -s "$D/K/quotient.json" "$D/W/quotient.json" || die "IDENTITY: quotient differs W vs K on t$id"
  noncost "$D/K" "$D/W" || die "NONCOST: summary differs W vs K on t$id"
  rankeq "$D/K" "$D/W" || die "RANK: rank_checks differ W vs K on t$id"
  phasecontrols "$D/K" "$D/W" || die "phase control: LA or descent differs W vs K on t$id"
  rowout "$i" "$id" "$D" "$OUT/log" >> "$OUT/out/results.tsv" || die "extraction failed on t$id"
  for arm in K W; do gzip -n -9 "$D/$arm/dexact.jsonl" 2>/dev/null; done; true
  pos=$((pos + 1)); echo "$pos t$id" > "$OUT/log/progress.txt"
done < "$S1/out/measured.txt"
[ "$pos" = 128 ] || die "measured $pos targets, expected 128"

{ echo "reproduce=pass"; echo "identity=pass"; echo "noncost=pass";
  echo "rank=pass"; echo "la_identity=pass"; echo "descent_identity=pass"; } > "$OUT/out/controls.kv"
"$OUT/out/exec_analyze_c3" "$OUT/out/results.tsv" "$RUNS1/targets.tsv" "$OUT/out/analysis.json" "$BOOTSTRAP_SEED" \
  || die "analysis failed"
sha256sum "$OUT/out/results.tsv" "$OUT/out/analysis.json" > "$OUT/out/OUT.sha256"
cat "$OUT/out/analysis.json"