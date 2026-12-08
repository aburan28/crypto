#!/usr/bin/env bash
# lineage-map C2 runner (PROTOCOL.md §3-§6 + AMENDMENT_2_C2_W8.md).
#
# Usage: S1=<reconstructed run-1 tree> SCRATCH=<dir> OUT=<fresh dir> REPO=<worktree root> bash run_c2.sh
#
# Two arms per target (128, indices from $S1/out/measured.txt), rotating
# order: K (control: the frozen arm_bc_prepare binary — hash-verified against
# the committed runs/frozen-20261207 build record — C recipe, STICK=1) and W
# (candidate: arm_c2w8_prepare, C recipe + W8=1). Gates per AMENDMENT_2:
# REPRODUCE (K's counted values == the frozen C rows), W8-STRUCTURE (the
# ≤8 share ≥ 0.99, measured by the driver at first LA contact and re-checked
# here), IDENTITY (W's dexact + quotient byte-identical to K's), NONCOST
# (summaries equal minus phases/rank_checks/wall/w8), RANK-amended (counts.rank
# equal + scalar identity; quotient identity via IDENTITY), W8-CERT (the
# independent orthogonality recount ok), R_relations == 1.0 exactly (the
# built-in control: W8 does not touch the relations phase). Analysis:
# exec_analyze_c2.rs, paired cluster bootstrap seed 20261223 (AMENDMENT_2 A7).
set -uo pipefail
: "${S1:?}" "${SCRATCH:?}" "${OUT:?}" "${REPO:?}"
LANE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); LEADS=$(cd "$LANE/.." && pwd)
RUNS1="$LEADS/l1c1-cost/runs"; QRUN="$LEADS/qsplit/runs"
FROZEN="$LANE/runs/frozen-20261207"
BOOTSTRAP_SEED=20261223
CONTROL_SHA=5d24a54d6969e4cae431726bc4f4f9430bb77192fd270f09b9fec61474dd9897
FL10="RELROOTS=1 FROBSPLIT=1 INVTAB=1 FDSQ=1 LASMALL=1 DIVLEAD=1 QUADTAB=1 FQKARA=1 QSPLIT=1 DEGSKIP=1 STICK=1"

mkdir -p "$OUT"
[ -e "$OUT/out/results.tsv" ] && { echo "STOP: OUT is not fresh ($OUT/out/results.tsv exists)"; exit 2; }
mkdir -p "$OUT/log" "$OUT/out"
die() { echo "STOP: $*" | tee -a "$OUT/log/stop.txt"; exit 1; }

# 0. provenance
[ -f "$S1/log/reconstruct_inputs.json" ] || die "S1 not reconstructed (run reconstruct_s1.sh)"
grep -q '"raw_sha256_match": 128' "$S1/log/reconstruct_inputs.json" || die "S1 inputs not hash-verified"
[ -f "$QRUN/results.tsv" ] || die "qsplit results.tsv missing"
[ -f "$FROZEN/results.tsv" ] || die "frozen C1 record missing"
GEN="$S1/bin/fresh-scaling-gen"
[ -x "$GEN" ] || die "seed generator missing at $GEN"

# 1. binaries: the control is the frozen bit-identical one; the candidate is
#    this round's build (hash recorded in its build_record.json).
K="$SCRATCH/bin/arm_bc_prepare"; W="$SCRATCH/bin/arm_c2w8_prepare"
[ -x "$K" ] && [ -x "$W" ] || die "binaries missing (control: $K, candidate: $W)"
KSHA=$(sha256sum "$K" | cut -d' ' -f1)
[ "$KSHA" = "$CONTROL_SHA" ] || die "control binary hash differs from the frozen record ($KSHA != $CONTROL_SHA)"
WSHA=$(sha256sum "$W" | cut -d' ' -f1)
WREC_SHA=$(python3 -c "import json;print(json.load(open('$SCRATCH/bin/build_record.json'))['binary'])")
[ "$WSHA" = "$WREC_SHA" ] || die "candidate binary hash differs from its build record ($WSHA != $WREC_SHA)"
rustc --edition 2021 -O -C overflow-checks=on -o "$OUT/out/exec_analyze_c2" "$LANE/exec_analyze_c2.rs" \
  || die "exec_analyze_c2 compile failed"

timed() { local name=$1; shift; local TIMEFORMAT='%U %S %R'; { time "$@" > "$OUT/log/$name.out" 2> "$OUT/log/$name.err"; } 2> "$OUT/log/$name.time"; }

# gates (AMENDMENT_2). REPRODUCE: K's counted values == the frozen C rows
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

# NONCOST (C2 variant): summaries equal minus phases/rank_checks/wall/w8.
noncost() { python3 -I -c '
import json,sys
k=("phases","rank_checks","pipeline_wall_ns_practicality_only","w8")
a,b=[{q:v for q,v in json.load(open(f)).items() if q not in k} for f in sys.argv[1:3]]
sys.exit(0 if a==b else 1)' "$1/pipeline.summary.json" "$2/pipeline.summary.json"; }

# RANK-amended (AMENDMENT_2 A2): certified rank value equal + scalar identity
# (quotient identity is the IDENTITY gate; the rank lower bound is counts.rank).
rankamended() { python3 -I -c '
import json,sys
a,b=[json.load(open(f)) for f in sys.argv[1:3]]
ok=(a["counts"]["rank"]==b["counts"]["rank"] and b.get("verified") is True)
sys.exit(0 if ok else 1)' "$1/pipeline.summary.json" "$2/pipeline.summary.json"; }

# W8-STRUCTURE re-check + W8-CERT + R_relations built-in control.
w8gates() { python3 -I -c '
import json,sys
a=json.load(open(sys.argv[1]+"/pipeline.summary.json"))
b=json.load(open(sys.argv[2]+"/pipeline.summary.json"))
w=b.get("w8")
if not w or not w.get("enabled"): sys.exit(1)
st=w.get("structure") or {}
share=st.get("small8_share")
if share is None or share < 0.99: sys.exit(2)
if not w.get("orthogonality_recount_ok"): sys.exit(3)
pa={p["phase"]:int(p["diagnostic_priced_bitops"]) for p in a["phases"]}
pb={p["phase"]:int(p["diagnostic_priced_bitops"]) for p in b["phases"]}
if pa["relations"] != pb["relations"]: sys.exit(4)
sys.exit(0)' "$1" "$2"; }

# row extraction (17 columns, header documented in exec_analyze_c2.rs)
rowout() { python3 -I -c '
import json,sys
i,idD,D,log=sys.argv[1],sys.argv[2],sys.argv[3],sys.argv[4]
def ph(p):
    d=json.load(open(p+"/pipeline.summary.json"))
    m={x["phase"]:int(x["diagnostic_priced_bitops"]) for x in d["phases"]}
    return d, m, sum(m.values())-m["descent"], m["descent"], m["linear_algebra"]
out=[i]; shas=None; wcert=""; wshare=""
for arm in "KW":
    d,m,front,desc,la=ph(f"{D}/{arm}")
    t=open(f"{log}/t{idD}-{arm}.time").read().split()
    out += [str(m["relations"]), str(front), str(desc), str(la),
            str(d["pipeline_wall_ns_practicality_only"]),
            str(round(float(t[0])+float(t[1]),3))]
    if shas is None: shas=d["public_sha256"]
    if arm=="W":
        w=d.get("w8") or {}
        wcert=str(bool(w.get("certified"))).lower()
        wshare=str((w.get("structure") or {}).get("small8_share",""))
_,mk,_,_,lk=ph(f"{D}/K"); _,mw,_,_,lw=ph(f"{D}/W")
out.append(shas); out.append(str(lw-lk)); out.append(wcert); out.append(wshare)
print("\t".join(out))' "$1" "$2" "$3" "$4"; }

pos=0
minshare=1.0; fallbacks=0
while read -r i; do
  id=$(printf %04d "$i"); pub="$S1/targets/p1009/public-$id/public.json"
  D="$OUT/out/t$id"; mkdir -p "$D/K" "$D/W"
  cs=$("$GEN" seed --nonce "$(sed -n 's/^nonce=//p' "$RUNS1/nonce.txt")" --p 1009 --index "$i" --role l1c1-collect) \
    || die "seed generation failed on t$id"
  if [ $((pos % 2)) -eq 0 ]; then order="K W"; else order="W K"; fi
  for arm in $order; do
    case $arm in
      K) timed "t$id-K" env $FL10 "$K" prepare "$pub" "$cs" "$D/K" || die "arm K failed on t$id";;
      W) timed "t$id-W" env $FL10 W8=1 "$W" prepare "$pub" "$cs" "$D/W" || die "arm W failed on t$id";;
    esac
  done
  reproduce "$D/K" "$i" || die "REPRODUCE: arm K does not reproduce the frozen C row on t$id"
  cmp -s "$D/K/dexact.jsonl" "$D/W/dexact.jsonl" || die "IDENTITY: dexact differs W vs K on t$id"
  cmp -s "$D/K/quotient.json" "$D/W/quotient.json" || die "IDENTITY: quotient differs W vs K on t$id"
  noncost "$D/K" "$D/W" || die "NONCOST: summary differs W vs K on t$id"
  rankamended "$D/K" "$D/W" || die "RANK-amended: rank/scalar identity fails on t$id"
  w8gates "$D/K" "$D/W"; rc=$?
  [ $rc -eq 0 ] || die "W8 gate failure on t$id (rc=$rc: 1=no w8 block, 2=structure<0.99, 3=orthogonality recount, 4=relations differ)"
  wc=$(python3 -I -c 'import json,sys;print(json.load(open(sys.argv[1]+"/W/pipeline.summary.json"))["w8"]["certified"])' "$D")
  sh=$(python3 -I -c 'import json,sys;print(json.load(open(sys.argv[1]+"/W/pipeline.summary.json"))["w8"]["structure"]["small8_share"])' "$D")
  [ "$wc" = "True" ] || fallbacks=$((fallbacks + 1))
  minshare=$(python3 -I -c "import sys;print(min($minshare, float(sys.argv[1])))" "$sh")
  rowout "$i" "$id" "$D" "$OUT/log" >> "$OUT/out/results.tsv" || die "extraction failed on t$id"
  for arm in K W; do gzip -n -9 "$D/$arm/dexact.jsonl" 2>/dev/null; done; true
  pos=$((pos + 1)); echo "$pos t$id share=$sh certified=$wc" > "$OUT/log/progress.txt"
done < "$S1/out/measured.txt"
[ "$pos" = 128 ] || die "measured $pos targets, expected 128"

{ echo "reproduce=pass"; echo "identity=pass"; echo "noncost=pass";
  echo "rank_amended=pass"; echo "w8_structure=pass"; echo "w8_cert=pass";
  echo "relations_identity=pass"; echo "w8_fallbacks=$fallbacks";
  echo "w8_min_small8_share=$minshare"; } > "$OUT/out/controls.kv"
"$OUT/out/exec_analyze_c2" "$OUT/out/results.tsv" "$RUNS1/targets.tsv" "$OUT/out/analysis.json" "$BOOTSTRAP_SEED" \
  || die "analysis failed"
sha256sum "$OUT/out/results.tsv" "$OUT/out/analysis.json" > "$OUT/out/OUT.sha256"
cat "$OUT/out/analysis.json"