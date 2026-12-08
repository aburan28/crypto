#!/usr/bin/env bash
# run_combined_resume.sh — resume runner for the combined round.
#
# Failure record: the 2026-12-08 combined run (run_combined.sh, OUT=cb-run)
# stopped at t0031's extraction: a one-off malformed TIMEFORMAT %U field
# ("9.:00") in t0031-X.time — the same failure class as the 2026-12-07
# frozen run's t0089 (runs/frozen-20261207-failed/). The counted columns
# were unaffected (t0031-X ran to completion; every gate for t0031 had
# passed — the runner died in rowout, after the gates); t0000..t0030 are
# fully recorded and gated.
#
# Per the frozen-run resume precedent (run_resume.sh), this runner:
#   - inherits the gated rows for targets already present in $INHERIT;
#   - re-runs every remaining target with ALL gates (including t0031, so its
#     record is born whole from one runner);
#   - validates every .time file's format before extraction and dies on a
#     malformed one (strict, no silent leniency);
#   - keeps the rotating arm order keyed to the target index, identical to
#     the original schedule (pos == i in a sequential run);
#   - writes controls.kv scoped to what this runner attests.
#
# Usage: S1=<reconstructed run-1 tree> SCRATCH=<dir> OUT=<fresh dir>
#        REPO=<worktree root> INHERIT=<failed run's results.tsv> bash run_combined_resume.sh
set -uo pipefail
: "${S1:?}" "${SCRATCH:?}" "${OUT:?}" "${REPO:?}" "${INHERIT:?}"
LANE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); LEADS=$(cd "$LANE/.." && pwd)
RUNS1="$LEADS/l1c1-cost/runs"
FROZEN="$LANE/runs/frozen-20261207"
BOOTSTRAP_SEED=20261231
CONTROL_SHA=5d24a54d6969e4cae431726bc4f4f9430bb77192fd270f09b9fec61474dd9897
FL10="RELROOTS=1 FROBSPLIT=1 INVTAB=1 FDSQ=1 LASMALL=1 DIVLEAD=1 QUADTAB=1 FQKARA=1 QSPLIT=1 DEGSKIP=1"

mkdir -p "$OUT"
[ -e "$OUT/out/results.tsv" ] && { echo "STOP: OUT is not fresh ($OUT/out/results.tsv exists)"; exit 2; }
mkdir -p "$OUT/log" "$OUT/out"
die() { echo "STOP: $*" | tee -a "$OUT/log/stop.txt"; exit 1; }
[ -f "$INHERIT" ] || die "INHERIT results.tsv missing"
INH_ROWS=$(wc -l < "$INHERIT")
[ "$INH_ROWS" -gt 0 ] && [ "$INH_ROWS" -lt 128 ] || die "INHERIT has $INH_ROWS rows (expected 1..127)"

# 0. provenance
[ -f "$S1/log/reconstruct_inputs.json" ] || die "S1 not reconstructed (run reconstruct_s1.sh)"
grep -q '"raw_sha256_match": 128' "$S1/log/reconstruct_inputs.json" || die "S1 inputs not hash-verified"
[ -f "$FROZEN/results.tsv" ] || die "frozen C1 record missing"
GEN="$S1/bin/fresh-scaling-gen"
[ -x "$GEN" ] || die "seed generator missing at $GEN"

# 1. binaries (the same ones the failed run used; hash-checked).
B="$SCRATCH/bin/arm_bc_prepare"; X="$SCRATCH/bin/arm_combined_prepare"
[ -x "$B" ] && [ -x "$X" ] || die "binaries missing (control: $B, candidate: $X)"
BSHA=$(sha256sum "$B" | cut -d' ' -f1)
[ "$BSHA" = "$CONTROL_SHA" ] || die "control binary hash differs from the frozen record ($BSHA != $CONTROL_SHA)"
XSHA=$(sha256sum "$X" | cut -d' ' -f1)
XREC_SHA=$(python3 -c "import json;print(json.load(open('$SCRATCH/bin/build_record.json'))['binary'])")
[ "$XSHA" = "$XREC_SHA" ] || die "candidate binary hash differs from its build record ($XSHA != $XREC_SHA)"
# (The grep form reads the tree fact from the build record with no
# interpreter to fail — see run_combined.sh's comment on attempt 1.)
XFLAGS="STICK=1 W8=1"
if grep -q "patch_sharedbfast.py" "$SCRATCH/bin/build_record.json"; then
  XFLAGS="$XFLAGS SHAREDBFAST=1"
fi
echo "X flags: $XFLAGS" > "$OUT/log/xflags.txt"
rustc --edition 2021 -O -C overflow-checks=on -o "$OUT/out/exec_analyze_combined" "$LANE/exec_analyze_combined.rs" \
  || die "exec_analyze_combined compile failed"

timed() { local name=$1; shift; local TIMEFORMAT='%U %S %R'; { time "$@" > "$OUT/log/$name.out" 2> "$OUT/log/$name.err"; } 2> "$OUT/log/$name.time"; }

# strict .time validation (the failure this resume exists for)
vtime() { python3 -I -c '
import re,sys
t=open(sys.argv[1]).read().split()
ok = len(t)==3 and all(re.fullmatch(r"[0-9]+\.[0-9]+", x) for x in t)
sys.exit(0 if ok else 1)' "$OUT/log/$1.time" || die "malformed .time file $1 (the t0031 failure class)"; }

# gates (identical to run_combined.sh)
reproduce() { python3 -I -c '
import json,sys
d=json.load(open(sys.argv[1]+"/pipeline.summary.json"))
ph={p["phase"]:int(p["diagnostic_priced_bitops"]) for p in d["phases"]}
row=[l.rstrip("\n").split("\t") for l in open(sys.argv[2]) if l.split("\t")[0]==sys.argv[3]]
if len(row)!=1: sys.exit(1)
r=row[0]
ok=(int(r[7])==ph["relations"] and int(r[8])==sum(ph.values())-ph["descent"]
    and int(r[9])==ph["descent"] and int(r[10])==ph["linear_algebra"]
    and r[19]==d.get("public_sha256"))
sys.exit(0 if ok else 1)' "$1" "$FROZEN/results.tsv" "$2"; }

noncost() { python3 -I -c '
import json,sys
k=("phases","rank_checks","pipeline_wall_ns_practicality_only","w8")
a,b=[{q:v for q,v in json.load(open(f)).items() if q not in k} for f in sys.argv[1:3]]
sys.exit(0 if a==b else 1)' "$1/pipeline.summary.json" "$2/pipeline.summary.json"; }

rankamended() { python3 -I -c '
import json,sys
a,b=[json.load(open(f)) for f in sys.argv[1:3]]
ok=(a["counts"]["rank"]==b["counts"]["rank"] and b.get("verified") is True)
sys.exit(0 if ok else 1)' "$1/pipeline.summary.json" "$2/pipeline.summary.json"; }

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
if pa["descent"] != pb["descent"]: sys.exit(4)
sys.exit(0)' "$1" "$2"; }

rowout() { python3 -I -c '
import json,sys
i,idD,D,log=sys.argv[1],sys.argv[2],sys.argv[3],sys.argv[4]
def ph(p):
    d=json.load(open(p+"/pipeline.summary.json"))
    m={x["phase"]:int(x["diagnostic_priced_bitops"]) for x in d["phases"]}
    return d, m, sum(m.values())-m["descent"], m["descent"], m["linear_algebra"]
out=[i]; shas=None; wcert=""; wshare=""
for arm in "BX":
    d,m,front,desc,la=ph(f"{D}/{arm}")
    t=open(f"{log}/t{idD}-{arm}.time").read().split()
    out += [str(m["relations"]), str(front), str(desc), str(la),
            str(d["pipeline_wall_ns_practicality_only"]),
            str(round(float(t[0])+float(t[1]),3))]
    if shas is None: shas=d["public_sha256"]
    if arm=="X":
        w=d.get("w8") or {}
        wcert=str(bool(w.get("certified"))).lower()
        wshare=str((w.get("structure") or {}).get("small8_share",""))
_,mb,_,_,_=ph(f"{D}/B"); _,mx,_,_,_=ph(f"{D}/X")
out.append(shas); out.append(str(mx["relations"]-mb["relations"]))
out.append(wcert); out.append(wshare)
print("\t".join(out))' "$1" "$2" "$3" "$4"; }

pos=0; rerun=0; inherited=0
minshare=1.0; fallbacks=0
while read -r i; do
  id=$(printf %04d "$i")
  # inherit gate-passed rows from the failed run
  if grep -q "^$i	" "$INHERIT"; then
    grep "^$i	" "$INHERIT" >> "$OUT/out/results.tsv"
    inherited=$((inherited+1)); pos=$((pos+1)); echo "$pos t$id inherited" > "$OUT/log/progress.txt"
    continue
  fi
  rerun=$((rerun+1))
  pub="$S1/targets/p1009/public-$id/public.json"
  D="$OUT/out/t$id"; mkdir -p "$D/B" "$D/X"
  cs=$("$GEN" seed --nonce "$(sed -n 's/^nonce=//p' "$RUNS1/nonce.txt")" --p 1009 --index "$i" --role l1c1-collect) \
    || die "seed generation failed on t$id"
  case $((i % 2)) in
    0) order="B X";;
    1) order="X B";;
  esac
  for arm in $order; do
    case $arm in
      B) timed "t$id-B" env $FL10 "$B" prepare "$pub" "$cs" "$D/B" || die "arm B failed on t$id"; vtime "t$id-B";;
      X) timed "t$id-X" env $FL10 $XFLAGS "$X" prepare "$pub" "$cs" "$D/X" || die "arm X failed on t$id"; vtime "t$id-X";;
    esac
  done
  reproduce "$D/B" "$i" || die "REPRODUCE: arm B does not reproduce the frozen C1 B row on t$id"
  cmp -s "$D/B/dexact.jsonl" "$D/X/dexact.jsonl" || die "IDENTITY: dexact differs X vs B on t$id"
  cmp -s "$D/B/quotient.json" "$D/X/quotient.json" || die "IDENTITY: quotient differs X vs B on t$id"
  noncost "$D/B" "$D/X" || die "NONCOST: summary differs X vs B on t$id"
  rankamended "$D/B" "$D/X" || die "RANK-amended: rank/scalar identity fails on t$id"
  w8gates "$D/B" "$D/X"; rc=$?
  [ $rc -eq 0 ] || die "W8 gate failure on t$id (rc=$rc: 1=no w8 block, 2=structure<0.99, 3=orthogonality recount, 4=descent differs)"
  wc=$(python3 -I -c 'import json,sys;print(json.load(open(sys.argv[1]+"/X/pipeline.summary.json"))["w8"]["certified"])' "$D")
  sh=$(python3 -I -c 'import json,sys;print(json.load(open(sys.argv[1]+"/X/pipeline.summary.json"))["w8"]["structure"]["small8_share"])' "$D")
  [ "$wc" = "True" ] || fallbacks=$((fallbacks + 1))
  minshare=$(python3 -I -c "import sys;print(min($minshare, float(sys.argv[1])))" "$sh")
  rowout "$i" "$id" "$D" "$OUT/log" >> "$OUT/out/results.tsv" || die "extraction failed on t$id"
  for arm in B X; do gzip -n -9 "$D/$arm/dexact.jsonl" 2>/dev/null; done; true
  pos=$((pos + 1)); echo "$pos t$id rerun share=$sh certified=$wc" > "$OUT/log/progress.txt"
done < "$S1/out/measured.txt"
[ "$pos" = 128 ] || die "processed $pos targets, expected 128"

{ echo "reproduce=pass"; echo "identity=pass"; echo "noncost=pass";
  echo "rank_amended=pass"; echo "w8_structure=pass"; echo "w8_cert=pass";
  echo "descent_identity=pass"; echo "w8_fallbacks=$fallbacks";
  echo "w8_min_small8_share=$minshare";
  echo "scope=rerun:$rerun inherited_gated:$inherited (the inherited rows passed every gate in the failed run, which died in t0031's extraction after its gates passed — a malformed TIMEFORMAT field, the t0089 failure class of the 2026-12-07 frozen run; the failed run is preserved at /home/adamburan/work/scratch-cuberoot/cb-run/ and its record at runs/combined-20261208-failed/)"; } > "$OUT/out/controls.kv"
"$OUT/out/exec_analyze_combined" "$OUT/out/results.tsv" "$RUNS1/targets.tsv" "$OUT/out/analysis.json" "$BOOTSTRAP_SEED" \
  || die "analysis failed"
sha256sum "$OUT/out/results.tsv" "$OUT/out/analysis.json" > "$OUT/out/OUT.sha256"
cat "$OUT/out/analysis.json"