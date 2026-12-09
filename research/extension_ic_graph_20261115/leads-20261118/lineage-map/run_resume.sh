#!/usr/bin/env bash
# run_resume.sh — resume runner for the frozen composition run.
#
# Failure record: runs/frozen-20261207-failed/. The 2026-12-07 frozen run
# (run.sh, OUT=frozen-out) stopped at t0089's extraction: a one-off malformed
# TIMEFORMAT %U field ("15.:00") in t0089-A.time. The counted columns were
# unaffected; the corrupt field feeds only the indicative cpu column. Every
# gate for t0089 had passed (the runner died in rowout, after PC1/PC0/
# IDENTITY/RANK); t0000..t0088 are fully recorded and gated.
#
# Per the l1c1-cost resume precedent ("The resume kept the 53 completed
# targets of attempt 2 ... ran indices 53..127 with the frozen procedure"),
# this runner:
#   - inherits the gated rows for targets already present in $INHERIT;
#   - re-runs every remaining target with ALL gates (including t0089, so its
#     record is born whole from one runner);
#   - validates every .time file's format before extraction and dies on a
#     malformed one (strict, no silent leniency);
#   - keeps the rotating arm order keyed to the target index, identical to
#     the original schedule;
#   - writes controls.kv scoped to what this runner attests.
#
# Usage: S1=<reconstructed run-1 tree> SCRATCH=<dir> OUT=<fresh dir>
#        REPO=<worktree root> INHERIT=<failed run's results.tsv> bash run_resume.sh
set -uo pipefail
: "${S1:?}" "${SCRATCH:?}" "${OUT:?}" "${REPO:?}" "${INHERIT:?}"
LANE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); LEADS=$(cd "$LANE/.." && pwd)
RUNS1="$LEADS/l1c1-cost/runs"; QRUN="$LEADS/qsplit/runs"
BOOTSTRAP_SEED=20261217
FL10="RELROOTS=1 FROBSPLIT=1 INVTAB=1 FDSQ=1 LASMALL=1 DIVLEAD=1 QUADTAB=1 FQKARA=1 QSPLIT=1 DEGSKIP=1"

mkdir -p "$OUT"
[ -e "$OUT/out/results.tsv" ] && { echo "STOP: OUT is not fresh ($OUT/out/results.tsv exists)"; exit 2; }
mkdir -p "$OUT/log" "$OUT/out"
die() { echo "STOP: $*" | tee -a "$OUT/log/stop.txt"; exit 1; }
[ -f "$INHERIT" ] || die "INHERIT results.tsv missing"
INH_ROWS=$(wc -l < "$INHERIT")
[ "$INH_ROWS" -gt 0 ] && [ "$INH_ROWS" -lt 128 ] || die "INHERIT has $INH_ROWS rows (expected 1..127)"

# 0. provenance
(cd "$LANE" && sha256sum -c --quiet SOURCES.sha256) || die "lineage-map sources differ from SOURCES.sha256"
[ -f "$S1/log/reconstruct_inputs.json" ] || die "S1 not reconstructed (run reconstruct_s1.sh)"
grep -q '"raw_sha256_match": 128' "$S1/log/reconstruct_inputs.json" || die "S1 inputs not hash-verified"
[ -f "$QRUN/results.tsv" ] || die "qsplit results.tsv missing"
GEN="$S1/bin/fresh-scaling-gen"
[ -x "$GEN" ] || die "seed generator missing at $GEN"

# 1. build both binaries from the pinned sources
REPO="$REPO" SCRATCH="$SCRATCH" OUT="$SCRATCH/bin" bash "$LANE/build/build_exec.sh" > "$OUT/log/build_exec.out" 2>&1 \
  || { tail -30 "$OUT/log/build_exec.out"; die "build failed"; }
A="$SCRATCH/bin/arm_a_prepare"; B="$SCRATCH/bin/arm_bc_prepare"
[ -x "$A" ] && [ -x "$B" ] || die "binaries missing"
rustc --edition 2021 -O -C overflow-checks=on -o "$OUT/out/exec_analyze" "$LANE/exec_analyze.rs" \
  || die "exec_analyze compile failed"

timed() { local name=$1; shift; local TIMEFORMAT='%U %S %R'; { time "$@" > "$OUT/log/$name.out" 2> "$OUT/log/$name.err"; } 2> "$OUT/log/$name.time"; }

# strict .time validation (the failure this resume exists for)
vtime() { python3 -I -c '
import re,sys
t=open(sys.argv[1]).read().split()
ok = len(t)==3 and all(re.fullmatch(r"[0-9]+\.[0-9]+", x) for x in t)
sys.exit(0 if ok else 1)' "$OUT/log/$1.time" || die "malformed .time file $1 (the t0089 failure class)"; }

noncost() { python3 -I -c '
import json,sys
k=("phases","rank_checks","pipeline_wall_ns_practicality_only")
a,b=[{q:v for q,v in json.load(open(f)).items() if q not in k} for f in sys.argv[1:3]]
sys.exit(0 if a==b else 1)' "$1/pipeline.summary.json" "$2/pipeline.summary.json"; }
rankeq() { python3 -I -c '
import json,sys
def strip(o):
    if isinstance(o,dict): return {q:strip(v) for q,v in o.items() if not q.endswith("wall_ns")}
    if isinstance(o,list): return [strip(v) for v in o]
    return o
a,b=[strip(json.load(open(f))["rank_checks"]) for f in sys.argv[1:3]]
sys.exit(0 if a==b else 1)' "$1/pipeline.summary.json" "$2/pipeline.summary.json"; }
pc1() { python3 -I -c '
import json,sys
d=json.load(open(sys.argv[1]))
ph={p["phase"]:int(p["diagnostic_priced_bitops"]) for p in d["phases"]}
rel=ph["relations"]; desc=ph["descent"]; front=sum(ph.values())-desc; la=ph["linear_algebra"]
row=[l.rstrip("\n").split("\t") for l in open(sys.argv[2]) if l.split("\t")[0]==sys.argv[3]]
if len(row)!=1: sys.exit(1)
r=row[0]
ok = (int(r[6])==rel and int(r[7])==front and int(r[8])==desc and int(r[13])==la and r[11]==d.get("public_sha256"))
sys.exit(0 if ok else 1)' "$1/pipeline.summary.json" "$QRUN/results.tsv" "$2"; }
rowout() { python3 -I -c '
import json,sys
i,idD,D,log=sys.argv[1],sys.argv[2],sys.argv[3],sys.argv[4]
def ph(p):
    d=json.load(open(p+"/pipeline.summary.json"))
    m={x["phase"]:int(x["diagnostic_priced_bitops"]) for x in d["phases"]}
    return m, sum(m.values())-m["descent"], m["descent"], m["linear_algebra"]
out=[i]; shas=None
for arm in "ABC":
    m,front,desc,la=ph(f"{D}/{arm}")
    t=open(f"{log}/t{idD}-{arm}.time").read().split()
    out += [str(m["relations"]), str(front), str(desc), str(la),
            str(json.load(open(f"{D}/{arm}/pipeline.summary.json"))["pipeline_wall_ns_practicality_only"]),
            str(round(float(t[0])+float(t[1]),3))]
    if shas is None: shas=json.load(open(f"{D}/{arm}/pipeline.summary.json"))["public_sha256"]
out.append(shas)
ra,_,_,_=ph(f"{D}/A"); rb,_,_,_=ph(f"{D}/B"); rc,_,_,_=ph(f"{D}/C")
out += [str(rb["relations"]-ra["relations"]), str(rc["relations"]-rb["relations"])]
print("\t".join(out))' "$1" "$2" "$3" "$4"; }

pos=0; rerun=0; inherited=0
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
  D="$OUT/out/t$id"; mkdir -p "$D/A" "$D/B" "$D/C"
  cs=$("$GEN" seed --nonce "$(sed -n 's/^nonce=//p' "$RUNS1/nonce.txt")" --p 1009 --index "$i" --role l1c1-collect) \
    || die "seed generation failed on t$id"
  case $((i % 3)) in
    0) order="A B C";;
    1) order="B C A";;
    2) order="C A B";;
  esac
  for arm in $order; do
    case $arm in
      A) timed "t$id-A" env $FL10 "$A" prepare "$pub" "$cs" "$D/A" || die "arm A failed on t$id"; vtime "t$id-A";;
      B) timed "t$id-B" env $FL10 "$B" prepare "$pub" "$cs" "$D/B" || die "arm B failed on t$id"; vtime "t$id-B";;
      C) timed "t$id-C" env $FL10 STICK=1 "$B" prepare "$pub" "$cs" "$D/C" || die "arm C failed on t$id"; vtime "t$id-C";;
    esac
  done
  pc1 "$D/A" "$i" || die "PC1: arm A does not reproduce the qsplit committed row on t$id"
  cmp -s "$D/A/dexact.jsonl" "$D/B/dexact.jsonl" || die "PC0: dexact differs B vs A on t$id"
  cmp -s "$D/A/quotient.json" "$D/B/quotient.json" || die "PC0: quotient differs B vs A on t$id"
  noncost "$D/A" "$D/B" || die "PC0: non-cost summary differs B vs A on t$id"
  rankeq "$D/A" "$D/B" || die "PC0: rank_checks differ B vs A on t$id"
  cmp -s "$D/B/dexact.jsonl" "$D/C/dexact.jsonl" || die "IDENTITY: dexact differs C vs B on t$id"
  cmp -s "$D/B/quotient.json" "$D/C/quotient.json" || die "IDENTITY: quotient differs C vs B on t$id"
  noncost "$D/B" "$D/C" || die "IDENTITY: non-cost summary differs C vs B on t$id"
  rankeq "$D/B" "$D/C" || die "RANK: rank_checks differ C vs B on t$id"
  rowout "$i" "$id" "$D" "$OUT/log" >> "$OUT/out/results.tsv" || die "extraction failed on t$id"
  for arm in A B C; do gzip -n -9 "$D/$arm/dexact.jsonl" 2>/dev/null; done; true
  pos=$((pos + 1)); echo "$pos t$id rerun" > "$OUT/log/progress.txt"
done < "$S1/out/measured.txt"
[ "$pos" = 128 ] || die "processed $pos targets, expected 128"

{ echo "pc0=pass"; echo "pc1=pass"; echo "identity=pass"; echo "rank=pass";
  echo "scope=rerun:$rerun inherited_gated:$inherited (inherited rows passed every gate in the failed run, which died in t0089's extraction after its gates passed; see runs/frozen-20261207-failed/)"; } > "$OUT/out/controls.kv"
"$OUT/out/exec_analyze" "$OUT/out/results.tsv" "$RUNS1/targets.tsv" "$OUT/out/analysis.json" "$BOOTSTRAP_SEED" \
  || die "analysis failed"
sha256sum "$OUT/out/results.tsv" "$OUT/out/analysis.json" > "$OUT/out/OUT.sha256"
cat "$OUT/out/analysis.json"
