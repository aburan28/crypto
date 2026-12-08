#!/usr/bin/env bash
# lineage-map frozen runner (PROTOCOL.md + AMENDMENT_1.md).
#
# Usage: S1=<reconstructed run-1 tree> SCRATCH=<dir> OUT=<fresh dir> REPO=<worktree root> bash run.sh
#
# Per target (128, indices from $S1/out/measured.txt): three arms in a
# rotating order — A (frozen chain binary, PC1 subject), B (chain+F-acc+STICK
# patch, no STICK env, PC0 subject), C (B with STICK=1, IDENTITY/RANK
# subject vs B, the synthesis arm). Gates per AMENDMENT_1: PC1 (A's counted
# phase costs == ../qsplit/runs/results.tsv committed arm-B row, all 128),
# PC0 (B outputs byte-identical to A; non-cost summary and rank_checks
# equal), IDENTITY (C outputs byte-identical to B), RANK (C rank_checks ==
# B's, wall-stripped). Analysis: exec_analyze.rs (std-only Rust, overflow
# checks on — the l1c1_analyze.rs pattern), paired cluster bootstrap seed
# 20261217 (AMENDMENT_1 A5). Gate comparisons follow the frozen sibling
# runners' stdlib-python one-liner pattern (qsplit/run.sh).
set -uo pipefail
: "${S1:?}" "${SCRATCH:?}" "${OUT:?}" "${REPO:?}"
LANE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); LEADS=$(cd "$LANE/.." && pwd)
RUNS1="$LEADS/l1c1-cost/runs"; QRUN="$LEADS/qsplit/runs"
BOOTSTRAP_SEED=20261217
FL10="RELROOTS=1 FROBSPLIT=1 INVTAB=1 FDSQ=1 LASMALL=1 DIVLEAD=1 QUADTAB=1 FQKARA=1 QSPLIT=1 DEGSKIP=1"

mkdir -p "$OUT"
[ -e "$OUT/out/results.tsv" ] && { echo "STOP: OUT is not fresh ($OUT/out/results.tsv exists)"; exit 2; }
mkdir -p "$OUT/log" "$OUT/out"
die() { echo "STOP: $*" | tee -a "$OUT/log/stop.txt"; exit 1; }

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

# non-cost summary equality + rank equality (AMENDMENT_1 A2/A4)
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

# PC1: arm A reproduces the qsplit run's committed arm-B row (AMENDMENT_1 A1)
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

# row extraction (22 columns, header documented in exec_analyze.rs)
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

pos=0
while read -r i; do
  id=$(printf %04d "$i"); pub="$S1/targets/p1009/public-$id/public.json"
  D="$OUT/out/t$id"; mkdir -p "$D/A" "$D/B" "$D/C"
  cs=$("$GEN" seed --nonce "$(sed -n 's/^nonce=//p' "$RUNS1/nonce.txt")" --p 1009 --index "$i" --role l1c1-collect) \
    || die "seed generation failed on t$id"
  case $((pos % 3)) in
    0) order="A B C";;
    1) order="B C A";;
    2) order="C A B";;
  esac
  for arm in $order; do
    case $arm in
      A) timed "t$id-A" env $FL10 "$A" prepare "$pub" "$cs" "$D/A" || die "arm A failed on t$id";;
      B) timed "t$id-B" env $FL10 "$B" prepare "$pub" "$cs" "$D/B" || die "arm B failed on t$id";;
      C) timed "t$id-C" env $FL10 STICK=1 "$B" prepare "$pub" "$cs" "$D/C" || die "arm C failed on t$id";;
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
  pos=$((pos + 1)); echo "$pos t$id" > "$OUT/log/progress.txt"
done < "$S1/out/measured.txt"
[ "$pos" = 128 ] || die "measured $pos targets, expected 128"

{ echo "pc0=pass"; echo "pc1=pass"; echo "identity=pass"; echo "rank=pass"; } > "$OUT/out/controls.kv"
"$OUT/out/exec_analyze" "$OUT/out/results.tsv" "$RUNS1/targets.tsv" "$OUT/out/analysis.json" "$BOOTSTRAP_SEED" \
  || die "analysis failed"
sha256sum "$OUT/out/results.tsv" "$OUT/out/analysis.json" > "$OUT/out/OUT.sha256"
cat "$OUT/out/analysis.json"
