#!/usr/bin/env bash
# lacscale frozen runner (PROTOCOL.md). Arm A is the committed rankskip run; this runner measures arm B only.
# Usage: S1=<l1c1-cost run-1 scratch> SL=<ladder run scratch> SR=<rankskip run scratch> S=<empty scratch> [LOCK=<heavy lock file>] bash run.sh
set -uo pipefail
: "${S1:?}" "${SL:?}" "${SR:?}" "${S:?}"
LANE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); LRUN="$LANE/../ladder/runs"; RRUN="$LANE/../rankskip/runs"
mkdir -p "$S" && [ -z "$(ls -A "$S")" ] || { echo "S must be empty"; exit 2; }
mkdir -p "$S/log" "$S/out"
die() { echo "STOP: $*" | tee -a "$S/log/stop.txt"; exit 1; }
# Every build and binary run goes through the shared heavy-process lock when LOCK is set (section 7).
locked() { if [ -n "${LOCK:-}" ]; then flock "$LOCK" "$@"; else "$@"; fi; }
(cd "$LANE" && sha256sum -c SOURCES.sha256 > "$S/log/sources.check") || die "lane sources differ from SOURCES.sha256"
# Arm A custody (section 3): the rankskip raw list hashes to its committed digest; every arm-A output file used,
# and the committed arm-A results.tsv, check against it.
cat "$RRUN"/RAW.sha256.part* > "$S/log/rawA.sha256"
[ "$(sha256sum < "$S/log/rawA.sha256" | cut -c1-64)" = "$(cut -c1-64 "$RRUN/RAW.sha256.sha256")" ] || die "rankskip RAW list differs from its committed digest"
(cd "$SR" && grep -E '  out/p[0-9]+-t[0-9]{4}/(dexact\.jsonl\.gz|quotient\.json|pipeline\.summary\.json)$' "$S/log/rawA.sha256" | sha256sum -c --quiet) || die "arm A outputs differ from the rankskip RAW list"
[ "$(grep -cE '  out/p[0-9]+-t[0-9]{4}/(dexact\.jsonl\.gz|quotient\.json|pipeline\.summary\.json)$' "$S/log/rawA.sha256")" = 288 ] || die "rankskip RAW list does not name 96 x 3 arm-A outputs"
[ "$(sha256sum < "$RRUN/results.tsv" | cut -c1-64)" = "$(sed -n 's#^\([0-9a-f]\{64\}\)  out/results\.tsv$#\1#p' "$S/log/rawA.sha256")" ] || die "committed rankskip results.tsv differs from the RAW list"
GEN="$S1/bin/fresh-scaling-gen"; grep -q "$(sha256sum < "$GEN" | cut -c1-64) .*/fresh-scaling-gen\$" "$LANE/../l1c1-cost/runs/build.log" || die "generator differs from run-1 build.log"; NONCE=$(sed -n 's/^nonce=//p' "$LRUN/nonce.txt"); [ -n "$NONCE" ] || die "no ladder nonce"
timed() { local name=$1; shift; local TIMEFORMAT='%U %S %R'; { time locked "$@" > "$S/log/$name.out" 2> "$S/log/$name.err" ; } 2> "$S/log/$name.time"; }
locked env SCRATCH="$S/build" OUT="$S/bin" bash "$LANE/build/build.sh" > "$S/log/build.out" 2> "$S/log/build.err" || die "build failed"
B="$S/bin/lacscale_prepare"
FLAGS=(RELROOTS=1 FROBSPLIT=1 INVTAB=1 FDSQ=1 LASMALL=1 DIVLEAD=1 QUADTAB=1 RANKSKIP=1)

# gate MODE A_DIR B_DIR -> prints "n_checks n_precheck n_attempts products_A products_B"; exit 1 on any gate failure.
#   MODE pc0: B ran without LACSCALE and must equal A in every output and in the full summary except wall fields.
#   MODE b:   IDENTITY, STEPS and PHASES (section 4).
gate() { python3 -I - "$@" <<'PY'
import gzip, json, sys
mode, a, b = sys.argv[1:]
if gzip.open(a + "/dexact.jsonl.gz").read() != open(b + "/dexact.jsonl", "rb").read(): sys.exit("IDENTITY: dexact differs")
if open(a + "/quotient.json", "rb").read() != open(b + "/quotient.json", "rb").read(): sys.exit("IDENTITY: quotient differs")
A, Bs = json.load(open(a + "/pipeline.summary.json")), json.load(open(b + "/pipeline.summary.json"))
def strip(o, drop=()):
    if isinstance(o, dict): return {q: strip(v) for q, v in o.items() if not q.endswith("wall_ns") and q not in drop}
    if isinstance(o, list): return [strip(v) for v in o]
    return o
WALL = ("pipeline_wall_ns_practicality_only",)
ra, rb = A["rank_checks"], Bs["rank_checks"]
prod = lambda rc: sum(int(c["result"]["counts"]["products"]) for c in rc)
info = lambda: print(len(ra), sum(c["result"]["method"] == "structural-precheck" for c in ra),
                     sum(len(c["result"]["attempts"]) for c in ra), prod(ra), prod(rb))
if mode == "pc0":
    if strip(A, WALL) != strip(Bs, WALL): sys.exit("PC0: summary differs")
    info(); sys.exit(0)
if strip(A, WALL + ("phases", "rank_checks")) != strip(Bs, WALL + ("phases", "rank_checks")): sys.exit("IDENTITY: summary differs")
if [(c["b_count"], c["rows"]) for c in ra] != [(c["b_count"], c["rows"]) for c in rb]: sys.exit("STEPS: checkpoint schedule differs")
for ca, cb in zip(ra, rb):
    if strip(ca["result"], ("counts",)) != strip(cb["result"], ("counts",)): sys.exit(f"STEPS: rank check at b_count {ca['b_count']} differs outside counts")
pa = {p["phase"]: p["diagnostic_priced_bitops"] for p in A["phases"]}
pb = {p["phase"]: p["diagnostic_priced_bitops"] for p in Bs["phases"]}
if set(pa) != set(pb) or "linear_algebra" not in pa: sys.exit("PHASES: phase lists differ")
if any(pa[k] != pb[k] for k in pa if k != "linear_algebra"): sys.exit("PHASES: a phase other than linear_algebra differs")
info()
PY
}
phases() { python3 -I -c 'import json,sys
d=json.load(open(sys.argv[1])); c=d.get("counts",{}); ph={p["phase"]:p["diagnostic_priced_bitops"] for p in d.get("phases",[])}
K=["model","factor_base","relations","linear_algebra","descent","verification","unattributed","walk","transport"]
print("\t".join([str(int(bool(d.get("phases")))), str(c.get("b_count","")), str(c.get("rank",""))]+[str(ph.get(k,"")) for k in K]))' "$1"; }

# Rows in the ladder's order; arm A's committed rows must be the same (p, index, public_sha256) in the same order.
tail -n +2 "$LRUN/results.tsv" | cut -f1,2,4 > "$S/log/rows.txt"; [ "$(wc -l < "$S/log/rows.txt")" = 96 ] || die "ladder results.tsv does not have 96 rows"
cmp -s "$S/log/rows.txt" <(tail -n +2 "$RRUN/results.tsv" | cut -f1,2,4) || die "rankskip results.tsv rows differ from the ladder's"
target() { local p=$1 i=$2 sha=$3 id pub; id=$(printf %04d "$i")
  pub=$(find "$SL/targets/p$p" -path "*-$id/public.json" | head -1); [ -f "$pub" ] || die "no public.json for p$p t$id"
  [ "$(sha256sum < "$pub" | cut -c1-64)" = "$sha" ] || die "public.json for p$p t$id differs from the ladder"; echo "$pub"; }
seed() { locked "$GEN" seed --nonce "$NONCE" --p "$1" --index "$2" --role ladder-collect; }

# PC0 (section 4): the first two ladder rows, lacscale binary WITHOUT LACSCALE (RANKSKIP=1), equal arm A in full.
head -2 "$S/log/rows.txt" | while read -r p i sha; do
  tag="p$p-t$(printf %04d "$i")"; pub=$(target "$p" "$i" "$sha") || exit 1; cs=$(seed "$p" "$i") || die "seed failed on $tag"
  timed "pc0-$tag" env "${FLAGS[@]}" "$B" prepare "$pub" "$cs" "$S/out/pc0-$tag" < /dev/null || die "PC0 run failed on $tag"
  gate pc0 "$SR/out/$tag" "$S/out/pc0-$tag" > /dev/null 2> "$S/log/gate-pc0-$tag.err" || die "PC0: lacscale binary without LACSCALE differs from rankskip on $tag: $(cat "$S/log/gate-pc0-$tag.err")"
done || exit 1
echo "pc0=pass" > "$S/out/controls.kv"

# Main loop (section 3): arm B on every ladder row, in the ladder's order.
printf 'p\tindex\tl\tpublic_sha256\texit\tready\tb_count\trank\tcpu_s\tmodel\tfactor_base\trelations\tlinear_algebra\tdescent\tverification\tunattributed\twalk\ttransport\tn_checks\tn_precheck\tn_attempts\trank_products_A\trank_products_B\n' > "$S/out/results.tsv"
while read -r p i sha; do
  tag="p$p-t$(printf %04d "$i")"; pub=$(target "$p" "$i" "$sha") || exit 1; cs=$(seed "$p" "$i") || die "seed failed on $tag"
  timed "$tag" env "${FLAGS[@]}" LACSCALE=1 "$B" prepare "$pub" "$cs" "$S/out/$tag" < /dev/null; rc=$?
  [ "$rc" = 0 ] || die "arm B exited $rc on $tag (arm A exited 0 on every row)"
  g=$(gate b "$SR/out/$tag" "$S/out/$tag" 2> "$S/log/gate-$tag.err") || die "gate failed on $tag: $(cat "$S/log/gate-$tag.err")"
  read -r u s _ < "$S/log/$tag.time"; cpu=$(python3 -I -c "print(round($u+$s,3))")
  l=$(python3 -I -c 'import json,sys; print(json.load(open(sys.argv[1]))["l"])' "$pub"); ph=$(phases "$S/out/$tag/pipeline.summary.json")
  printf '%s\t%s\t%s\t%s\t0\t%s\t%s\t%s\n' "$p" "$i" "$l" "$sha" "$(echo "$ph" | cut -f1-3)" "$cpu	$(echo "$ph" | cut -f4-)" "$(echo $g | tr ' ' '\t')" >> "$S/out/results.tsv"
  gzip -n -9 "$S/out/$tag"/*.jsonl 2>/dev/null; true
  echo "$i $p" > "$S/log/progress.txt"
done < "$S/log/rows.txt" || exit 1
echo "gates=pass" >> "$S/out/controls.kv"
python3 -I "$LANE/analyze.py" "$RRUN/results.tsv" "$S/out/results.tsv" "$S/out/analysis.json" || die "analysis failed"
cat "$S/out/analysis.json"
