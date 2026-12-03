#!/usr/bin/env bash
# rankskip frozen runner (PROTOCOL.md). Arm A is the committed ladder run; this runner measures arm B only.
# Usage: S1=<l1c1-cost run-1 scratch> SL=<ladder run scratch> S=<empty scratch> bash run.sh
set -uo pipefail
: "${S1:?}" "${SL:?}" "${S:?}"
LANE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); LRUN="$LANE/../ladder/runs"
mkdir -p "$S" && [ -z "$(ls -A "$S")" ] || { echo "S must be empty"; exit 2; }
mkdir -p "$S/log" "$S/out"
die() { echo "STOP: $*" | tee -a "$S/log/stop.txt"; exit 1; }
(cd "$LANE" && sha256sum -c SOURCES.sha256 > "$S/log/sources.check") || die "lane sources differ from SOURCES.sha256"
# Arm A custody (section 3): the ladder's raw list hashes to its committed digest, and every arm-A output file checks against it.
cat "$LRUN"/RAW.sha256.part* > "$S/log/rawA.sha256"
[ "$(sha256sum < "$S/log/rawA.sha256" | cut -c1-64)" = "$(cut -c1-64 "$LRUN/RAW.sha256.sha256")" ] || die "ladder RAW list differs from its committed digest"
(cd "$SL" && grep -E '  out/p[0-9]+-t[0-9]{4}/(dexact\.jsonl\.gz|quotient\.json|pipeline\.summary\.json)$' "$S/log/rawA.sha256" | sha256sum -c --quiet) || die "arm A outputs differ from the ladder RAW list"
GEN="$S1/bin/fresh-scaling-gen"; grep -q "$(sha256sum < "$GEN" | cut -c1-64) .*/fresh-scaling-gen\$" "$LANE/../l1c1-cost/runs/build.log" || die "generator differs from run-1 build.log"; NONCE=$(sed -n 's/^nonce=//p' "$LRUN/nonce.txt"); [ -n "$NONCE" ] || die "no ladder nonce"
timed() { local name=$1; shift; local TIMEFORMAT='%U %S %R'; { time "$@" > "$S/log/$name.out" 2> "$S/log/$name.err" ; } 2> "$S/log/$name.time"; }
SCRATCH="$S/build" OUT="$S/bin" bash "$LANE/build/build.sh" > "$S/log/build.out" 2> "$S/log/build.err" || die "build failed"
B="$S/bin/rankskip_prepare"
FLAGS=(RELROOTS=1 FROBSPLIT=1 INVTAB=1 FDSQ=1 LASMALL=1 DIVLEAD=1 QUADTAB=1)

# gate MODE A_DIR B_DIR -> prints "n_checks n_refused n_failed_A"; exit 1 on any gate failure.
#   MODE pc0: B ran without RANKSKIP and must equal A in every output and in the full summary except wall fields.
#   MODE b:   IDENTITY (outputs; summary outside phases, rank_checks and the wall field) and RANK-SOUND (section 4).
gate() { python3 -I - "$@" <<'PY'
import gzip, json, sys
mode, a, b = sys.argv[1:]
if gzip.open(a + "/dexact.jsonl.gz").read() != open(b + "/dexact.jsonl", "rb").read(): sys.exit("dexact differs")
if open(a + "/quotient.json", "rb").read() != open(b + "/quotient.json", "rb").read(): sys.exit("quotient differs")
A, Bs = json.load(open(a + "/pipeline.summary.json")), json.load(open(b + "/pipeline.summary.json"))
def strip(o, drop=()):
    if isinstance(o, dict): return {q: strip(v) for q, v in o.items() if not q.endswith("wall_ns") and q not in drop}
    if isinstance(o, list): return [strip(v) for v in o]
    return o
WALL = ("pipeline_wall_ns_practicality_only",)
if mode == "pc0":
    if strip(A, WALL) != strip(Bs, WALL): sys.exit("pc0: summary differs")
    ra = A["rank_checks"]; print(len(ra), 0, sum(c["result"]["rank_certificate"] is None for c in ra)); sys.exit(0)
if strip(A, WALL + ("phases", "rank_checks")) != strip(Bs, WALL + ("phases", "rank_checks")): sys.exit("IDENTITY: summary differs")
ra, rb = A["rank_checks"], Bs["rank_checks"]
if [c["b_count"] for c in ra] != [c["b_count"] for c in rb]: sys.exit("RANK: checkpoint schedule differs")
ref = 0
for ca, cb in zip(ra, rb):
    if cb["result"]["method"] == "structural-precheck":
        if ca["result"]["rank_certificate"] is not None: sys.exit("RANK-SOUND: a refused check succeeded in A")
        if cb["result"]["rank_certificate"] is not None or cb["result"]["kernel"] is not None: sys.exit("RANK-SOUND: refusal carries a kernel")
        ref += 1
    elif strip(ca["result"]) != strip(cb["result"]): sys.exit("RANK: a Lanczos check differs from A")
print(len(ra), ref, sum(c["result"]["rank_certificate"] is None for c in ra))
PY
}
phases() { python3 -I -c 'import json,sys
d=json.load(open(sys.argv[1])); c=d.get("counts",{}); ph={p["phase"]:p["diagnostic_priced_bitops"] for p in d.get("phases",[])}
K=["model","factor_base","relations","linear_algebra","descent","verification","unattributed","walk","transport"]
print("\t".join([str(int(bool(d.get("phases")))), str(c.get("b_count","")), str(c.get("rank",""))]+[str(ph.get(k,"")) for k in K]))' "$1"; }

# Rows in the ladder's order; public inputs are checked against the ladder's committed public_sha256.
tail -n +2 "$LRUN/results.tsv" | cut -f1,2,4 > "$S/log/rows.txt"; [ "$(wc -l < "$S/log/rows.txt")" = 96 ] || die "ladder results.tsv does not have 96 rows"
target() { local p=$1 i=$2 sha=$3 id pub; id=$(printf %04d "$i")
  pub=$(find "$SL/targets/p$p" -path "*-$id/public.json" | head -1); [ -f "$pub" ] || die "no public.json for p$p t$id"
  [ "$(sha256sum < "$pub" | cut -c1-64)" = "$sha" ] || die "public.json for p$p t$id differs from the ladder"; echo "$pub"; }

# PC0 (section 4): the first two ladder rows, rankskip binary WITHOUT RANKSKIP, equal arm A in full.
head -2 "$S/log/rows.txt" | while read -r p i sha; do
  tag="p$p-t$(printf %04d "$i")"; pub=$(target "$p" "$i" "$sha") || exit 1; cs=$("$GEN" seed --nonce "$NONCE" --p "$p" --index "$i" --role ladder-collect)
  timed "pc0-$tag" env "${FLAGS[@]}" "$B" prepare "$pub" "$cs" "$S/out/pc0-$tag" || die "PC0 run failed on $tag"
  gate pc0 "$SL/out/$tag" "$S/out/pc0-$tag" > /dev/null || die "PC0: rankskip binary without RANKSKIP differs from ladder on $tag"
done || exit 1
echo "pc0=pass" > "$S/out/controls.kv"

# Main loop (section 3): arm B on every ladder row, in the ladder's order.
printf 'p\tindex\tl\tpublic_sha256\texit\tready\tb_count\trank\tcpu_s\tmodel\tfactor_base\trelations\tlinear_algebra\tdescent\tverification\tunattributed\twalk\ttransport\tn_checks\tn_refused\tn_failed_A\n' > "$S/out/results.tsv"
while read -r p i sha; do
  tag="p$p-t$(printf %04d "$i")"; pub=$(target "$p" "$i" "$sha") || exit 1; cs=$("$GEN" seed --nonce "$NONCE" --p "$p" --index "$i" --role ladder-collect)
  timed "$tag" env "${FLAGS[@]}" RANKSKIP=1 "$B" prepare "$pub" "$cs" "$S/out/$tag" < /dev/null; rc=$?
  [ "$rc" = 0 ] || die "arm B exited $rc on $tag (arm A exited 0 on every row)"
  g=$(gate b "$SL/out/$tag" "$S/out/$tag" 2> "$S/log/gate-$tag.err") || die "gate failed on $tag: $(cat "$S/log/gate-$tag.err")"
  read -r u s _ < "$S/log/$tag.time"; cpu=$(python3 -I -c "print(round($u+$s,3))")
  l=$(python3 -I -c 'import json,sys; print(json.load(open(sys.argv[1]))["l"])' "$pub"); ph=$(phases "$S/out/$tag/pipeline.summary.json")
  printf '%s\t%s\t%s\t%s\t0\t%s\t%s\t%s\n' "$p" "$i" "$l" "$sha" "$(echo "$ph" | cut -f1-3)" "$cpu	$(echo "$ph" | cut -f4-)" "$(echo $g | tr ' ' '\t')" >> "$S/out/results.tsv"
  gzip -n -9 "$S/out/$tag"/*.jsonl 2>/dev/null; true
  echo "$i $p" > "$S/log/progress.txt"
done < "$S/log/rows.txt" || exit 1
echo "gates=pass" >> "$S/out/controls.kv"
python3 -I "$LANE/analyze.py" "$LRUN/results.tsv" "$S/out/results.tsv" "$S/out/analysis.json" || die "analysis failed"
cat "$S/out/analysis.json"
