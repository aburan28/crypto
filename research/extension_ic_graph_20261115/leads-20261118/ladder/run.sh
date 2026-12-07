#!/usr/bin/env bash
# ladder frozen runner (PROTOCOL.md).
# Usage: S1=<l1c1-cost run-1 scratch> S=<empty scratch> bash run.sh
set -uo pipefail
: "${S1:?}" "${S:?}"
LANE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); RUNS1="$LANE/../l1c1-cost/runs"; QRUN="$LANE/../quadtab/runs"
REPO=$(cd "$LANE" && git rev-parse --show-toplevel)
mkdir -p "$S" && [ -z "$(ls -A "$S")" ] || { echo "S must be empty"; exit 2; }
mkdir -p "$S/log" "$S/out" "$S/targets"
die() { echo "STOP: $*" | tee -a "$S/log/stop.txt"; exit 1; }
(cd "$LANE" && sha256sum -c SOURCES.sha256 > "$S/log/sources.check") || die "lane sources differ from SOURCES.sha256"
GEN="$S1/bin/fresh-scaling-gen"
grep -q "$(sha256sum < "$GEN" | cut -c1-64) .*/fresh-scaling-gen\$" "$RUNS1/build.log" || die "generator differs from run-1 build.log"
cat "$RUNS1"/RAW.sha256.part* > "$S/log/raw1.sha256"
(cd "$S1" && grep -E '  targets/p1009/public-[0-9]{4}/public\.json$' "$S/log/raw1.sha256" | sha256sum -c --quiet) || die "run-1 public inputs differ from RAW.sha256"
timed() { local name=$1; shift; local TIMEFORMAT='%U %S %R'; { time "$@" > "$S/log/$name.out" 2> "$S/log/$name.err" ; } 2> "$S/log/$name.time"; }
SCRATCH="$S/build" OUT="$S/bin" bash "$LANE/build/build.sh" > "$S/log/build.out" 2> "$S/log/build.err" || die "build failed"
B="$S/bin/ladder_prepare"
FLAGS=(RELROOTS=1 FROBSPLIT=1 INVTAB=1 FDSQ=1 LASMALL=1 DIVLEAD=1 QUADTAB=1)

# Nonce (section 4): freeze commit C, H = sha256(PROTOCOL.md), first drand round at or after C's committer time + 600 s.
C=$(cd "$REPO" && git log --diff-filter=A --format=%H -- "$LANE/SOURCES.sha256" | tail -1); [ -n "$C" ] || die "no freeze commit"
H=$(sha256sum < "$LANE/PROTOCOL.md" | cut -c1-64)
T=$(cd "$REPO" && git show -s --format=%ct "$C")
R=$(( (T + 600 - 1595431050 + 29) / 30 + 1 ))
X=$(curl -s -m 30 "https://api.drand.sh/public/$R" | python3 -I -c 'import json,sys; d=json.load(sys.stdin); assert d["round"]=='"$R"'; print(d["randomness"])' 2>/dev/null)
if [ -z "$X" ]; then R=0; X=$(cd "$REPO" && git show -s --format=%T "$C"); echo "drand_fallback=1" > "$S/log/nonce.txt"; fi
NONCE=$("$GEN" nonce --protocol-sha256 "$H" --commit "$C" --drand-round "$R" --drand-randomness "$X")
printf 'nonce=%s\nprotocol_sha256=%s\nfreeze_commit=%s\ndrand_round=%s\ndrand_randomness=%s\n' "$NONCE" "$H" "$C" "$R" "$X" >> "$S/log/nonce.txt"

phases() { python3 -I -c 'import json,sys
d=json.load(open(sys.argv[1])); c=d.get("counts",{}); ph={p["phase"]:p["diagnostic_priced_bitops"] for p in d.get("phases",[])}
K=["model","factor_base","relations","linear_algebra","descent","verification","unattributed","walk","transport"]
print("\t".join([str(int(bool(d.get("phases")))), str(c.get("b_count","")), str(c.get("rank",""))]+[str(ph.get(k,"")) for k in K]))' "$1"; }

# PC (section 5): at p = 1009 the ladder binary reproduces the quadtab run's arm B costs on the first two run-1 targets.
N1=$(sed -n 's/^nonce=//p' "$RUNS1/nonce.txt")
for i in $(head -2 "$S1/out/measured.txt"); do
  id=$(printf %04d "$i"); cs=$("$GEN" seed --nonce "$N1" --p 1009 --index "$i" --role l1c1-collect)
  timed "pc-t$id" env "${FLAGS[@]}" "$B" prepare "$S1/targets/p1009/public-$id/public.json" "$cs" "$S/out/pc-t$id" || die "PC run failed on t$id"
  python3 -I -c 'import json,sys
d=json.load(open(sys.argv[1])); ph={p["phase"]:int(p["diagnostic_priced_bitops"]) for p in d["phases"]}
got=[ph["relations"], sum(v for k,v in ph.items() if k!="descent"), ph["descent"], ph["linear_algebra"]]
row=[l.rstrip("\n").split("\t") for l in open(sys.argv[2]) if l.split("\t")[0]==sys.argv[3]]
sys.exit(0 if len(row)==1 and [int(row[0][j]) for j in (6,7,8,13)]==got else 1)' "$S/out/pc-t$id/pipeline.summary.json" "$QRUN/results.tsv" "$i" || die "PC: ladder binary does not reproduce quadtab arm B on t$id"
done
echo "pc=pass" > "$S/out/controls.kv"

# Main loop (section 3): index-major, size order rotated by index; every row is kept, failures included.
SIZES=(383 661 1009 1511); NT=24; CPU_CAP=10800
printf 'p\tindex\tl\tpublic_sha256\texit\tready\tb_count\trank\tcpu_s\tmodel\tfactor_base\trelations\tlinear_algebra\tdescent\tverification\tunattributed\twalk\ttransport\n' > "$S/out/results.tsv"
spent=0
for ((i = 0; i < NT; i++)); do
  for ((k = 0; k < 4; k++)); do
    p=${SIZES[$(((i + k) % 4))]}; id=$(printf %04d "$i"); tag="p$p-t$id"
    "$GEN" gen --nonce "$NONCE" --p "$p" --index "$i" --kind public --out "$S/targets/p$p" > "$S/log/gen-$tag.out" 2>&1 || die "generator failed on $tag"
    pub=$(find "$S/targets/p$p" -path "*-$id/public.json" | head -1); [ -f "$pub" ] || die "no public.json for $tag"
    "$GEN" check "$pub" > "$S/log/check-$tag.out" 2>&1 || die "public-input check failed on $tag"
    cs=$("$GEN" seed --nonce "$NONCE" --p "$p" --index "$i" --role ladder-collect)
    timed "$tag" env "${FLAGS[@]}" "$B" prepare "$pub" "$cs" "$S/out/$tag"; rc=$?
    read -r u s _ < "$S/log/$tag.time"; cpu=$(python3 -I -c "print(round($u+$s,3))"); spent=$(python3 -I -c "print(round($spent+$cpu,3))")
    l=$(python3 -I -c 'import json,sys; print(json.load(open(sys.argv[1]))["l"])' "$pub"); sha=$(sha256sum < "$pub" | cut -c1-64)
    if [ -f "$S/out/$tag/pipeline.summary.json" ]; then ph=$(phases "$S/out/$tag/pipeline.summary.json"); else ph=$(printf '0\t\t\t\t\t\t\t\t\t\t\t'); fi
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$p" "$i" "$l" "$sha" "$rc" "$(echo "$ph" | cut -f1-3)" "$cpu	$(echo "$ph" | cut -f4-)" >> "$S/out/results.tsv"
    gzip -n -9 "$S/out/$tag"/*.jsonl 2>/dev/null; true
    echo "$i $p spent=$spent" > "$S/log/progress.txt"
  done
  python3 -I -c "import sys; sys.exit(0 if $spent < $CPU_CAP else 1)" || { echo "budget_truncated=1 after index $i" >> "$S/out/controls.kv"; break; }
done
python3 -I "$LANE/analyze.py" "$S/out/results.tsv" "$S/out/analysis.json" || die "analysis failed"
cat "$S/out/analysis.json"
