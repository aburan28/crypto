#!/usr/bin/env bash
# run_ladder_combined.sh — the exponent ladder on the combined recipe
# (cube-root goal 3, conductor T-65; ladder/amendment-combined/AMENDMENT.md).
#
# Modeled on ../run.sh (the frozen ladder runner), with the combined
# recipe: the arm_ladder_combined binary (the combined tree + the ladder
# instrument) and the combined flags (STICK=1 W8=1 SHAREDBFAST=1) on top
# of the ladder's frozen flag set. The instrument verification (the t0000
# p1009 reproduction of the combined round's X arm, every phase exact —
# el/verify-t0000 vs cb-run3/out/t0000/X) is recorded separately; the
# frozen ladder's PC-against-quadtab control does not apply (the combined
# recipe is not the quadtab pipeline).
#
# Usage: S1=<l1c1-cost run-1 scratch> S=<empty scratch> EL_BIN=<arm_ladder_combined> \
#        COMBINED_BIN=<arm_combined_prepare, optional for the in-runner PC> bash run_ladder_combined.sh
set -uo pipefail
: "${S1:?}" "${S:?}" "${EL_BIN:?}"
LANE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); RUNS1="$LANE/../l1c1-cost/runs"
REPO=$(cd "$LANE" && git rev-parse --show-toplevel)
mkdir -p "$S" && [ -z "$(ls -A "$S")" ] || { echo "S must be empty"; exit 2; }
mkdir -p "$S/log" "$S/out" "$S/targets"
die() { echo "STOP: $*" | tee -a "$S/log/stop.txt"; exit 1; }
(cd "$LANE" && sha256sum -c SOURCES.sha256 > "$S/log/sources.check") || die "lane sources differ from SOURCES.sha256"
GEN="$S1/bin/fresh-scaling-gen"
[ -x "$GEN" ] || die "seed generator missing ($GEN)"
# The generator control, adapted to the reconstructed run-1 tree (s1): the
# ladder's build.log records the ORIGINAL run-1 generator binary (98b623a4...),
# but s1's fresh-scaling-gen is a faithful REBUILD from the pinned sources
# (reconstruct_s1.sh verifies the sources against the l1c1-cost pin and records
# the rebuild hash in $S1/log/gen_binary.sha256) — the C1/C2/C3/combined rounds
# all used this same s1 generator. The control is therefore the recorded
# rebuild hash (source-identity), not the original binary hash; the build.log
# mismatch is recorded, not hidden.
GHASH=$(sha256sum < "$GEN" | cut -c1-64)
[ -f "$S1/log/gen_binary.sha256" ] || die "generator rebuild record missing ($S1/log/gen_binary.sha256)"
grep -q "^$GHASH " "$S1/log/gen_binary.sha256" || die "generator differs from the recorded pinned-source rebuild ($S1/log/gen_binary.sha256)"
echo "generator=$GHASH (pinned-source rebuild; the run-1 build.log binary 98b623a4... differs — rebuilt on this host, the C1/C2/C3/combined precedent)" > "$S/log/gen_provenance.txt"
cat "$RUNS1"/RAW.sha256.part* > "$S/log/raw1.sha256"
# run-1 provenance: s1's p1009 targets match their RAW.sha256 entries. The
# full run-1 set is 144; s1 is the 128-target reconstruction the C-rounds
# used (public-0000..0127, reconstruct_s1.sh verified 128/128) — the 16 beyond
# are not in s1 and are not checked. The ladder generates its own targets
# (indices 0-23 under the ladder nonce); the PC control uses s1's t0000.
(cd "$S1" && grep -E '  targets/p1009/public-[0-9]{4}/public\.json$' "$S/log/raw1.sha256" | while read -r h p; do if [ -f "$p" ]; then printf '%s  %s\n' "$h" "$p"; fi; done | sha256sum -c --quiet) || die "s1 run-1 public inputs differ from RAW.sha256"
timed() { local name=$1; shift; local TIMEFORMAT='%U %S %R'; { time "$@" > "$S/log/$name.out" 2> "$S/log/$name.err" ; } 2> "$S/log/$name.time"; }
B="$EL_BIN"
[ -x "$B" ] || die "arm_ladder_combined missing ($B)"
# The combined flags: the ladder's frozen flag set + STICK=1 W8=1 SHAREDBFAST=1.
FLAGS=(RELROOTS=1 FROBSPLIT=1 INVTAB=1 FDSQ=1 LASMALL=1 DIVLEAD=1 QUADTAB=1 FQKARA=1 QSPLIT=1 DEGSKIP=1 STICK=1 W8=1 SHAREDBFAST=1)

# Nonce (PROTOCOL.md §4): the ladder nonce (freeze commit C, H = sha256(PROTOCOL.md),
# first drand round at or after C's committer time + 600 s) — the same nonce the
# frozen ladder used, so the combined recipe runs on the identical targets.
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

# Instrument control: at p = 1009 the ladder binary is rank-ready on the first
# run-1 target, and (when COMBINED_BIN is given) reproduces the combined arm's
# relations / LA / descent costs on it — the patch_ladder no-op at p1009.
i0=$(head -1 "$S1/out/measured.txt"); id0=$(printf %04d "$i0")
cs0=$("$GEN" seed --nonce "$(sed -n 's/^nonce=//p' "$RUNS1/nonce.txt")" --p 1009 --index "$i0" --role l1c1-collect)
timed "pc-t$id0" env "${FLAGS[@]}" "$B" prepare "$S1/targets/p1009/public-$id0/public.json" "$cs0" "$S/out/pc-t$id0" || die "PC run failed on t$id0"
python3 -I -c 'import json,sys
d=json.load(open(sys.argv[1])); ph={p["phase"]:int(p["diagnostic_priced_bitops"]) for p in d["phases"]}
sys.exit(0 if d.get("counts",{}).get("rank",0) > 0 and ph.get("relations",0) > 0 else 1)' "$S/out/pc-t$id0/pipeline.summary.json" || die "PC: ladder binary not rank-ready on t$id0"
if [ -n "${COMBINED_BIN:-}" ] && [ -x "${COMBINED_BIN:-/nonexistent}" ]; then
  timed "pcx-t$id0" env "${FLAGS[@]}" "$COMBINED_BIN" prepare "$S1/targets/p1009/public-$id0/public.json" "$cs0" "$S/out/pcx-t$id0" || die "PC combined run failed on t$id0"
  python3 -I -c 'import json,sys
a=json.load(open(sys.argv[1])); b=json.load(open(sys.argv[2]))
pa={p["phase"]:int(p["diagnostic_priced_bitops"]) for p in a["phases"]}
pb={p["phase"]:int(p["diagnostic_priced_bitops"]) for p in b["phases"]}
sys.exit(0 if all(pa.get(k)==pb.get(k) for k in ("relations","linear_algebra","descent")) else 1)' \
    "$S/out/pc-t$id0/pipeline.summary.json" "$S/out/pcx-t$id0/pipeline.summary.json" || die "PC: ladder binary does not reproduce the combined arm on t$id0"
  echo "pc=reproduces_combined" > "$S/out/controls.kv"
else
  echo "pc=rank_ready_only (combined-arm reproduction recorded separately: el/verify-t0000)" > "$S/out/controls.kv"
fi

# Main loop (PROTOCOL.md §3): index-major, size order rotated by index; every
# row is kept, failures included.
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
python3 -I "$LANE/amendment-1/analyze_a1.py" "$S/out/results.tsv" "$S/out/analysis_a1.json" || die "amendment-1 analysis failed"
cat "$S/out/analysis.json"