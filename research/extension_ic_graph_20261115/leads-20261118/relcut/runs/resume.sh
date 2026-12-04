#!/usr/bin/env bash
# relcut frozen runner (PROTOCOL.md). Arms A (qsplit baseline, CROSSMUL unset) and B (CROSSMUL=1) on the same
# binary, counted, one target at a time. Each target's working dir is hashed, its metrics recorded, then
# DELETED before the next (disk-bounded: only manifests, summaries and the results table survive). Held-out
# p1009 cohort t0000..t0127 (F2) plus the 96 ladder rows (F1). Every output is [pcc:unverified].
# Usage: S1=<l1c1-cost run scratch> SL=<ladder run scratch> S=<empty scratch> [SQ=<qsplit run scratch>] [LOCK=<heavy lock>] bash run.sh
set -uo pipefail
: "${S1:?}" "${SL:?}" "${S:?}"
LANE="/home/user/crypto/research/extension_ic_graph_20261115/leads-20261118/relcut"   # resume: pinned to the frozen lane
L1C=$(cd "$LANE/../l1c1-cost" && pwd); L1R="$L1C/runs"; LRUN=$(cd "$LANE/../ladder/runs" && pwd); QRUN=$(cd "$LANE/../qsplit/runs" && pwd)
COMPOSE="$LANE/../e2e-l1c1/compose.per-target.json"
mkdir -p "$S"   # resume: reuse the partial dir
mkdir -p "$S/log" "$S/out/run" "$S/w"
die() { echo "STOP: $*" | tee -a "$S/log/stop.txt"; exit 1; }
locked() { if [ -n "${LOCK:-}" ]; then flock "$LOCK" "$@"; else "$@"; fi; }
(cd "$LANE" && sha256sum -c SOURCES.sha256 > "$S/log/sources.check") || die "lane sources differ from SOURCES.sha256"

# ---- constants (PROTOCOL.md sections 3, 4) ----
HELD_FIRST=0; HELD_LAST=127          # held-out frozen l1c1-cost p1009 cohort t0000..t0127 (128)
DEV_TARGETS=" 0 1 2 50 "             # relcut dev targets (README s4; red team t0002, t0050): marked, kept, paired
BOOT_SEED=20261204
# frozen qsplit baseline pins (F3): the committed det (arm A relations = results.tsv column 6) and the RAW list.
QRES_SHA=71841bec4c75d76c6a95629fd575844cdafa9ec15b6aa1e7c5e538a9b7e373e5
QRAW_SHA=9b98160aff18a1a35b663732aebcec9760e9412107313a817b8c09d22288500c
[ "$(sha256sum < "$QRUN/results.tsv" | cut -c1-64)" = "$QRES_SHA" ] || die "frozen qsplit results.tsv differs from its pinned sha256"
cat "$QRUN"/RAW.sha256.part* > "$S/log/qraw.sha256"
[ "$(sha256sum < "$S/log/qraw.sha256" | cut -c1-64)" = "$QRAW_SHA" ] || die "frozen qsplit RAW list differs from its pinned sha256"
[ "$(cut -c1-64 "$QRUN/RAW.sha256.sha256")" = "$QRAW_SHA" ] || die "qsplit RAW.sha256.sha256 differs from the pinned digest"

# ---- custody (section 4): the l1c1-cost generator, held-out inputs, and the ladder inputs ----
GEN="$S1/bin/fresh-scaling-gen"
grep -q "^$(sha256sum < "$GEN" | cut -c1-64)  .*/fresh-scaling-gen\$" "$L1R/build.log" || die "generator differs from the l1c1-cost build.log"
cat "$L1R"/RAW.sha256.part* > "$S/log/raw1.sha256"
: > "$S/log/held.files"
for ((i = HELD_FIRST; i <= HELD_LAST; i++)); do id=$(printf %04d "$i")
  printf '%s\n' "targets/p1009/public-$id/public.json" "out/t$id/pipeline.summary.json" "out/t$id/target.primary.tsv" >> "$S/log/held.files"; done
awk 'NR==FNR{w[$0]=1; next} ($2 in w)' "$S/log/held.files" "$S/log/raw1.sha256" > "$S/log/held.sha256"
[ "$(wc -l < "$S/log/held.sha256")" = "$(wc -l < "$S/log/held.files")" ] || die "a held-out input is missing from the l1c1-cost RAW list"
(cd "$S1" && sha256sum -c --quiet "$S/log/held.sha256") || die "held-out inputs differ from the l1c1-cost RAW list"
L1NONCE=$(sed -n 's/^nonce=//p' "$L1R/nonce.txt"); [ -n "$L1NONCE" ] || die "no l1c1-cost nonce"
cat "$LRUN"/RAW.sha256.part* > "$S/log/rawL.sha256"
[ "$(sha256sum < "$S/log/rawL.sha256" | cut -c1-64)" = "$(cut -c1-64 "$LRUN/RAW.sha256.sha256")" ] || die "ladder RAW list differs from its committed digest"
(cd "$SL" && grep -E '  out/p[0-9]+-t[0-9]{4}/(dexact\.jsonl\.gz|quotient\.json|pipeline\.summary\.json)$' "$S/log/rawL.sha256" | sha256sum -c --quiet) || die "ladder outputs differ from the ladder RAW list"
LNONCE=$(sed -n 's/^nonce=//p' "$LRUN/nonce.txt"); [ -n "$LNONCE" ] || die "no ladder nonce"
echo "custody=pass" > "$S/out/controls.kv"

# ---- build (section 2): one patched tree, two binaries. Reuses CARGO_TARGET_DIR if the caller sets it ----
locked env SCRATCH="$S/build" OUT="$S/bin" bash "$LANE/build/build.sh" > "$S/log/build.out" 2> "$S/log/build.err" || die "build failed ($(tail -1 "$S/log/build.err"))"
BP="$S/bin/relcut_prepare"; BL="$S/bin/relcut_prepare_ladder"
BPSHA=$(sha256sum < "$BP" | cut -c1-64); BLSHA=$(sha256sum < "$BL" | cut -c1-64)
FLAGS="RELROOTS=1 FROBSPLIT=1 INVTAB=1 FDSQ=1 LASMALL=1 DIVLEAD=1 QUADTAB=1 FQKARA=1 QSPLIT=1 DEGSKIP=1"

# arm BIN CM PUB CS W ARM : run one arm (CM is empty for A, "CROSSMUL=1" for B); writes W/ARM/*
run_arm() { local bin=$1 cm=$2 pub=$3 cs=$4 W=$5 a=$6; mkdir -p "$W/$a"
  local TIMEFORMAT='%U %S %R'
  { time locked env $FLAGS $cm "$bin" prepare "$pub" "$cs" "$W/$a" > "$W/$a.out" 2> "$W/$a.err"; } 2> "$W/$a.time"; }

# gate W : IDENTITY + PHASES + RANK on arm A/B, and extract the metrics + per-arm hashes. Prints one tab line:
#   relA relB frontA frontB descent la d_exact candidates refused shaDexA shaDexB shaQuoA shaQuoB shaSumA shaSumB
gate() { python3 -I - "$1" <<'PY'
import hashlib, json, sys
W = sys.argv[1]
h = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest()
dA, dB = open(f"{W}/A/dexact.jsonl", "rb").read(), open(f"{W}/B/dexact.jsonl", "rb").read()
if dA != dB: sys.exit("IDENTITY: dexact differs between arms")
qA, qB = open(f"{W}/A/quotient.json", "rb").read(), open(f"{W}/B/quotient.json", "rb").read()
if qA != qB: sys.exit("IDENTITY: quotient differs between arms")
A = json.load(open(f"{W}/A/pipeline.summary.json")); B = json.load(open(f"{W}/B/pipeline.summary.json"))
WALL = ("pipeline_wall_ns_practicality_only",)
def strip(o, drop=()):
    if isinstance(o, dict): return {k: strip(v, drop) for k, v in o.items() if not k.endswith("wall_ns") and k not in drop}
    if isinstance(o, list): return [strip(v, drop) for v in o]
    return o
if strip(A, WALL + ("phases", "rank_checks")) != strip(B, WALL + ("phases", "rank_checks")): sys.exit("IDENTITY: summary differs outside phases/rank_checks/wall")
if strip(A["rank_checks"]) != strip(B["rank_checks"]): sys.exit("RANK: rank checks differ between arms")
if A["counts"] != B["counts"]: sys.exit("IDENTITY: counts (candidate/refusal) differ between arms")
pa = {p["phase"]: int(p["diagnostic_priced_bitops"]) for p in A["phases"]}
pb = {p["phase"]: int(p["diagnostic_priced_bitops"]) for p in B["phases"]}
if set(pa) != set(pb) or "relations" not in pa: sys.exit("PHASES: phase lists differ or no relations phase")
if any(pa[k] != pb[k] for k in pa if k != "relations"): sys.exit("PHASES: a phase other than relations differs between arms")
front = lambda ph: sum(v for k, v in ph.items() if k != "descent")
c = A["counts"]
print("\t".join(str(x) for x in (
    pa["relations"], pb["relations"], front(pa), front(pb), pa["descent"], pa.get("linear_algebra", 0),
    A["d_exact_classes"], c["candidates"], c["refused"],
    h(f"{W}/A/dexact.jsonl"), h(f"{W}/B/dexact.jsonl"), h(f"{W}/A/quotient.json"), h(f"{W}/B/quotient.json"),
    h(f"{W}/A/pipeline.summary.json"), h(f"{W}/B/pipeline.summary.json"))))
PY
}
lof() { python3 -I -c 'import json,sys; print(json.load(open(sys.argv[1]))["l"])' "$1"; }
# frozen qsplit arm-B relations (the ten-flag baseline = relcut arm A): r[6] 0-indexed per qsplit analyze.py,
# i.e. awk field 7 (t0000=958288317754, t0001=839035246198, t0002=935561686478, t0050=1008933612936).
qrelB() { awk -F'\t' -v i="$1" '$1==i{print $7}' "$QRUN/results.tsv"; }

# ---- target list (section 3): held-out p1009 then the 96 ladder rows ----
: > "$S/out/rows.tsv"
for ((i = HELD_FIRST; i <= HELD_LAST; i++)); do id=$(printf %04d "$i"); pub="$S1/targets/p1009/public-$id/public.json"
  cs=$(locked "$GEN" seed --nonce "$L1NONCE" --p 1009 --index "$i" --role l1c1-collect)
  [ "$cs" = "$(awk -F'\t' 'NR==2{print $4}' "$S1/out/t$id/target.primary.tsv")" ] || die "regenerated collect seed differs from target.primary.tsv on t$id"
  printf 'heldout\t1009\t%s\t%s\t%s\t%s\n' "$i" "$(sha256sum < "$pub" | cut -c1-64)" "$cs" "$pub" >> "$S/out/rows.tsv"; done
tail -n +2 "$LRUN/results.tsv" | cut -f1,2,4 | while read -r p i sha; do id=$(printf %04d "$i")
  pub=$(find "$SL/targets/p$p" -path "*-$id/public.json" | head -1); [ -f "$pub" ] || die "no ladder public for p$p t$id"
  [ "$(sha256sum < "$pub" | cut -c1-64)" = "$sha" ] || die "ladder public p$p t$id differs from results.tsv"
  cs=$(locked "$GEN" seed --nonce "$LNONCE" --p "$p" --index "$i" --role ladder-collect)
  printf 'ladder\t%s\t%s\t%s\t%s\t%s\n' "$p" "$i" "$sha" "$cs" "$pub"; done >> "$S/out/rows.tsv" || exit 1
EXPECT=$(( HELD_LAST - HELD_FIRST + 1 + 96 ))
[ "$(wc -l < "$S/out/rows.tsv")" = "$EXPECT" ] || die "target list has $(wc -l < "$S/out/rows.tsv") rows, expected $EXPECT"

# ---- streaming arms A/B, one target at a time, working dir deleted after each (section 3) ----
[ -f "$S/out/results.tsv" ] || printf 'stratum\tp\tindex\tpublic_sha256\tl\tdev\texit_A\texit_B\trelations_A\trelations_B\tfront_A\tfront_B\tdescent\tlinear_algebra\td_exact\tcandidates\trefused\tcpu_A\tcpu_B\tpc0\tdexact_sha_A\tdexact_sha_B\tquotient_sha_A\tquotient_sha_B\tsummary_sha_A\tsummary_sha_B\n' > "$S/out/results.tsv"
while IFS=$'\t' read -r st p i sha cs pub; do
  id=$(printf %04d "$i"); tag="$st-p$p-t$id"; W="$S/w/$tag"
  [ -f "$S/out/run/$tag.run.json" ] && continue   # resume: skip done target
  rm -rf "$W"; mkdir -p "$W"
  bin=$BP; [ "$p" != 1009 ] && bin=$BL
  run_arm "$bin" "" "$pub" "$cs" "$W" A; rcA=$?
  run_arm "$bin" "CROSSMUL=1" "$pub" "$cs" "$W" B; rcB=$?
  [ "$rcA" = 0 ] || die "arm A exited $rcA on $tag: $(tail -1 "$W/A.err")"
  [ "$rcB" = 0 ] || die "arm B exited $rcB on $tag: $(tail -1 "$W/B.err")"
  g=$(gate "$W" 2> "$S/log/gate-$tag.err") || die "gate failed on $tag: $(cat "$S/log/gate-$tag.err")"
  relA=$(echo "$g" | cut -f1); shaDexA=$(echo "$g" | cut -f10); shaQuoA=$(echo "$g" | cut -f12)
  # PC0 (section 4): held-out arm A relations must equal the frozen qsplit det (results.tsv column 6)
  pc0=na
  if [ "$st" = heldout ]; then
    qrel=$(qrelB "$i"); [ -n "$qrel" ] || die "no frozen qsplit relations for index $i"
    [ "$relA" = "$qrel" ] || die "PC0: arm A relations ($relA) != frozen qsplit relations ($qrel) on $tag"
    pc0=ok
    if [ -n "${SQ:-}" ] && [ -f "$SQ/out/t$id/B/dexact.jsonl.gz" ]; then   # optional strongest cross-check
      zcat "$SQ/out/t$id/B/dexact.jsonl.gz" | cmp -s - "$W/A/dexact.jsonl" || die "PC0: arm A dexact differs from the frozen qsplit arm-B output on $tag"
      cmp -s "$SQ/out/t$id/B/quotient.json" "$W/A/quotient.json" || die "PC0: arm A quotient differs from the frozen qsplit arm-B output on $tag"
      pc0=ok-xcheck
    fi
  fi
  read -r uA sA _ < "$W/A.time"; read -r uB sB _ < "$W/B.time"
  cpuA=$(python3 -I -c "print(round($uA+$sA,3))"); cpuB=$(python3 -I -c "print(round($uB+$sB,3))")
  dev=0; case "$DEV_TARGETS" in *" $i "*) [ "$st" = heldout ] && dev=1;; esac
  IFS=$'\t' read -r relAx relBx frontA frontB descent la dexc cand ref sdexA sdexB squoA squoB ssumA ssumB <<< "$g"
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
    "$st" "$p" "$i" "$sha" "$(lof "$pub")" "$dev" "$rcA" "$rcB" "$relAx" "$relBx" "$frontA" "$frontB" "$descent" "$la" "$dexc" "$cand" "$ref" "$cpuA" "$cpuB" "$pc0" "$sdexA" "$sdexB" "$squoA" "$squoB" "$ssumA" "$ssumB" >> "$S/out/results.tsv"
  python3 -I - "$S/out/run/$tag.run.json" "$BPSHA" "$BLSHA" "$p" "$cs" "$sha" "$g" "$pc0" <<'PY'
import json, sys
out, bpsha, blsha, p, cs, sha, g, pc0 = sys.argv[1:]
f = g.split("\t")
json.dump({"schema": "relcut.run/v1", "pcc": "unverified", "binary_sha256": bpsha if p == "1009" else blsha,
           "collect_seed": cs, "public_sha256": sha, "pc0": pc0,
           "relations_A": int(f[0]), "relations_B": int(f[1]), "front_A": int(f[2]), "front_B": int(f[3]),
           "descent": int(f[4]), "linear_algebra": int(f[5]), "d_exact": int(f[6]), "candidates": int(f[7]), "refused": int(f[8]),
           "dexact_sha256_A": f[9], "dexact_sha256_B": f[10], "quotient_sha256_A": f[11], "quotient_sha256_B": f[12],
           "summary_sha256_A": f[13], "summary_sha256_B": f[14]}, open(out, "w"), indent=1)
PY
  rm -rf "$W"   # streaming delete: keep only manifests, summaries and the results table
  echo "$tag done" > "$S/log/progress.txt"
done < "$S/out/rows.tsv" || exit 1
echo "gates=pass" >> "$S/out/controls.kv"
python3 -I "$LANE/analyze.py" "$S/out/results.tsv" "$COMPOSE" "$S/out/analysis.json" || die "analysis failed"
cat "$S/out/analysis.json"
