#!/usr/bin/env bash
# nagao-nof4 runner (DRAFT, not frozen; PROTOCOL.md). Arms A (unpruned), B (F4_PRUNE=3 with the span
# check) and C (back-substitution skip only) on the same binary, counted (HOOKS=1) on every target, a
# shadow subset, and a HOOKS=0 wall A/A + A/B section. Every output is [pcc:unverified].
# Usage: S1=<l1c1-cost run-1 scratch> SL=<ladder run scratch> S=<empty scratch> [LOCK=<heavy lock>] bash run.sh
set -uo pipefail
: "${S1:?}" "${SL:?}" "${S:?}"
LANE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); REPO=$(git -C "$LANE" rev-parse --show-toplevel)
L1C=$(cd "$LANE/../l1c1-cost" && pwd); L1R="$L1C/runs"; LRUN=$(cd "$LANE/../ladder/runs" && pwd)
COMPOSE="$LANE/../e2e-l1c1/compose.per-target.json"
mkdir -p "$S" && [ -z "$(ls -A "$S")" ] || { echo "S must be empty"; exit 2; }
mkdir -p "$S/log" "$S/out/run" "$S/w" "$S/fresh"
die() { echo "STOP: $*" | tee -a "$S/log/stop.txt"; exit 1; }
locked() { if [ -n "${LOCK:-}" ]; then flock "$LOCK" "$@"; else "$@"; fi; }
(cd "$LANE" && sha256sum -c SOURCES.sha256 > "$S/log/sources.check") || die "lane sources differ from SOURCES.sha256"

# ---- constants (PROTOCOL.md sections 3-6) ----
HELD_FIRST=12; HELD_LAST=127          # held-out frozen l1c1-cost targets t0012..t0127
FRESH_N=24; FRESH_POOL=64             # fresh cold p1009 targets: the first 24 rank-ready of indices 0..63
NCAP=8192; K=6; CHECK_CAP=2000000     # residual cap per arm; span-check combinations; cap on span checks
SHADOW_HELD=12; SHADOW_FRESH=4        # shadow subset: t0012..t0023, the first 4 fresh, ladder index 0 per p
WALL_N=24; WALL_ROUNDS=5              # wall: t0012..t0035, 5 rounds of {A, A2, B, C} in seeded order
MASK='PRUNE active after 3 replays: 97 of 125 trace rows live, ranks [3, 17, 27, 23, 18, 9]'
MASTER=$(printf '%s' 'isogeny-labs/crypto/nagao-nof4/v1' | sha256sum | cut -c1-64)
SRCD=$(sha256sum < "$LANE/SOURCES.sha256" | cut -c1-64)
NF=$(printf 'isogeny-labs/crypto/nagao-nof4/fresh/v1\0%s' "$SRCD" | sha256sum | cut -c1-64)
printf 'master=%s\nsources_digest=%s\nfresh_nonce=%s\nk=%s\ncheck_cap=%s\n' "$MASTER" "$SRCD" "$NF" "$K" "$CHECK_CAP" > "$S/out/seeds.kv"

# ---- custody (section 3) ----
(cd "$L1R" && grep ' RAW.sha256.part' COMMIT.sha256 | sha256sum -c --quiet) || die "l1c1-cost RAW parts differ from COMMIT.sha256"
cat "$L1R"/RAW.sha256.part* > "$S/log/rawL1.sha256"
GEN="$S1/bin/fresh-scaling-gen"; PREP="$S1/bin/l1c1_cost_frozen"
for b in "$GEN" "$PREP"; do grep -q "^$(sha256sum < "$b" | cut -c1-64)  .*/$(basename "$b")\$" "$L1R/build.log" || die "$b differs from the l1c1-cost build.log"; done
held_files() { local i id; for ((i = HELD_FIRST; i <= HELD_LAST; i++)); do id=$(printf %04d "$i")
  printf '%s\n' "out/t$id/dexact.jsonl.gz" "out/t$id/quotient.json" "out/t$id/pipeline.summary.json" "out/t$id/target.primary.tsv" \
    "out/t$id/arm-l1c1.primary.counted.det.json.gz" "targets/p1009/public-$id/public.json"
  [ "$i" -lt $((HELD_FIRST + WALL_N)) ] && echo "out/t$id/arm-l1c1.primary.wall.det.json.gz"; done; true; }
held_files > "$S/log/held.files"
awk 'NR==FNR{w[$0]=1; next} ($2 in w)' "$S/log/held.files" "$S/log/rawL1.sha256" > "$S/log/held.sha256"
[ "$(wc -l < "$S/log/held.sha256")" = "$(wc -l < "$S/log/held.files")" ] || die "a held-out input is missing from the l1c1-cost RAW list"
(cd "$S1" && sha256sum -c --quiet "$S/log/held.sha256") || die "held-out inputs differ from the l1c1-cost RAW list"
cat "$LRUN"/RAW.sha256.part* > "$S/log/rawL.sha256"
[ "$(sha256sum < "$S/log/rawL.sha256" | cut -c1-64)" = "$(cut -c1-64 "$LRUN/RAW.sha256.sha256")" ] || die "ladder RAW list differs from its committed digest"
(cd "$SL" && grep -E '  out/p[0-9]+-t[0-9]{4}/(dexact\.jsonl\.gz|quotient\.json|pipeline\.summary\.json)$' "$S/log/rawL.sha256" | sha256sum -c --quiet) || die "ladder outputs differ from the ladder RAW list"
LNONCE=$(sed -n 's/^nonce=//p' "$LRUN/nonce.txt"); [ -n "$LNONCE" ] || die "no ladder nonce"
echo "custody=pass" > "$S/out/controls.kv"

# ---- build (section 3) ----
locked env SCRATCH="$S/build" OUT="$S/bin" bash "$LANE/build/build.sh" > "$S/log/build.out" 2> "$S/log/build.err" || die "build failed"
BC="$S/bin/nof4_counted"; BW="$S/bin/nof4_wall"; BL="$S/bin/nof4_counted_ladder"; BCSHA=$(sha256sum < "$BC" | cut -c1-64); BWSHA=$(sha256sum < "$BW" | cut -c1-64)
grep -q "^b924f53ab1c82094ea16f5ffb6cbd75a5aa82bb551994e1d713351e4eac120ce  src/cryptanalysis/f4_fp.rs$" "$S/log/build.out" || die "patched f4_fp.rs differs from the reviewed one"

# seed STRATUM PUBLIC_SHA256 -> F4_PRUNE_SEED (stream nof4-spancheck/v1, section 5)
seed() { python3 -I -c 'import hashlib,sys; m,s,h=sys.argv[1:]; print(hashlib.sha256(b"nagao-nof4/spancheck/v1\0"+bytes.fromhex(m)+b"\0"+s.encode()+b"\0"+bytes.fromhex(h)).hexdigest()[:16])' "$MASTER" "$1" "$2"; }
# stage SRC W: the arm's statedir inputs, read-only copies
stage() { mkdir -p "$2"; cp "$1/pipeline.summary.json" "$1/quotient.json" "$2/"; zcat "$1/dexact.jsonl.gz" > "$2/dexact.jsonl"; }
# arm BIN HOOKS PUB CS W TAG ENV... : one arm run with exactly the given F4_* values; writes TAG.run.json
arm() { local bin=$1 hooks=$2 pub=$3 cs=$4 W=$5 tag=$6; shift 6; local rc
  locked env -u F4_PRUNE -u F4_PRUNE_CHECK -u F4_PRUNE_SEED -u F4_PRUNE_SHADOW -u F4_BASIS_HASH -u F4_BACKSKIP -u F4_STEPSTAT "$@" \
    "$bin" arm "$pub" "$cs" "$cs" "$NCAP" - "$W" l1c1 "$hooks" "$W/$tag" > "$W/$tag.log" 2>&1; rc=$?
  python3 -I - "$W/$tag" "$bin" "$rc" "$pub" "$cs" "$hooks" "$@" <<'PY'
import hashlib, json, os, sys
pre, b, rc, pub, cs, hooks, *env = sys.argv[1:]
h = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest() if os.path.exists(f) else None
json.dump({"schema": "nagao-nof4.run/v1", "pcc": "unverified", "binary_sha256": h(b), "exit": int(rc), "hooks": int(hooks),
           "env": dict(e.split("=", 1) for e in env), "public_sha256": h(pub), "collect_seed": cs, "stream_seed": cs,
           "det_sha256": h(pre + ".det.json"), "log_sha256": h(pre + ".log"), "bhash_sha256": h(pre + ".bhash.tsv")},
          open(pre + ".run.json", "w"), indent=1)
PY
  return $rc; }
# gate MODE W [FROZEN_DET_GZ]: section 4 gates on one target's counted runs; prints the metrics line
gate() { python3 -I - "$MASK" "$@" <<'PY'
import gzip, json, re, sys
mask, mode, W, *fr = sys.argv[1:]
det = lambda t: json.load(open(f"{W}/{t}.det.json"))
A, B, C = det("A"), det("B"), det("C")
if fr and open(f"{W}/A.det.json", "rb").read() != gzip.open(fr[0]).read(): sys.exit("REPRO: arm A det differs from the frozen det")
if len(A) != 27: sys.exit(f"IDENT: arm A det has {len(A)} keys, not 27")
for t, X in (("B", B), ("C", C)):
    d = [k for k in set(A) | set(X) if k != "counted" and json.dumps(A.get(k), sort_keys=True) != json.dumps(X.get(k), sort_keys=True)]
    if d: sys.exit(f"IDENT: arm {t} differs from A in {sorted(d)}")
bh = lambda t: [l.rstrip("\n").split("\t") for l in open(f"{W}/{t}.bhash.tsv")]
ha, hb, hc = bh("A"), bh("B"), bh("C")
key = lambda rows: [(r[0], r[5]) for r in rows]
if not (key(ha) == key(hb) == key(hc)): sys.exit("HASH: per-replay basis hashes differ between arms")
log = open(f"{W}/B.log").read()
n_rank, n_span, n_full = log.count("PRUNE redo: "), log.count("PRUNE spancheck redo: "), log.count("PRUNE redo-full: ")
if n_full != n_rank + n_span: sys.exit(f"REDO: {n_rank} + {n_span} redos but {n_full} full redone steps")
act = re.findall(r"^PRUNE active after .*$", log, re.M)
nag = lambda d: d["counted"]["components"]["nagao"]["bitops"]; win = lambda d: d["counted"]["window_bitops"]
cpu = lambda t: json.load(open(f"{W}/{t}.time.json"))["thread_cpu_ns"]
s = lambda i: sum(int(r[i]) for r in hb)
print("\t".join(str(x) for x in (A["processed"], len(hb), s(1), s(2), s(3), s(4), n_full, len(act), int(all(a == mask for a in act) and len(act) > 0),
      log.count("PRUNE recertify"), nag(A), nag(B), nag(C), win(A), win(B), win(C), cpu("A"), cpu("B"), cpu("C"))))
PY
}
# shadow gate W: the shadow runs equal B and C byte for byte, and every shadow hash equals its run's hash
shadow_gate() { python3 -I - "$1" <<'PY'
import sys
W = sys.argv[1]
for t in ("B", "C"):
    if open(f"{W}/{t}.det.json", "rb").read() != open(f"{W}/S{t}.det.json", "rb").read(): sys.exit(f"SHADOW: S{t} det differs from {t}")
    rows = [l.rstrip("\n").split("\t") for l in open(f"{W}/S{t}.bhash.tsv")]
    bad = [r[0] for r in rows if r[5] != r[6]]
    if bad: sys.exit(f"SHADOW: S{t} basis hash differs from the unpruned replay at ordinals {bad[:5]}")
    print(len(rows), sum(1 for r in rows if r[1] != "0"), end="\t" if t == "B" else "\n")
PY
}
front() { python3 -I -c 'import json,sys; d=json.load(open(sys.argv[1])); print(sum(int(p["diagnostic_priced_bitops"]) for p in d["phases"] if p["phase"]!="descent"))' "$1"; }
lof() { python3 -I -c 'import json,sys; print(json.load(open(sys.argv[1]))["l"])' "$1"; }

# ---- target list (section 3): held-out, fresh, ladder ----
: > "$S/out/rows.tsv"; : > "$S/out/refused.tsv"
for ((i = HELD_FIRST; i <= HELD_LAST; i++)); do id=$(printf %04d "$i"); pub="$S1/targets/p1009/public-$id/public.json"
  cs=$(awk -F'\t' 'NR==2{print $4}' "$S1/out/t$id/target.primary.tsv"); sha=$(sha256sum < "$pub" | cut -c1-64)
  [ "$sha" = "$(awk -F'\t' 'NR==2{print $2}' "$S1/out/t$id/target.primary.tsv")" ] || die "held-out t$id public differs from its target.primary.tsv"
  printf 'heldout\t1009\t%s\t%s\t%s\t%s\t%s\n' "$i" "$sha" "$cs" "$pub" "$S1/out/t$id" >> "$S/out/rows.tsv"; done
# the whole pool is generated first and checked for freshness in one pass (as ../l1c1-cost/run.sh does)
for ((i = 0; i < FRESH_POOL; i++)); do
  locked "$GEN" gen --nonce "$NF" --p 1009 --index "$i" --kind public --out "$S/fresh/targets" > /dev/null 2>&1 || die "fresh generation of index $i"; done
python3 -I "$L1C/check_unseen.py" "$REPO" "$S"/fresh/targets/p1009/public-*/public.json > "$S/log/unseen.jsonl"; [ $? -le 1 ] || die "freshness check could not read the known inputs"
acc=0
for ((i = 0; i < FRESH_POOL && acc < FRESH_N; i++)); do id=$(printf %04d "$i"); pub="$S/fresh/targets/p1009/public-$id/public.json"
  grep -qF "\"candidate\": \"$pub\", \"unseen\": true" "$S/log/unseen.jsonl" || { printf 'fresh\t%s\tseen\n' "$i" >> "$S/out/refused.tsv"; continue; }
  cs=$(locked "$GEN" seed --nonce "$NF" --p 1009 --index "$i" --role nof4-collect); D="$S/fresh/out/t$id"; mkdir -p "$D"
  locked "$PREP" prepare "$pub" "$cs" "$D" > "$S/log/prep-$id.out" 2> "$S/log/prep-$id.err"; rc=$?
  ready=$(python3 -I -c 'import json,sys; print(int(bool(json.load(open(sys.argv[1])).get("phases"))))' "$D/pipeline.summary.json" 2>/dev/null || echo 0)
  [ "$rc" = 0 ] && [ "$ready" = 1 ] || { printf 'fresh\t%s\tprepare-rc%s-ready%s\n' "$i" "$rc" "$ready" >> "$S/out/refused.tsv"; continue; }
  gzip -n -9 "$D/dexact.jsonl" 2>/dev/null; [ -f "$D/dexact.jsonl.gz" ] || die "fresh t$id has no dexact"
  printf 'fresh\t1009\t%s\t%s\t%s\t%s\t%s\n' "$i" "$(sha256sum < "$pub" | cut -c1-64)" "$cs" "$pub" "$D" >> "$S/out/rows.tsv"; acc=$((acc + 1)); done
[ "$acc" = "$FRESH_N" ] || die "only $acc of $FRESH_N fresh targets were rank-ready in indices 0..$((FRESH_POOL - 1))"
tail -n +2 "$LRUN/results.tsv" | cut -f1,2,4 | while read -r p i sha; do id=$(printf %04d "$i")
  pub=$(find "$SL/targets/p$p" -path "*-$id/public.json" | head -1); [ -f "$pub" ] || die "no ladder public for p$p t$id"
  [ "$(sha256sum < "$pub" | cut -c1-64)" = "$sha" ] || die "ladder public p$p t$id differs from results.tsv"
  cs=$(locked "$GEN" seed --nonce "$LNONCE" --p "$p" --index "$i" --role ladder-collect)
  printf 'ladder\t%s\t%s\t%s\t%s\t%s\t%s\n' "$p" "$i" "$sha" "$cs" "$pub" "$SL/out/p$p-t$id"; done >> "$S/out/rows.tsv" || exit 1
[ "$(wc -l < "$S/out/rows.tsv")" = $((HELD_LAST - HELD_FIRST + 1 + FRESH_N + 96)) ] || die "target list has the wrong size"

# ---- counted arms, shadow subset (sections 4-5) ----
printf 'stratum\tp\tindex\tpublic_sha256\tl\tfront\tseed\tprocessed\treplays\tpruned_replays\trank_redos\tspan_checks\tspan_redos\tfull_redos\tcert_lines\tmask_ok\trecertify\tnagao_A\tnagao_B\tnagao_C\twindow_A\twindow_B\twindow_C\tcpu_A\tcpu_B\tcpu_C\tshadow\n' > "$S/out/results.tsv"
CHECKS=0; nfresh=0; BP=$BC
while IFS=$'\t' read -r st p i sha cs pub src; do tag="$st-p$p-t$(printf %04d "$i")"; W="$S/w/$tag"; stage "$src" "$W"
  sd=$(seed "$st" "$sha"); PR=(F4_PRUNE=3 F4_PRUNE_CHECK=$K F4_PRUNE_SEED=$sd)
  BC=$BP; [ "$st" = ladder ] && BC=$BL   # the frozen driver admits p = 1009 only; ladder rows use the ladder driver
  arm "$BC" 1 "$pub" "$cs" "$W" A F4_BASIS_HASH="$W/A.bhash.tsv" || die "arm A exited non-zero on $tag"
  arm "$BC" 1 "$pub" "$cs" "$W" B "${PR[@]}" F4_BASIS_HASH="$W/B.bhash.tsv" || die "arm B exited non-zero on $tag"
  arm "$BC" 1 "$pub" "$cs" "$W" C F4_BACKSKIP=1 F4_BASIS_HASH="$W/C.bhash.tsv" || die "arm C exited non-zero on $tag"
  fz=(); [ "$st" = heldout ] && fz=("$src/arm-l1c1.primary.counted.det.json.gz")
  g=$(gate counted "$W" "${fz[@]}" 2> "$S/log/gate-$tag.err") || die "gate failed on $tag: $(cat "$S/log/gate-$tag.err")"
  sh=0; [ "$st" = fresh ] && nfresh=$((nfresh + 1))
  if { [ "$st" = heldout ] && [ "$i" -lt $((HELD_FIRST + SHADOW_HELD)) ]; } || { [ "$st" = fresh ] && [ "$nfresh" -le "$SHADOW_FRESH" ]; } || { [ "$st" = ladder ] && [ "$i" = 0 ]; }; then
    arm "$BC" 1 "$pub" "$cs" "$W" SB "${PR[@]}" F4_PRUNE_SHADOW=1 F4_BASIS_HASH="$W/SB.bhash.tsv" || die "shadow B exited non-zero on $tag"
    arm "$BC" 1 "$pub" "$cs" "$W" SC F4_BACKSKIP=1 F4_PRUNE_SHADOW=1 F4_BASIS_HASH="$W/SC.bhash.tsv" || die "shadow C exited non-zero on $tag"
    sg=$(shadow_gate "$W" 2> "$S/log/shadow-$tag.err") || die "shadow gate failed on $tag: $(cat "$S/log/shadow-$tag.err")"
    sh=1; echo "$tag	$sg" >> "$S/out/shadow.tsv"; CHECKS=$((CHECKS + $(awk -F'\t' '{s+=$4} END{print s+0}' "$W/SB.bhash.tsv")))
  fi
  CHECKS=$((CHECKS + $(echo "$g" | cut -f5))); [ "$CHECKS" -le "$CHECK_CAP" ] || die "span checks exceed the cap $CHECK_CAP: the error bound no longer holds"
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$st" "$p" "$i" "$sha" "$(lof "$pub")" "$(front "$src/pipeline.summary.json")" "$sd" "$g" "$sh" >> "$S/out/results.tsv"
  printf '%s\t%s\t%s\n' "$tag" "$sd" "$cs" >> "$S/out/seeds.tsv"
  for t in A B C SB SC; do [ -f "$W/$t.run.json" ] && cp "$W/$t.run.json" "$S/out/run/$tag.$t.run.json"; done
  rm -f -- "$W/dexact.jsonl"; gzip -n -9 "$W"/*.bhash.tsv "$W"/*.log 2>/dev/null
  echo "$tag" > "$S/log/progress.txt"
done < "$S/out/rows.tsv" || exit 1
BC=$BP; echo "gates=pass" >> "$S/out/controls.kv"; echo "span_checks_counted=$CHECKS" >> "$S/out/controls.kv"

# ---- wall (section 6): HOOKS=0, A/A and A/B, seeded order; F4_BASIS_HASH unset ----
WC=$(awk -F'\t' -v a=$HELD_FIRST -v b=$((HELD_FIRST + WALL_N)) 'NR>1 && $1=="heldout" && $3>=a && $3<b {s+=$12} END{print s+0}' "$S/out/results.tsv")
CHECKS=$((CHECKS + WALL_ROUNDS * WC)); [ "$CHECKS" -le "$CHECK_CAP" ] || die "span checks with the wall rounds exceed the cap $CHECK_CAP"
printf 'target\tround\tpos\tarm\tthread_cpu_ns\tk1_thread_cpu_ns\twall_ns\n' > "$S/out/wall.tsv"
for ((r = 1; r <= WALL_ROUNDS; r++)); do
  for ((i = HELD_FIRST; i < HELD_FIRST + WALL_N; i++)); do id=$(printf %04d "$i"); tag="heldout-p1009-t$id"; W="$S/w/$tag"; src="$S1/out/t$id"
    pub="$S1/targets/p1009/public-$id/public.json"; cs=$(awk -F'\t' 'NR==2{print $4}' "$src/target.primary.tsv"); sd=$(awk -F'\t' -v t="$tag" '$1==t{print $2}' "$S/out/seeds.tsv")
    [ -f "$W/dexact.jsonl" ] || stage "$src" "$W"
    order=$(python3 -I -c 'import hashlib,random,sys; r=random.Random(int(hashlib.sha256(("nagao-nof4/wall-order/v1|"+sys.argv[1]+"|"+sys.argv[2]).encode()).hexdigest(),16)); a=["A","A2","B","C"]; r.shuffle(a); print(" ".join(a))' "$tag" "$r")
    pos=0; for a in $order; do pos=$((pos + 1)); t="W$r$a"
      case $a in A|A2) E=();; B) E=(F4_PRUNE=3 F4_PRUNE_CHECK=$K F4_PRUNE_SEED=$sd);; C) E=(F4_BACKSKIP=1);; esac
      arm "$BW" 0 "$pub" "$cs" "$W" "$t" "${E[@]}" || die "wall $a exited non-zero on $tag round $r"
      zcat "$src/arm-l1c1.primary.wall.det.json.gz" | cmp -s - "$W/$t.det.json" || die "wall $a det on $tag round $r differs from the frozen wall det"
      python3 -I -c 'import json,sys; d=json.load(open(sys.argv[1])); print("\t".join(sys.argv[2:]+[d["thread_cpu_ns"],d["k1_thread_cpu_ns"],d["wall_ns"]]))' "$W/$t.time.json" "$tag" "$r" "$pos" "$a" >> "$S/out/wall.tsv"
      cp "$W/$t.run.json" "$S/out/run/$tag.$t.run.json"; done
  done
done
echo "wall=pass" >> "$S/out/controls.kv"; echo "span_checks_total=$CHECKS" >> "$S/out/controls.kv"
python3 -I "$LANE/analyze.py" "$S/out/results.tsv" "$S/out/wall.tsv" "$COMPOSE" "$S/out/analysis.json" || die "analysis failed"
cat "$S/out/analysis.json"
