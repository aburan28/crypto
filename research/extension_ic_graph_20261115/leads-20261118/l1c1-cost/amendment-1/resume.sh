#!/usr/bin/env bash
# Amendment 1 to the L1 x C1 descent-cost protocol: the resume launcher (AMENDMENT_1.md).
#
# Usage:  S=<attempt-2 scratch dir> bash resume.sh            resume the frozen run
#         S=<attempt-2 scratch dir> bash resume.sh --plan     print what would be kept, discarded and run next
#         S=<attempt-2 scratch dir> bash resume.sh --effective  print the effective driver it would execute
#
# What it does. It verifies the freeze, the frozen sources and the attempt-2 identity
# (freeze.txt, nonce.txt, controls.kv), reconstructs the frozen loop's state from the
# frozen run.sh's own completion markers (measured.txt, refused.tsv, collection_failed.txt,
# dc.done, controls.kv, the cpu.tsv step names, the pool files), moves any partially
# processed target aside, and then executes an "effective driver" assembled from the
# frozen run.sh's own lines. Every line of that driver that is not marked
# "# [amendment-1]" is copied byte for byte from the hash-verified frozen run.sh; the
# per-target procedure (target(), grow_pool(), the measured-loop body, the DC block, the
# analysis and packing) is not marked anywhere. `diff -u ../run.sh <(resume.sh --effective)`
# shows every change (saved as run-vs-effective.diff).
#
# Blinding. This script reads no outcome: it never opens a line.*.tsv, a *.det.json, an
# analysis output or any per-target result. It tests file existence, file sizes, hashes,
# marker files, step names and return codes in log/cpu.tsv, and sums cpu.tsv CPU seconds
# (budget accounting only). --plan prints no per-step or per-arm CPU, only totals.
#
# Idempotent: re-invoking after another interruption reconstructs the state again the same
# way. Every real resume appends to $S/log/resume.log (append-only).
# Everything this produces is [pcc:unverified].
set -uo pipefail
MODE=run
case "${1:-}" in
  "") ;;
  --plan) MODE=plan ;;
  --effective) MODE=effective ;;
  *) echo "usage: S=<dir> bash resume.sh [--plan|--effective]" >&2; exit 2 ;;
esac
: "${S:?set S to the attempt-2 scratch directory (the exact path the frozen run used)}"
S=${S%/}

AMD=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
LANE=$(cd "$AMD/.." && pwd)
FROZEN="$LANE/run.sh"
RUNSH_SHA256=c3cf4bdf364848ebe93e1b1755b0589627ab178dd386e4071b21d96549d5c7d7
FREEZE_PIN=a98d840a3cda704b0a8c9507c8bdc29cf7656ea2
H_PIN=f8c3edb97e782cb437c1b7177db7c8d0ed52040f0de7024faf30fa468c42bf40
NONCE_PIN=9819c501e60563e8bff39df4877afb6aca04b152578cc1366e25a398cd11a791
DRAND_ROUND_PIN=6657078
# Frozen constants, read for planning only (the effective driver takes them from run.sh lines 15-23).
T_PLANNED=128; WALL_TARGETS=64; AA_TARGETS=32; INDEX_CAP=192; BUDGET_S=28800; RESERVE_S=900

refuse() { echo "RESUME-REFUSED: $*" >&2; exit 3; }
note() { [ "$MODE" = plan ] && printf '%s\n' "$*"; true; }
B() { sed -n "$1,$2p" "$FROZEN"; }   # frozen run.sh lines $1..$2, verbatim

# ---------------------------------------------------------------- A. identity checks
note "amendment-1 resume plan for the L1 x C1 descent-cost protocol"
note "blind: markers, step names, return codes, file sizes, hashes and CPU totals only"
note "S=$S"
[ "$(sha256sum "$FROZEN" | cut -c1-64)" = "$RUNSH_SHA256" ] || refuse "frozen run.sh hash differs from the pin"
note "frozen run.sh sha256: $RUNSH_SHA256 (pinned: match)"
(cd "$LANE" && sha256sum --quiet -c SOURCES.sha256) >/dev/null 2>&1 || refuse "frozen sources differ from ../SOURCES.sha256"
note "frozen ../SOURCES.sha256: OK ($(wc -l < "$LANE/SOURCES.sha256") files)"
(cd "$AMD" && sha256sum --quiet -c SOURCES.sha256) >/dev/null 2>&1 || refuse "amendment files differ from amendment-1/SOURCES.sha256"
note "amendment-1/SOURCES.sha256: OK"

REPO=$(git -C "$LANE" rev-parse --show-toplevel) || refuse "not a git checkout"
REL=${LANE#"$REPO"/}
FREEZE=$(git -C "$REPO" log --diff-filter=A --format=%H -- "$REL/protocol.json" | tail -1)
[ "$FREEZE" = "$FREEZE_PIN" ] || refuse "freeze commit $FREEZE is not the pinned $FREEZE_PIN"
H=$(git -C "$REPO" show "$FREEZE:$REL/protocol.json" | sha256sum | cut -c1-64)
[ "$H" = "$H_PIN" ] || refuse "protocol.json sha256 $H is not the pinned $H_PIN"
note "freeze commit: $FREEZE (pinned: match); protocol.json sha256: $H (pinned: match)"
git -C "$REPO" diff --quiet "$FREEZE" -- "$REL" ":(exclude)$REL/amendment-1" || refuse "frozen lane files differ from the freeze commit"
note "frozen lane files vs freeze commit (amendment-1/ excluded): identical"
COMMITTED=yes
git -C "$REPO" ls-files --error-unmatch "$AMD/resume.sh" "$AMD/AMENDMENT_1.md" "$AMD/SOURCES.sha256" >/dev/null 2>&1 || COMMITTED=no
git -C "$REPO" diff --quiet HEAD -- "$REL" || COMMITTED=no
[ -z "$(git -C "$REPO" ls-files --others --exclude-standard -- "$AMD")" ] || COMMITTED=no
if [ "$COMMITTED" = no ]; then
  [ "$MODE" = run ] && refuse "amendment-1 is not committed (or the lane has uncommitted changes); commit it before resuming"
  note "amendment-1 committed: NO (required before a real resume; --plan/--effective only)"
else
  note "amendment-1 committed: yes ($(git -C "$REPO" log -1 --format=%H -- "$AMD"))"
fi

# ---------------------------------------------------------------- B. attempt-2 identity
for d in "$S/log" "$S/out" "$S/bin" "$S/targets"; do [ -d "$d" ] || refuse "$d missing: not a frozen-run scratch directory"; done
LEDGER="$S/log/cpu.tsv"; CTL="$S/out/controls.kv"
[ -s "$LEDGER" ] && [ -s "$CTL" ] && [ -s "$S/log/nonce.txt" ] && [ -s "$S/log/freeze.txt" ] || refuse "ledger, controls.kv, nonce.txt or freeze.txt missing"
[ ! -e "$S/log/stop.txt" ] || refuse "log/stop.txt exists: the frozen run stopped itself (a protocol stop, not an infrastructure interruption)"
note "log/stop.txt: absent (no frozen STOP was reached)"
[ "$(head -1 "$S/log/freeze.txt")" = "freeze=$FREEZE protocol_sha256=$H" ] || refuse "log/freeze.txt line 1 does not name this freeze"
note "log/freeze.txt line 1: matches the freeze and protocol hash"
GEN="$S/bin/fresh-scaling-gen"
for b in fresh-scaling-gen l1c1_cost_frozen l1c1_cost_counted l1c1_analyze; do [ -x "$S/bin/$b" ] || refuse "binary $b missing"; done
BINS=$(cd "$S/bin" && sha256sum fresh-scaling-gen l1c1_cost_frozen l1c1_cost_counted l1c1_analyze)
if [ -e "$S/log/resume-bins.sha256" ]; then
  [ "$BINS" = "$(cat "$S/log/resume-bins.sha256")" ] || refuse "binaries changed since the first resume (log/resume-bins.sha256)"
  note "binaries: unchanged since the first resume"
else
  note "binaries: 4 present from attempt 2's build step (hashes recorded at the first real resume):"
  [ "$MODE" = plan ] && printf '%s\n' "$BINS" | sed 's/^/  /'
fi
kv() { sed -n "s/^$1=//p" "$2" | tail -1; }
# the frozen round formula, run.sh lines 56-58 verbatim
eval "$(B 56 58)"
[ "$ROUND" = "$DRAND_ROUND_PIN" ] || refuse "computed drand round $ROUND is not the pinned $DRAND_ROUND_PIN"
[ "$(kv drand_round "$S/log/nonce.txt")" = "$ROUND" ] || refuse "nonce.txt drand_round differs from the frozen formula"
case "$(kv drand_source "$S/log/nonce.txt")" in https://*) ;; *) refuse "nonce.txt was not made from a fetched drand round" ;; esac
RAND=$(kv drand_randomness "$S/log/nonce.txt")
N_RE=$("$GEN" nonce --protocol-sha256 "$H" --commit "$FREEZE" --drand-round "$ROUND" --drand-randomness "$RAND")
P_RE=$("$GEN" pilot-nonce --protocol-sha256 "$H")
B_RE=$("$GEN" seed --nonce "$N_RE" --p 1009 --index 0 --role l1c1-bootstrap)
[ "$N_RE" = "$NONCE_PIN" ] && [ "$N_RE" = "$(kv nonce "$S/log/nonce.txt")" ] || refuse "nonce differs from the pin or the recomputation"
[ "$P_RE" = "$(kv pilot_nonce "$S/log/nonce.txt")" ] && [ "$B_RE" = "$(kv boot_seed "$S/log/nonce.txt")" ] || refuse "pilot nonce or boot seed differs from the recomputation"
note "nonce.txt: drand round $ROUND = frozen formula = pin; nonce $N_RE = recomputed = pin; pilot nonce and boot seed recomputed: match"

# gates passed in attempt 2 (controls.kv holds only gate verdicts at this point)
for g in host_isolated=0 pc1=pass pc1c=pass pc1b=pass pc2=pass unseen=pass; do
  grep -qx "$g" "$CTL" || refuse "controls.kv lacks $g: setup or controls did not complete; amendment-1 does not cover that"
done
! grep -q '=fail$' "$CTL" || refuse "controls.kv records a failed control"
note "controls.kv gates: host_isolated=0 pc1=pass pc1c=pass pc1b=pass pc2=pass unseen=pass$(grep -qx dc=pass "$CTL" && echo ' dc=pass')"

# no live frozen or resumed process on this S
if pgrep -f -- "$S/bin/|$S/log/resume-[0-9]+\.effective\.sh" >/dev/null 2>&1 || pgrep -f -- 'l1c1-cost/run\.sh' >/dev/null 2>&1; then
  refuse "a frozen or resumed process is still running on this S"
fi
note "live processes on S: none"

# ---------------------------------------------------------------- C. state reconstruction
NR_LEDGER=$(wc -l < "$LEDGER")
DISC="$S/log/discarded"; DLINES="$DISC/ledger-lines.txt"
discarded_line() { [ -s "$DLINES" ] && grep -qx "$1" "$DLINES"; }
ledger_live() {  # ledger rows not marked discarded: "lineno<TAB>name<TAB>rc<TAB>cpu"
  awk -F'\t' -v dl="$DLINES" 'BEGIN{while((getline l < dl)>0) d[l]=1} !(NR in d){print NR"\t"$1"\t"$2"\t"$3}' "$LEDGER"
}
LIVE=$(ledger_live)
SPENT=$(awk -F'\t' '{s+=$3} END {printf "%d", s+0}' "$LEDGER")   # the frozen spent(): every row, discarded ones included
NRES=$(( $( [ -e "$S/log/resume.log" ] && grep -c '^resume [0-9]* start' "$S/log/resume.log" || echo 0) + 1 ))

if [ -e "$S/commit/COMMIT.sha256" ]; then STAGE=complete
elif grep -q '^t_done=' "$CTL"; then STAGE=analysis
else STAGE=loop; fi
note "stage: $STAGE ($( case $STAGE in complete) echo 'commit/COMMIT.sha256 exists; nothing to do';; analysis) echo 't_done is in controls.kv: loop finished, analysis/packing to (re)run';; loop) echo 'measured-target loop (t_done not yet in controls.kv)';; esac))"
if [ "$STAGE" = complete ]; then
  note "resume number if run: none (run complete)"; [ "$MODE" = plan ] && exit 0
  echo "run already complete: $S/commit/COMMIT.sha256"; exit 0
fi

# marker files: well-formed lines, each ending in a newline
wellformed() { [ ! -s "$1" ] || { [ -z "$(tail -c1 "$1")" ] && ! grep -Evq "$2" "$1"; }; }
MEAS="$S/out/measured.txt"; REF="$S/out/refused.tsv"; CF="$S/out/collection_failed.txt"
wellformed "$MEAS" '^[0-9]+$' || refuse "measured.txt is malformed or ends mid-line"
wellformed "$REF" $'^[0-9]+\t(seen|admission-refused|collection-not-rank-ready)$' || refuse "refused.tsv is malformed or ends mid-line"
wellformed "$CF" '^[0-9]+$' || refuse "collection_failed.txt is malformed or ends mid-line"
[ -e "$REF" ] || refuse "refused.tsv missing (the frozen loop creates it before the first target)"
# collection_failed.txt and the collection-not-rank-ready rows of refused.tsv are written by the same frozen branch
[ "$(sort -n "$CF" 2>/dev/null)" = "$(awk -F'\t' '$2=="collection-not-rank-ready"{print $1}' "$REF" | sort -n)" ] \
  || refuse "collection_failed.txt and refused.tsv disagree (killed between the two appends); needs a manual amendment"
PROC=$( { cat "$MEAS" 2>/dev/null; cut -f1 "$REF"; } | sort -n)
[ -z "$(printf '%s\n' "$PROC" | sed '/^$/d' | uniq -d)" ] || refuse "an index is recorded twice in measured.txt/refused.tsv"
NPROC=$(printf '%s\n' "$PROC" | sed '/^$/d' | wc -l)
START=0; [ "$NPROC" -gt 0 ] && START=$(( $(printf '%s\n' "$PROC" | tail -1) + 1 ))
[ "$NPROC" = "$START" ] || refuse "processed indices are not contiguous from 0"
NMEAS=$( [ -s "$MEAS" ] && wc -l < "$MEAS" || echo 0)
NCF=$( [ -s "$CF" ] && wc -l < "$CF" || echo 0)
DONE=$((NMEAS + NCF))   # the frozen loop counts rc 0 and rc 11 targets

# completeness markers of every kept index, as the frozen code itself would later consume them
order_done=0; MAXT=0
for ((i = 0; i < START; i++)); do
  id=$(printf %04d "$i")
  if grep -qx "$i" "$MEAS" 2>/dev/null; then
    [ -s "$S/out/t$id/line.primary.tsv" ] || refuse "measured index $i has no out/t$id/line.primary.tsv"
    printf '%s\n' "$LIVE" | awk -F'\t' -v n="t$id-primary-collect" '$2==n && $3==0{f=1} END{exit !f}' || refuse "measured index $i has no rc-0 primary-collect step in cpu.tsv"
    if [ "$order_done" -lt "$AA_TARGETS" ]; then
      [ -s "$S/out/t$id/line.aa.tsv" ] || refuse "A/A index $i has no out/t$id/line.aa.tsv"
      printf '%s\n' "$LIVE" | awk -F'\t' -v n="t$id-aa-collect" '$2==n && $3==0{f=1} END{exit !f}' || refuse "A/A index $i has no rc-0 aa-collect step"
    fi
    if [ "$order_done" -lt "$WALL_TARGETS" ]; then
      for a in base-aa base l1 c1 l1c1; do
        printf '%s\n' "$LIVE" | awk -F'\t' -v n="t$id-wall-$a" '$2==n && $3==0{f=1} END{exit !f}' || refuse "wall index $i lacks its rc-0 wall-$a step"
      done
    fi
  fi
  grep -q "^$i"$'\t'"seen$" "$REF" || order_done=$(( order_done + $(grep -q "^$i"$'\t'"admission-refused$" "$REF" && echo 0 || echo 1) ))
  # the frozen MAXT: CPU of the target() call, i.e. the sum of its live t$id-* rows
  c=$(printf '%s\n' "$LIVE" | awk -F'\t' -v p="t$id-" 'index($2,p)==1{s+=$4} END{printf "%d", s+0}')
  [ "$c" -gt "$MAXT" ] && MAXT=$c
done
[ "$order_done" = "$DONE" ] || refuse "DONE reconstruction is inconsistent"

# the determinism control
DC_CATCHUP=-1
if [ -e "$S/out/dc.done" ]; then
  grep -qx dc=pass "$CTL" || refuse "dc.done without dc=pass"
elif [ "$NMEAS" -gt 0 ]; then
  ! grep -q '^dc=' "$CTL" || refuse "dc= recorded without dc.done; needs a manual amendment"
  DC_CATCHUP=$(head -1 "$MEAS")
fi

# the candidate pool: the largest frozen batch boundary whose generation steps all completed
POOL=0
for b in 144 160 176 192; do
  ok=1
  for ((i = 0; i < b; i++)); do
    printf '%s\n' "$LIVE" | awk -F'\t' -v n="gen-$i" '$2==n && $3==0{f=1} END{exit !f}' && [ -s "$S/targets/p1009/public-$(printf %04d "$i")/public.json" ] || { ok=0; break; }
  done
  [ "$ok" = 1 ] && POOL=$b || break
done
[ "$POOL" -ge 144 ] || refuse "the initial candidate pool is incomplete (setup stage); amendment-1 does not cover that"
RECHECK=0
if [ "$(grep -c '"candidate": "' "$S/log/unseen.jsonl" 2>/dev/null)" != "$POOL" ] || [ ! -s "$S/log/check.jsonl" ]; then RECHECK=1; fi
for ((i = 0; i < POOL && RECHECK == 0; i++)); do
  grep -qF "\"candidate\": \"$S/targets/p1009/public-$(printf %04d "$i")/public.json\"" "$S/log/unseen.jsonl" || RECHECK=1
done
[ "$RECHECK" = 0 ] || [ "$STAGE" = loop ] || refuse "pool files inconsistent after the loop finished"

# what is partial and will be discarded (moved aside; ledger rows kept and marked)
DISCARD_PATHS=(); DISCARD_LINES=()
add_path() { [ -e "$1" ] && DISCARD_PATHS+=("$1"); true; }
if [ "$STAGE" = loop ]; then
  for d in "$S"/out/t[0-9][0-9][0-9][0-9]; do
    [ -d "$d" ] || continue; n=$((10#${d##*/t})); [ "$n" -ge "$START" ] && add_path "$d"
  done
  for f in "$S"/log/t[0-9][0-9][0-9][0-9]-*; do
    [ -e "$f" ] || continue; b=${f##*/}; n=$((10#${b:1:4})); [ "$n" -ge "$START" ] && add_path "$f"
  done
  while IFS=$'\t' read -r ln name rc cpu; do
    [[ $name =~ ^t([0-9]{4})- ]] && [ $((10#${BASH_REMATCH[1]})) -ge "$START" ] && DISCARD_LINES+=("$ln")
  done <<< "$LIVE"
  if [ "$DC_CATCHUP" != -1 ]; then
    add_path "$S/out/dc"; for f in "$S"/log/dc-*; do add_path "$f"; done
    while IFS=$'\t' read -r ln name rc cpu; do [[ $name == dc-* ]] && DISCARD_LINES+=("$ln"); done <<< "$LIVE"
  fi
  for d in "$S"/targets/p1009/public-[0-9][0-9][0-9][0-9]; do
    [ -d "$d" ] || continue; n=$((10#${d##*-})); [ "$n" -ge "$POOL" ] && add_path "$d"
  done
  for f in "$S"/log/gen-[0-9]*.*; do
    [ -e "$f" ] || continue; b=${f##*/gen-}; n=${b%%.*}; [ "$n" -ge "$POOL" ] && add_path "$f"
  done
  while IFS=$'\t' read -r ln name rc cpu; do
    [[ $name =~ ^gen-([0-9]+)$ ]] && [ "${BASH_REMATCH[1]}" -ge "$POOL" ] && DISCARD_LINES+=("$ln")
  done <<< "$LIVE"
else  # analysis stage: a partial analysis/pack is redone from the start
  add_path "$S/commit"; add_path "$S/RAW.sha256"
  while IFS=$'\t' read -r ln name rc cpu; do [ "$name" = analysis ] && DISCARD_LINES+=("$ln"); done <<< "$LIVE"
fi
DISC_CPU=0; for ln in "${DISCARD_LINES[@]}"; do DISC_CPU=$(( DISC_CPU + $(awk -F'\t' -v n="$ln" 'NR==n{print $3}' "$LEDGER") )); done

# ---------------------------------------------------------------- D. the effective driver
emit_effective() {
  B 1 8
  echo "# [amendment-1] effective resume driver, resume $NRES, generated by amendment-1/resume.sh from the frozen run.sh."
  echo "# [amendment-1] Every line not marked [amendment-1] is copied verbatim from run.sh (sha256 $RUNSH_SHA256)."
  printf 'LANE=%q   # [amendment-1] the frozen lane directory (run.sh derives it from its own path)\n' "$LANE"
  B 10 23
  echo '# [amendment-1] S is the attempt-2 scratch directory being resumed; the empty-S check (run.sh line 24) does not apply'
  B 25 25
  echo 'LEDGER="$S/log/cpu.tsv"   # [amendment-1] append to the attempt-2 ledger, never truncate it'
  B 27 44
  echo 'git -C "$REPO" diff --quiet "$FREEZE" -- "$REL" ":(exclude)$REL/amendment-1" || die "lane files differ from the freeze commit $FREEZE"   # [amendment-1] amendment-1/ excluded'
  B 46 47
  echo "(cd \"\$LANE\" && sha256sum -c SOURCES.sha256 > \"\$S/log/sources.check.resume-$NRES\") || die \"source hashes differ from SOURCES.sha256\"   # [amendment-1] separate output file"
  echo '[ "$(head -1 "$S/log/freeze.txt")" = "freeze=$FREEZE protocol_sha256=$H" ] || die "freeze.txt does not name this freeze"   # [amendment-1] verified, not rewritten'
  B 50 51
  echo '# [amendment-1] build not repeated: the attempt-2 binaries are reused (hashes in log/resume-bins.sha256)'
  B 53 61
  echo 'RAND=$(sed -n "s/^drand_randomness=//p" "$S/log/nonce.txt"); SOURCE=$(sed -n "s/^drand_source=//p" "$S/log/nonce.txt")   # [amendment-1] the round attempt 2 fetched'
  echo '[ "$(sed -n "s/^drand_round=//p" "$S/log/nonce.txt")" = "$ROUND" ] || die "nonce.txt round differs"   # [amendment-1]'
  B 72 74
  B 75 76 | sed "s|> \"\$S/log/nonce.txt\"\$|> \"\$S/log/nonce.recomputed.resume-$NRES.txt\"   # [amendment-1] recomputed, then compared|"
  echo "cmp -s \"\$S/log/nonce.txt\" \"\$S/log/nonce.recomputed.resume-$NRES.txt\" || die \"nonce differs from attempt 2\"   # [amendment-1]"
  echo 'CTL="$S/out/controls.kv"   # [amendment-1] the attempt-2 controls file, appended to, never truncated'
  B 78 111
  echo '# [amendment-1] section 3 (PC1, PC1c, PC1b, PC2) passed in attempt 2 (controls.kv) and is not rerun'
  B 150 163
  echo "POOL=$POOL   # [amendment-1] pool reconstructed from the gen-* steps of cpu.tsv"
  [ "$RECHECK" = 1 ] && echo 'grow_pool $POOL   # [amendment-1] freshness re-check of the existing pool, no new generation'
  echo '# [amendment-1] unseen=pass is already in controls.kv'
  B 166 167
  if [ "$STAGE" = loop ]; then
    echo "DONE=$DONE; MAXT=$MAXT; TRUNC=0   # [amendment-1] reconstructed; refused.tsv and measured.txt are kept, not truncated"
    if [ "$DC_CATCHUP" != -1 ]; then
      echo "i=$DC_CATCHUP   # [amendment-1] DC catch-up: the first measured index, then run.sh lines 171, 177-178 and 192-201"
      B 171 171; B 177 178; B 192 201
    fi
    echo 'for ((i = '"$START"'; i < INDEX_CAP && DONE < T_PLANNED; i++)); do   # [amendment-1] starts at the first unprocessed index'
    B 170 204
  else
    echo '# [amendment-1] the measured-target loop finished in an earlier attempt or resume (t_done is in controls.kv)'
    echo "head -1 \"\$S/log/freeze.txt\" > \"\$S/log/freeze.txt.r$NRES\" && mv \"\$S/log/freeze.txt.r$NRES\" \"\$S/log/freeze.txt\"   # [amendment-1] drop a spent_cpu_s line of an interrupted pack"
  fi
  B 205 228
}

if [ "$MODE" = effective ]; then emit_effective; exit 0; fi

join_ranges() { awk 'NR==1{s=$1;p=$1;next} $1==p+1{p=$1;next} {printf "%s%s,", s, (p>s?".."p:""); s=$1;p=$1} END{if(NR) printf "%s%s", s, (p>s?".."p:"")}'; }
if [ "$MODE" = plan ]; then
  echo "pool: $POOL candidates (gen-0..gen-$((POOL - 1)) rc 0 in cpu.tsv, each public.json present); unseen.jsonl covers $POOL/$POOL paths under this S; freshness re-check needed: $( [ "$RECHECK" = 1 ] && echo yes || echo no)"
  echo "KEPT (processed, per the frozen markers): indices $(printf '%s\n' "$PROC" | sed '/^$/d' | join_ranges) = $NPROC indices"
  echo "  markers: measured.txt $NMEAS lines, refused.tsv $(wc -l < "$REF") lines, collection_failed.txt $( [ -e "$CF" ] && echo "$NCF lines" || echo absent), all newline-terminated"
  echo "  per measured index checked: out/tNNNN/line.primary.tsv exists and is non-empty (not opened); rc-0 tNNNN-primary-collect row;"
  echo "  first $AA_TARGETS by DONE order: line.aa.tsv exists and rc-0 aa-collect row; first $WALL_TARGETS: rc-0 wall-{base-aa,base,l1,c1,l1c1} rows"
  echo "  frozen DONE counter reconstructed: $DONE"
  echo "  determinism control: $( [ -e "$S/out/dc.done" ] && echo 'dc.done present and dc=pass; not rerun' || { [ "$DC_CATCHUP" != -1 ] && echo "DC to be rerun for index $DC_CATCHUP" || echo 'not yet due'; })"
  if [ "${#DISCARD_PATHS[@]}" -eq 0 ] && [ "${#DISCARD_LINES[@]}" -eq 0 ]; then
    echo "DISCARDED (partial): none"
  else
    echo "DISCARDED (partial; moved to log/discarded/resume-$NRES/, rerun from its first step with the same seeds):"
    for p in "${DISCARD_PATHS[@]}"; do
      if [ -d "$p" ]; then echo "  ${p#"$S"/}/ (directory, $(find "$p" -type f | wc -l) files, $(du -sb "$p" | cut -f1) bytes)"
      else echo "  ${p#"$S"/} ($(stat -c %s "$p") bytes)"; fi
    done
    echo "  cpu.tsv rows of the discarded work: ${#DISCARD_LINES[@]} (kept in the ledger and in the budget; marked in log/discarded/ledger-lines.txt; $DISC_CPU CPU-s)"
  fi
  if [ "$STAGE" = loop ]; then
    nd=$DONE; echo "NEXT: index $START (t$(printf %04d "$START")), DONE=$DONE -> A/A stream: $( [ "$nd" -lt "$AA_TARGETS" ] && echo yes || echo no), wall processes: $( [ "$nd" -lt "$WALL_TARGETS" ] && echo yes || echo no); loop continues until DONE=$T_PLANNED, index $INDEX_CAP or the budget stop; then analysis and packing (run.sh lines 204-228, verbatim)"
  else
    echo "NEXT: analysis and packing (run.sh lines 205-228, verbatim)"
  fi
  echo "CPU budget (frozen rule: stop before a target if spent + 3*MAXT/2 > $BUDGET_S - $RESERVE_S):"
  echo "  cpu.tsv rows: $NR_LEDGER; CPU already spent in attempt 2 (sum of cpu.tsv): $SPENT s"
  echo "  attempt 1: excluded entirely (not in this ledger)"
  echo "  MAXT reconstructed (largest per-target CPU among kept indices, total over its steps): $MAXT s"
  echo "  next budget test: $SPENT + $((3 * MAXT / 2)) = $((SPENT + 3 * MAXT / 2)) vs $((BUDGET_S - RESERVE_S)); remaining before the reserve: $((BUDGET_S - RESERVE_S - SPENT)) s"
  echo "resume number if run now: $NRES (log/resume.log: $( [ -e "$S/log/resume.log" ] && echo present || echo 'absent; created on the first real resume'))"
  echo "science executed by --plan: none (the generator was invoked only for nonce/seed hashing)"
  exit 0
fi

# ---------------------------------------------------------------- E. resume (run mode)
exec 9>> "$S/log/resume.lock"; flock -n 9 || refuse "another resume holds $S/log/resume.lock"
[ -e "$S/log/resume-bins.sha256" ] || printf '%s\n' "$BINS" > "$S/log/resume-bins.sha256"
EFF="$S/log/resume-$NRES.effective.sh"
emit_effective > "$EFF"
DD="$DISC/resume-$NRES"; mkdir -p "$DD"
for p in "${DISCARD_PATHS[@]}"; do
  rel=${p#"$S"/}; mkdir -p "$DD/$(dirname "$rel")"; mv "$p" "$DD/$rel"
done
for ln in "${DISCARD_LINES[@]}"; do echo "$ln" >> "$DLINES"; done
KEPT=$(printf '%s\n' "$PROC" | sed '/^$/d' | join_ranges)
{
  printf 'resume %s start %s\n' "$NRES" "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  printf '  amendment=%s commit=%s effective_sha256=%s\n' "$AMD" "$(git -C "$REPO" log -1 --format=%H -- "$AMD")" "$(sha256sum "$EFF" | cut -c1-64)"
  printf '  stage=%s kept=%s (%s indices) done=%s start_index=%s pool=%s recheck=%s maxt_s=%s dc_catchup=%s\n' \
    "$STAGE" "${KEPT:-none}" "$NPROC" "$DONE" "$START" "$POOL" "$RECHECK" "$MAXT" "$DC_CATCHUP"
  printf '  discarded_paths=%s\n' "$( [ ${#DISCARD_PATHS[@]} -gt 0 ] && printf '%s ' "${DISCARD_PATHS[@]#"$S"/}" || echo none)"
  printf '  discarded_ledger_lines=%s discarded_cpu_s=%s ledger_rows=%s ledger_cpu_s=%s\n' \
    "$( [ ${#DISCARD_LINES[@]} -gt 0 ] && (IFS=,; echo "${DISCARD_LINES[*]}") || echo none)" "$DISC_CPU" "$NR_LEDGER" "$SPENT"
} >> "$S/log/resume.log"
S="$S" bash "$EFF"
rc=$?
printf 'resume %s end %s rc=%s ledger_cpu_s=%s\n' "$NRES" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "$rc" \
  "$(awk -F'\t' '{s+=$3} END {printf "%d", s+0}' "$LEDGER")" >> "$S/log/resume.log"
exit $rc
