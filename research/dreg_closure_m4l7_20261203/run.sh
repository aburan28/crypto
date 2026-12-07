#!/usr/bin/env bash
# B1 (m = 4, ℓ = 7) MutantXL closure degree — the degree-4 ACCEPT probe.
#
# Frozen spec (do NOT change the panel, the degree, or the pe_closure flags;
# altering any of them alters the preregistered experiment):
#   workspace docs/notes/ecdlp-structured-relations-20261204/branches/
#     branch1-3-mutantxl-m4-closure-20261205.md  §"Decisive cell — exact frozen spec"
#
# Runs examples/pe_closure VERBATIM at degree 4 on the two committed,
# sha256-verified B1 unsatisfiable draws (ids 433 = --draw 0, 1521 = --draw 1):
#
#   refuted=true  at degree 4                      => D = 4 on that draw (ACCEPT side)
#   refuted=false, saturated=true, capped=false    => D >= 5 on that draw (KILL side;
#                                                      confirm with a separate degree-5
#                                                      pass — NOT part of this run)
#   capped=true  / built=false                     => unmeasured, inconclusive
#
# Accept of the ℓ = 7 half needs refuted=true on BOTH draws. (The full subproblem
# accept also needs a generated ℓ = 8 B2 pair, which is out of this run's scope.)
#
#   run.sh CLOSURE_BIN host|measure|tally
#
# Resume model (same as the proven A3 m4l6 workflow): finished records in runs/
# are pushed to RESULTS_BRANCH every SYNC_SECONDS and on SIGTERM/SIGINT; a
# re-dispatched measure stage restores them first and skips finished draws,
# rerunning only a draw a Spot loss interrupted (its .part is dropped). Each
# draw is <= 4 h, so a from-scratch rerun of one interrupted draw stays in budget.
set -u
CLOSURE=$1; STEP=${2:-measure}
HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(cd "$HERE/../.." && pwd)
RUNS=$HERE/runs
mkdir -p "$RUNS"
# Frozen environment + flags.
export F4_F2_MAX_ROWS=50000000 F4_F2_MAX_COLS=50000000
export RAYON_NUM_THREADS=${RAYON_NUM_THREADS:-$(nproc)}
PANEL=research/dreg_closure_m4l7_20261203/draws/b1_17_7_unsat.jsonl
PANEL_SHA=541e60cbb092f7e997e6fd2ebaf438004a117cf4f49b4ede80bf2e0635a0ad91
DEGREE=4
# Verbatim pe_closure flags from the frozen spec. Do not edit.
FLAGS=(--mode partial --batch 64 --max-cols 700000 --order low --restrict)
DRAW_IDS=${DRAW_IDS:-"0 1"}   # draw 0 = id 433, draw 1 = id 1521
TMO4=${TMO4:-14400}           # 4 h per draw (frozen note: ~1-3 h wall, 19.6-44.6 GB RSS)
log() { echo "$(date -u +%FT%TZ) $*" | tee -a "$RUNS/queue.log"; }

cgroup_limit() {
  local v
  v=$(cat /sys/fs/cgroup/memory.max 2>/dev/null || cat /sys/fs/cgroup/memory/memory.limit_in_bytes 2>/dev/null || echo max)
  local mt; mt=$(( $(awk '/^MemTotal:/ {print $2}' /proc/meminfo) * 1024 ))
  if [ "$v" = max ] || [ -z "$v" ] || [ "$v" -gt "$mt" ]; then v=$mt; fi
  echo "$v"
}
LIMIT=$(cgroup_limit)
A=$(( LIMIT * 92 / 100 ))   # one closure at a time; peak <= 44.6 GB << 120 GiB pod

oomkills() { awk '/^oom_kill / {print $2; f=1} END {if (!f) print 0}' /sys/fs/cgroup/memory.events 2>/dev/null || echo 0; }

verify_panel() {
  local got; got=$(sha256sum "$REPO/$PANEL" | cut -d' ' -f1)
  if [ "$got" != "$PANEL_SHA" ]; then log "PANEL_SHA_MISMATCH: got $got expected $PANEL_SHA; nothing measured"; exit 3; fi
  log "panel sha256 ok: $PANEL_SHA"
}

one() { # draw-index
  local k=$1
  local out=$RUNS/pe-m4-17-7.d$k.jsonl
  if [ -s "$out" ]; then log "d$k: done already, skipped"; return; fi
  log "d$k: start degree $DEGREE (A=$A bytes, flags: ${FLAGS[*]})"
  local start; start=$(date +%s)
  local rc=0 oom0; oom0=$(oomkills)
  # A record is kept to .part and promoted only if the closure ended on its own
  # (or by its own timeout, exit 124). 130/143/137-without-oom = the host stopped
  # it (Spot loss / cancel): drop the .part, a resumed run redoes this draw. A 137
  # with a new cgroup oom_kill is the memory outcome and is recorded.
  (cd "$REPO" && prlimit --as=$A timeout "$TMO4" /usr/bin/time -v \
     "$CLOSURE" --draws "$PANEL" --draw "$k" --degree "$DEGREE" "${FLAGS[@]}") \
     > "$out.part" 2> "$RUNS/pe-m4-17-7.d$k.log" || rc=$?
  case $rc in
    137) if [ "$(oomkills)" -gt "$oom0" ]; then log "d$k: OOM (exit 137) after $(( $(date +%s)-start )) s, recorded as memory outcome";
         else log "d$k: interrupted (exit 137, no oom) after $(( $(date +%s)-start )) s, not recorded"; rm -f "$out.part"; return; fi ;;
    130|143) log "d$k: interrupted (exit $rc) after $(( $(date +%s)-start )) s, not recorded"; rm -f "$out.part"; return ;;
  esac
  mv "$out.part" "$out"
  log "d$k: exit $rc after $(( $(date +%s)-start )) s"
}

case $STEP in
host)
  { echo "date: $(date -u +%FT%TZ)"; echo "commit: $(git -C "$REPO" rev-parse HEAD)"
    echo "closure sha256: $(sha256sum "$CLOSURE" | cut -d' ' -f1)"
    echo "rustc: $(rustc --version)"; echo "cgroup limit bytes: $LIMIT; A bytes: $A"
    echo "MemTotal KiB: $(awk '/^MemTotal:/ {print $2}' /proc/meminfo)"; echo "RAYON_NUM_THREADS: $RAYON_NUM_THREADS"
    echo "panel: $PANEL"; echo "panel sha256 expected: $PANEL_SHA"; lscpu; } > "$RUNS/host-$(hostname).txt" ;;
measure)
  verify_panel
  for k in $DRAW_IDS; do one "$k"; done ;;
tally)
  { printf 'draw\tbuilt\trefuted\tsaturated\tcapped\tcolumns\tvm_hwm_kb\tsecs\tverdict\n'
    acc_all=1; any_missing=0
    for k in $DRAW_IDS; do
      o=$RUNS/pe-m4-17-7.d$k.jsonl
      if [ ! -e "$o" ]; then printf '%s\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tno-record\n' "$k"; acc_all=0; any_missing=1; continue; fi
      g() { grep -o "\"$1\":[^,}]*" "$o" | head -1 | cut -d: -f2; }
      built=$(g built); refuted=$(g refuted); sat=$(g saturated); capped=$(g capped)
      cols=$(g columns); hwm=$(g vm_hwm_kb); secs=$(g secs)
      verdict=inconclusive
      if [ "$built" = true ] && [ "$capped" = false ]; then
        if [ "$refuted" = true ]; then verdict="D=4 (refuted; accept-side)";
        elif [ "$sat" = true ]; then verdict="D>=5 (saturated, not refuted at 4; kill-side)"; acc_all=0;
        else acc_all=0; fi
      elif [ "$capped" = true ]; then verdict="capped (unmeasured)"; acc_all=0;
      else acc_all=0; fi
      printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$k" "${built:-NA}" "${refuted:-NA}" "${sat:-NA}" "${capped:-NA}" "${cols:-NA}" "${hwm:-NA}" "${secs:-NA}" "$verdict"
    done
    if [ "$any_missing" = 1 ]; then echo "# l7 verdict: INCOMPLETE (a draw has no record)";
    elif [ "$acc_all" = 1 ]; then echo "# l7 verdict: ACCEPT-SIDE at degree 4 (both draws refuted). D=4 at m=4, l=7 on this pair.";
    else echo "# l7 verdict: NOT accept-side (a draw did not refute at degree 4). See per-draw rows."; fi
  } | tee "$RUNS/tally.tsv" ;;
*)
  echo "usage: run.sh CLOSURE_BIN host|measure|tally" >&2; exit 2 ;;
esac
