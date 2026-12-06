#!/usr/bin/env bash
# Amendment 2 pod runner: the frozen wall procedure of run.sh (target(), wall branch, then collect),
# rerun on an isolated host for every measured target, with the frozen binaries. Nothing else runs.
# Usage on the pod: W=/work bash pod-wall.sh   (W holds bin/, out/, targets/, nonce.txt, measured.txt,
# controls.run1.kv, aa.tsv, bin.sha256, inputs.sha256, this script)
set -uo pipefail
W=${W:-/work}; B="$W/bin"; LOG="$W/log"; NCAP=8192; ISOLATED=${ISOLATED:-0}
CPU=${CPU:-$(python3 -I -c "import os; print(min(os.sched_getaffinity(0)))")}   # first CPU this process may use
mkdir -p "$LOG"; LEDGER="$LOG/cpu.tsv"; : > "$LEDGER"
die() { echo "STOP: $*" | tee -a "$LOG/stop.txt"; exit 1; }
timed() {
  local name=$1; shift
  local tf="$LOG/$name.time" rc
  local TIMEFORMAT='%U %S %R'
  { time "$@" > "$LOG/$name.out" 2> "$LOG/$name.err" ; } 2> "$tf"
  rc=$?
  read -r u s r < <(tail -1 "$tf")
  printf '%s\t%s\t%s\t%.0f\n' "$name" "$rc" "$(awk -v u="$u" -v s="$s" 'BEGIN{printf "%.0f", u+s}')" "$r" >> "$LEDGER"
  return $rc
}
cd "$W" || die "no work dir"
sha256sum -c bin.sha256 > "$LOG/bin.check" || die "frozen binary hashes differ"
sha256sum -c inputs.sha256 > "$LOG/inputs.check" || die "shipped inputs differ from run 1 RAW.sha256"
NONCE=$(sed -n 's/^nonce=//p' nonce.txt); BOOT=$(sed -n 's/^boot_seed=//p' nonce.txt)
[ -n "$NONCE" ] && [ -n "$BOOT" ] || die "nonce.txt incomplete"
{ date -u +%FT%TZ; nproc; grep Cpus_allowed_list /proc/self/status; echo "pinned_cpu=$CPU"; lscpu; head -3 /proc/meminfo; uptime; cat /sys/fs/cgroup/cpu.max /sys/fs/cgroup/cpu/cpu.cfs_quota_us 2>/dev/null; } > "$LOG/host.txt" 2>&1
RF="$B/l1c1_cost_frozen"; GEN="$B/fresh-scaling-gen"; ANA="$B/l1c1_analyze"
untimed='import sys; h,v=[l.rstrip("\n").split("\t") for l in open(sys.argv[1])][:2]; print("\t".join(k+"="+x for k,x in zip(h,v) if not k.startswith(("CPUc_","W_","wall_run"))))'
DET=pass; n=0
while read -r i; do
  id=$(printf %04d "$i"); D="$W/out/t$id"; pub="$W/targets/p1009/public-$id/public.json"
  [ -f "$pub" ] && [ -d "$D" ] || die "missing inputs for t$id"
  gunzip -f "$D"/*.gz 2>/dev/null
  mkdir -p "$D/run1"; mv "$D"/arm-*.primary.wall.* "$D/run1/" 2>/dev/null; mv "$D/line.primary.tsv" "$D/run1/"
  cs=$("$GEN" seed --nonce "$NONCE" --p 1009 --index "$i" --role l1c1-collect)
  os=$("$GEN" seed --nonce "$NONCE" --p 1009 --index "$i" --role l1c1-order)
  for a in $("$ANA" order "$os"); do
    if [ "$a" = base-aa ]; then arm=base; out="$D/arm-base-aa.primary.wall"; else arm=$a; out="$D/arm-$a.primary.wall"; fi
    timed "t$id-wall-$a" taskset -c "$CPU" "$RF" arm "$pub" "$cs" "$cs" "$NCAP" - "$D" "$arm" 0 "$out" || die "wall arm $a failed on t$id"
    if [ -f "$D/run1/$(basename "$out").det.json" ]; then cmp -s "$out.det.json" "$D/run1/$(basename "$out").det.json" || DET=fail; fi
  done
  timed "t$id-primary-collect" "$RF" collect "$D" primary "$NCAP" - "$D/line.primary.tsv" || die "collect failed on t$id"
  [ "$(python3 -I -c "$untimed" "$D/line.primary.tsv")" = "$(python3 -I -c "$untimed" "$D/run1/line.primary.tsv")" ] || DET=fail
  n=$((n + 1)); echo "$n t$id" > "$LOG/progress.txt"
done < measured.txt
[ "$n" = 128 ] || die "measured $n targets, expected 128"
grep -v '^host_isolated=' controls.run1.kv > "$W/controls.kv"
printf 'host_isolated=%s\nwall_det=%s\n' "$ISOLATED" "$DET" >> "$W/controls.kv"
first=$(ls "$W"/out/t*/line.primary.tsv | head -1)
{ head -1 "$first"; while read -r i; do tail -n +2 "$W/out/t$(printf %04d "$i")/line.primary.tsv"; done < measured.txt; } > "$W/targets.tsv"
timed analysis "$ANA" analyze "$W/targets.tsv" "$W/aa.tsv" "$BOOT" "$W/controls.kv" "$W/analysis.json" || die "analysis failed"
[ "$DET" = pass ] || die "wall det files or untimed collect columns differ from run 1"
echo done > "$LOG/done.txt"
