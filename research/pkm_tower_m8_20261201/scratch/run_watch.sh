#!/bin/bash
# Bounded msolve run with an RSS watchdog (macOS has no prlimit/ulimit -v).
# usage: ./run_watch.sh NAME THREADS WALL_S CAP_KB
set -u
cd "$(dirname "$0")"
NAME=${1:?NAME}; T=${2:?THREADS}; WALL=${3:?WALL}; CAPKB=${4:?CAP_KB}
mkdir -p runs
IN=systems/$NAME.ms
[ -f "$IN" ] || { echo "missing $IN"; exit 2; }
rm -f runs/$NAME.out runs/$NAME.log runs/$NAME.time runs/$NAME.watch
/usr/bin/time -l -o runs/$NAME.time \
  timeout "$WALL" msolve -t "$T" -v 2 -f "$IN" -o runs/$NAME.out \
  > runs/$NAME.log 2>&1 &
pid=$!
peak=0; capped=0
while kill -0 "$pid" 2>/dev/null; do
  for p in $(pgrep -x msolve 2>/dev/null); do
    r=$(ps -o rss= -p "$p" 2>/dev/null | tr -d ' ')
    [ -z "${r:-}" ] && continue
    [ "$r" -gt "$peak" ] && peak=$r
    if [ "$r" -gt "$CAPKB" ]; then
      echo "$(date -u +%FT%TZ) rss_kb=$r cap_kb=$CAPKB -> SIGTERM pid=$p" >> runs/$NAME.watch
      capped=1
      kill -TERM "$p" 2>/dev/null
    fi
  done
  sleep 2
done
wait "$pid"; rc=$?
{
  echo "name=$NAME threads=$T wall_cap_s=$WALL rss_cap_kb=$CAPKB"
  echo "exit=$rc watchdog_peak_rss_kb=$peak cap_fired=$capped"
  echo "date_utc=$(date -u +%FT%TZ)"
} > runs/$NAME.watch.status
echo "exit=$rc peak_kb=$peak cap_fired=$capped"
