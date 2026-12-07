#!/usr/bin/env bash
# Local follow-up runner (AMENDMENT_LOCAL.md). One process per (draw, cell, arm),
# at most 2 concurrent, prlimit 6 GB, RAYON_NUM_THREADS=2, wall budget 18000 s.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
BIN=$HERE/tool/target/release/special_j_degree
R=$HERE/runs
mkdir -p "$R"
SEED=20261202
WALL=${WALL:-18000}
MAXJ=2
export RAYON_NUM_THREADS=2
T0=$(date +%s)
echo "start $(date -u +%FT%TZ) bin $(sha256sum "$BIN" | cut -c1-16)" >> "$R/queue.log"

run_one() { # label draw cell cmax f4budget hkybudget arms planted(0/1) caps(0/1)
  local label=$1 d=$2 cell=$3 cmax=$4 fb=$5 hb=$6 arms=$7 pl=$8 caps=$9
  local s; s=$(date +%s)
  local extra=(); [ "$pl" = 1 ] && extra=(planted)
  local envs=(SPECIALJ_DRAW_FROM=$d SPECIALJ_ARMS=$arms SPECIALJ_HKY_BUDGET_S=$hb)
  [ "$caps" = 1 ] && envs+=(SPECIALJ_HKY_MAX_ENTRIES=350000000 SPECIALJ_F4_MAX_DENSE=500000000)
  env "${envs[@]}" prlimit --as=6000000000 timeout 1800 "$BIN" $SEED $((d+1)) "$cell" "$cmax" "$fb" "${extra[@]}" \
      > "$R/$label.jsonl" 2> "$R/$label.log"
  local rc=$?
  local el=$(( $(date +%s) - s ))
  local nrows; nrows=$(wc -l < "$R/$label.jsonl")
  printf '{"label":"%s","draw":%d,"cell":"%s","arms":"%s","planted":%d,"cmax":%d,"f4_budget":%d,"hky_budget":%d,"exit":%d,"seconds":%d,"rows":%d,"start_offset_s":%d}\n' \
     "$label" "$d" "$cell" "$arms" "$pl" "$cmax" "$fb" "$hb" "$rc" "$el" "$nrows" $(( s - T0 )) >> "$R/status.jsonl"
  echo "$label exit $rc after $el s rows $nrows" >> "$R/queue.log"
}

# ---- equivalence gate (sequential, all arms, no caps) ----
run_one REPLAY_F2_d0 0 "5:2:2" 5 60 60 J0,G0a,G0b,J1728,G1a,G1b,CUSP 0 0
run_one REPLAY_P_d0 0 "2:2:3" 10 120 120 J0,G0a,G0b,J1728,G1a,G1b,CUSP 1 0
if ! python3 "$HERE/gate.py" >> "$R/queue.log" 2>&1; then
  echo "GATE FAILED: stopping" >> "$R/queue.log"; exit 1
fi

# ---- queue ----
ARMS7="J0 G0a G0b J1728 G1a G1b CUSP"; ARMS3="J0 G0a G0b"
Q=()
add() { # cellname cell cmax fb hb pl armlist draws...
  local name=$1 cell=$2 cmax=$3 fb=$4 hb=$5 pl=$6 arms=$7; shift 7
  for d in "$@"; do for a in $arms; do Q+=("${name}_d${d}_${a}|$d|$cell|$cmax|$fb|$hb|$a|$pl"); done; done
}
# pass 1
add C62  "6:2:2" 7 600 300 0 "$ARMS7" 0 1
add R43  "4:3:3" 6 600 600 0 "$ARMS7" 4 5
add PL43 "4:3:3" 6 600 600 1 "$ARMS3" 0 1
add C53  "5:3:3" 7 600 300 0 "$ARMS7" 0 1
add C44  "4:4:4" 7 600 300 0 "$ARMS7" 0 1
add C45  "4:5:5" 7 600 300 0 "$ARMS7" 0 1
# pass 2
add C62  "6:2:2" 7 600 300 0 "$ARMS7" 2 3 4 5
add R43  "4:3:3" 6 600 600 0 "$ARMS7" 6 7 8 9
add PL43 "4:3:3" 6 600 600 1 "$ARMS3" 2 3
add C53  "5:3:3" 7 600 300 0 "$ARMS7" 2 3 4 5
add C44  "4:4:4" 7 600 300 0 "$ARMS7" 2 3 4 5
add C45  "4:5:5" 7 600 300 0 "$ARMS7" 2 3
printf '%s\n' "${Q[@]}" > "$R/queue.planned"

i=0
while [ $i -lt ${#Q[@]} ]; do
  while [ "$(jobs -rp | wc -l)" -ge $MAXJ ]; do wait -n; done
  if [ $(( $(date +%s) - T0 )) -ge "$WALL" ]; then
    echo "wall budget reached at $(( $(date +%s) - T0 )) s; not launching $(( ${#Q[@]} - i )) remaining" >> "$R/queue.log"
    printf '%s\n' "${Q[@]:$i}" > "$R/not_run.txt"
    break
  fi
  IFS='|' read -r label d cell cmax fb hb a pl <<< "${Q[$i]}"
  run_one "$label" "$d" "$cell" "$cmax" "$fb" "$hb" "$a" "$pl" 1 &
  i=$((i+1))
  sleep 1
done
wait
[ $i -ge ${#Q[@]} ] && : > "$R/not_run.txt"
echo "end $(date -u +%FT%TZ) after $(( $(date +%s) - T0 )) s" >> "$R/queue.log"
