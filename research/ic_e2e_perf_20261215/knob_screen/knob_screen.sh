#!/usr/bin/env bash
# Knob screen for the n53 rung: interleaved rounds over env-knob configs,
# each run under perf stat (cycles:u, instructions:u) for a
# contention-independent metric plus the report's stage walls.
# Output: TSV on stdout. Not a committed deliverable (scratch screen).
set -u
WT=~/work/crypto-ic-e2e-perf-20261214
IC=$WT/research/ic_e2e_perf_20261215/baseline/ic-77b62e9b1e
PARAMS=/tmp/opencode/k0n53-profile.json
OUT=/tmp/opencode/knob-screen
mkdir -p "$OUT"
echo -e "round\tconfig\tload\tstage_select\tstage_collect\tpair_build\tstage_logs\tstage_solve\tcycles\tinstructions"

configs=(
  "default"
  "FILTER_DOUBLE=0"
  "FILTER_LAYOUT=low"
  "HUGE_PAGES=0"
  "SCAN_VFILTER=0"
  "INV_TABLES=0"
  "WALK_VFILTER=0"
)

for round in 1 2 3; do
  for cfg in "${configs[@]}"; do
    d="$OUT/r$round-$(echo "$cfg" | tr '=;' '__')"
    rm -rf "$d"
    if [ "$cfg" = "default" ]; then
      envcmd=(env)
    else
      envcmd=(env "KIC_$cfg")
    fi
    load=$(cut -d' ' -f1 /proc/loadavg)
    start=$(date +%s.%N)
    "${envcmd[@]}" perf stat -e cycles:u,instructions:u -x, -o "$d.stat" \
      "$IC" workflow --params "$PARAMS" --dir "$d" --out "$d.json" --json >"$d.stdout" 2>"$d.stderr"
    end=$(date +%s.%N)
    rc=$?
    if [ $rc -ne 0 ]; then
      echo -e "$round\t$cfg\t$load\tFAIL rc=$rc\t\t\t\t\t\t"
      continue
    fi
    python3 - "$d" "$d.stat" <<'PY'
import json, sys
d, stat = sys.argv[1], sys.argv[2]
rep = json.load(open(d + ".json"))
st = {s["stage"]: s for s in rep["stages"]}
cyc = ins = ""
for line in open(stat):
    p = line.rstrip("\n").split(",")
    if len(p) > 2 and p[2] == "cycles:u":
        cyc = p[0]
    if len(p) > 2 and p[2] == "instructions:u":
        ins = p[0]
print("\t".join([
    st.get("select", {}).get("elapsed_seconds", ""),
    str(round(st.get("collect", {}).get("elapsed_seconds", 0), 4)),
    str(round(st.get("collect", {}).get("pair_table_build_seconds", 0), 4)),
    str(round(st.get("logs", {}).get("elapsed_seconds", 0), 4)),
    str(round(st.get("solve", {}).get("elapsed_seconds", 0), 4)),
    cyc, ins,
]))
PY
done
done
