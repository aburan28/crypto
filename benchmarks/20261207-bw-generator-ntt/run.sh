#!/usr/bin/env bash
# Native benchmark of the block Wiedemann MATRIX GENERATOR, as a phase of its
# own solve. Component measurement: not an ECDLP cost, not a leaderboard row.
#
#   run.sh <block_wiedemann_eval binary> <output dir>
#
# One frozen sparse matrix over F_(2^61-1) per cell (dim 8000, row weight 6,
# 4 zero rows, seed 1 - the same producer as the #6893 PM-basis table, so the
# two records are comparable). Four arms per cell, on identical matrix and
# identical BwParams seeds:
#
#   iterative      M-basis, the pre-#6893 reference arm
#   pm-karatsuba   PM-basis, NTT dispatch disabled (--inner karatsuba)
#   pm-ntt         PM-basis with the NTT inner product (committed default)
#   aa             a second execution of pm-ntt, for the noise floor
#
# pm-karatsuba vs pm-ntt attributes a difference to the inner product alone;
# iterative vs pm-ntt is the user-visible choice; aa vs pm-ntt bounds the
# run-to-run spread the other two must be read against.
#
# Arm order is reversed on alternate repeats, so a monotone drift in machine
# load cannot be read as an arm effect.
#
# Cell set. The design was frozen at b in {1,2} (the sizes the #6893 PM-basis
# table used). An exploratory probe at those sizes showed the inner product
# making no difference at b=1 (7.40 s vs 7.39 s): at b=1 the sigma-basis is
# 2x1, so there is nothing for the hoisting to amortise over. The cell set was
# widened to b in {1,2,4,8} BEFORE any recorded data was taken; the probe runs
# are discarded and are not part of this record. b=1 is kept precisely because
# it is the cell where the change should do nothing.
set -euo pipefail
bin="${1:?usage: run.sh <binary> <outdir>}"
out="${2:?usage: run.sh <binary> <outdir>}"
mkdir -p "$out"
jsonl="$out/runs.jsonl"
: > "$jsonl"

DIM=8000
WEIGHT=6
DEAD=4
SEED=1
REPEATS=5

arm() { # arm_label generator inner block repeat
  local label="$1" gen="$2" inner="$3" b="$4" rep="$5"
  local line
  line=$("$bin" --dim "$DIM" --weight "$WEIGHT" --dead "$DEAD" --seed "$SEED" \
                --blocks "$b" --generator "$gen" --inner "$inner")
  printf '%s\n' "$line" | python3 -c "
import json,sys
d=json.load(sys.stdin)
d['arm']='$label'; d['repeat']=$rep
json.dump(d,sys.stdout); print()
" >> "$jsonl"
  printf 'repeat %s  b=%s  %-13s wall=%ss verified=%s\n' \
    "$rep" "$b" "$label" \
    "$(python3 -c "import json;print(round(json.loads('''$line''')['wall_ns']/1e9,3))")" \
    "$(python3 -c "import json;print(json.loads('''$line''')['verified'])")"
}

for rep in $(seq 1 "$REPEATS"); do
  for b in 1 2 4 8; do
    if [ $((rep % 2)) -eq 1 ]; then
      order="iterative pm-karatsuba pm-ntt aa"
    else
      order="aa pm-ntt pm-karatsuba iterative"
    fi
    for a in $order; do
      case "$a" in
        iterative)    arm iterative    iterative auto      "$b" "$rep" ;;
        pm-karatsuba) arm pm-karatsuba pm        karatsuba  "$b" "$rep" ;;
        pm-ntt)       arm pm-ntt       pm        auto       "$b" "$rep" ;;
        aa)           arm aa           pm        auto       "$b" "$rep" ;;
      esac
    done
  done
done

# Refuse to produce a summary from runs that did not all verify, or whose
# generator sigma-degrees disagree across arms within a cell.
python3 - "$jsonl" "$out/summary.json" <<'PY'
import json, statistics, sys, collections
rows = [json.loads(l) for l in open(sys.argv[1])]
bad = [r for r in rows if not r.get("verified")]
if bad:
    sys.exit(f"{len(bad)} run(s) did not recover a verified kernel vector")
by_cell = collections.defaultdict(set)
for r in rows:
    by_cell[r["b"]].add(r["generator_degree"])
for b, degs in sorted(by_cell.items()):
    if len(degs) != 1:
        sys.exit(f"b={b}: generator degrees disagree across arms: {sorted(degs)}")
out = {"dim": rows[0]["dimension"], "nonzeros": rows[0]["nonzeros"],
       "modulus": "2^61-1", "repeats": max(r["repeat"] for r in rows), "cells": []}
for b in sorted(by_cell):
    cell = {"b": b, "sequence_length": next(r["sequence_length"] for r in rows if r["b"] == b),
            "generator_degree": next(iter(by_cell[b])), "arms": {}}
    for a in ("iterative", "pm-karatsuba", "pm-ntt", "aa"):
        sel = [r for r in rows if r["b"] == b and r["arm"] == a]
        w = sorted(r["wall_ns"] / 1e9 for r in sel)
        g = sorted(r["generator_mults"] for r in sel)
        cell["arms"][a] = {"n": len(w), "median_s": statistics.median(w),
                           "min_s": w[0], "max_s": w[-1],
                           # Counter units differ between the two inner
                           # products (Karatsuba counts coefficient
                           # multiplies, the NTT counts butterfly layers), so
                           # this is recorded, not a cost comparison.
                           "median_generator_mults": statistics.median(g)}
    med = {a: cell["arms"][a]["median_s"] for a in cell["arms"]}
    cell["ratios"] = {
        "aa_over_pm_ntt_noise_floor": med["aa"] / med["pm-ntt"],
        "pm_karatsuba_over_pm_ntt": med["pm-karatsuba"] / med["pm-ntt"],
        "iterative_over_pm_ntt": med["iterative"] / med["pm-ntt"],
    }
    out["cells"].append(cell)
json.dump(out, open(sys.argv[2], "w"), indent=1)
print(json.dumps(out, indent=1))
PY
