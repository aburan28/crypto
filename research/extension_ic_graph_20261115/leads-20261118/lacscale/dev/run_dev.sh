#!/usr/bin/env bash
# LACSCALE dev pairs (dev, not frozen). X = dev binary without LACSCALE, Y = same binary with LACSCALE=1.
set -uo pipefail
S=/tmp/claude-0/-home-user/53beab17-35e6-5dd9-bf91-c8753a71ee81/scratchpad; W=$S/wf-lacscale
B=$W/bin/lacscale_dev_prepare; GEN=$S/l1c1-cost-run/bin/fresh-scaling-gen
N1=9819c501e60563e8bff39df4877afb6aca04b152578cc1366e25a398cd11a791   # l1c1-cost run-1 nonce
NL=af7a0b0826b2e0cae3206cf0c08fb77c223018a901adf0dd1552156a6678631b   # ladder nonce
FK=(RELROOTS=1 FROBSPLIT=1 INVTAB=1 FDSQ=1 LASMALL=1 DIVLEAD=1 QUADTAB=1 FQKARA=1)
LD=(RELROOTS=1 FROBSPLIT=1 INVTAB=1 FDSQ=1 LASMALL=1 DIVLEAD=1 QUADTAB=1)
mkdir -p $W/runs $W/log
timed() { local name=$1; shift; local TIMEFORMAT='%U %S %R'; { time flock $S/heavy.lock "$@" > "$W/log/$name.out" 2> "$W/log/$name.err" ; } 2> "$W/log/$name.time"; echo "$name rc=$?" >> $W/log/rc.txt; }
pair() { local tag=$1 pub=$2 cs=$3; shift 3
  timed "$tag-X" env "$@" "$B" prepare "$pub" "$cs" "$W/runs/$tag/X"
  timed "$tag-Y" env "$@" LACSCALE=1 "$B" prepare "$pub" "$cs" "$W/runs/$tag/Y"; }
cs=$("$GEN" seed --nonce "$N1" --p 1009 --index 0 --role l1c1-collect)
pair p1009-t0000 "$S/l1c1-cost-run/targets/p1009/public-0000/public.json" "$cs" "${FK[@]}"
cs=$("$GEN" seed --nonce "$NL" --p 1511 --index 0 --role ladder-collect)
pair p1511-t0000 "$S/ladder-run/targets/p1511/p1511/public-0000/public.json" "$cs" "${LD[@]}" RANKSKIP=1
cs=$("$GEN" seed --nonce "$NL" --p 1511 --index 22 --role ladder-collect)
pair p1511-t0022 "$S/ladder-run/targets/p1511/p1511/public-0022/public.json" "$cs" "${LD[@]}"
echo done >> $W/log/rc.txt
