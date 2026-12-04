#!/usr/bin/env bash
# dev, not frozen: frozen counted binary (A), dev binary full+bound (B), full+exact (C), trim+exact (D)
set -u
W=/tmp/claude-0/-home-user/53beab17-35e6-5dd9-bf91-c8753a71ee81/scratchpad/wf-learnbound; R=/tmp/claude-0/-home-user/53beab17-35e6-5dd9-bf91-c8753a71ee81/scratchpad/l1c1-cost-run
for t in 0000 0001 0002; do
  D=$W/st/t$t; pub=$R/targets/p1009/public-$t/public.json
  cs=$(python3 -c "import json;print(json.load(open('$D/frozen-l1c1.det.json'))['collect_seed'])")
  ss=$(python3 -c "import json;print(json.load(open('$D/frozen-l1c1.det.json'))['stream_seed'])")
  $R/bin/l1c1_cost_counted arm $pub $cs $ss 8192 - $D l1c1 1 $W/out/t$t.A 2> $W/out/t$t.A.err
  $W/target/release/l1c1_cost arm $pub $cs $ss 8192 - $D l1c1 1 $W/out/t$t.B 2> $W/out/t$t.B.err
  LEARN_CHARGE=exact $W/target/release/l1c1_cost arm $pub $cs $ss 8192 - $D l1c1 1 $W/out/t$t.C 2> $W/out/t$t.C.err
  LEARN_RREF=trim LEARN_CHARGE=exact $W/target/release/l1c1_cost arm $pub $cs $ss 8192 - $D l1c1 1 $W/out/t$t.D 2> $W/out/t$t.D.err
  # the base arm (no C1) for the descent-share denominator
  $R/bin/l1c1_cost_counted arm $pub $cs $ss 8192 - $D l1 1 $W/out/t$t.L1 2> $W/out/t$t.L1.err
done
