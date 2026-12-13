# Named gaps

The pinned goal's rule: a rung without a measurement is a gap, and the gap
names the exact resource that broke. Status at the time of writing; see the
commit history for the final state.

## G1. The 2^28 rung (p = 268435459, multiplier 4)

**Measured**: not yet. **Resource**: curve discovery, not the measurement.

`prime_order_curve` finds the lane's deterministic fixture by trying (a, b) in
a fixed order and counting each candidate curve's points by exact O(p)
enumeration. Measured here: 146 s at p = 16777259 (2^24), which reached
a = 3, b = 7 after about thirty candidates, i.e. roughly 4.7 s per candidate at
16.7M points; 46 s at p = 67108879 (2^26), which reached a = 0, b = 3 early.
At 268M points a candidate costs about 75 s, so a fixture at a similar depth in
the (a, b) order costs on the order of 40 minutes of dedicated CPU in this
4-vCPU container, shared with the measurement runs.

The measurement itself is cheap by comparison: the 2^26 cell, whose scan arm
performs 132M comparisons per median query over 50 targets, completes in 31 s.

**Consequence for the result**: none of the study's conclusions depends on this
rung. P1 to P4 hold identically at every measured cell, and the residual
cross-unit disagreement is measured at three cells (1.79x and 2.50x at density
1, 4.62x at density 0.54). The 2^28 rung would extend the trend, not test it.

**How to close it**: run `pdp-cold-unit-resolution discover 268435459` once and
append its `(p, a, b, order)` to `records/curves.csv`; every later run reads the
cache and skips the enumeration entirely.

## G2. The DP comparison at the skipped rungs

Inherited from PR #7923 and untouched here. Its report records below-DP as
confirmed only at the one measured DP cell and unknown at the skipped rungs.
This study changes nothing about that question.
