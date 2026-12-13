# Named gaps

The pinned goal's rule: a rung without a measurement is a gap, and the gap
names the exact resource that broke. Status at the time of writing; see the
commit history for the final state.

## G1. The 2^28 rung (p = 268435459, multiplier 4) — CLOSED 2026-12-13

**Measured**: yes, all three passes. **Resource it was waiting on**: curve
discovery, not the measurement, as recorded below before it completed.

The enumeration returned a = 3, b = 5 with order 268,420,639 after 2,457.6 s,
against the 40 minutes this entry projected from the 2^24 and 2^26 timings. Its
j-invariant is 111,076,980, neither 0 nor 1728, so unlike the 2^26 rung this one
is a generic-j curve. The three passes then took 80 s, 76 s and 76 s. The curve
is cached in `records/curves.csv`, so a replay of this rung costs the
measurement alone.

The original entry is kept below, as written before the rung was reached.

### As recorded while the gap was open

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

**Outcome**: closed as described, and the rung behaved as the entry predicted:
every control held, the merged arms reproduced the predecessor's published cell
exactly, and the residual disagreement came out at 2.43x, between the 2^26
value and no higher.

## G2. The DP comparison at the skipped rungs

Inherited from PR #7923 and untouched here. Its report records below-DP as
confirmed only at the one measured DP cell and unknown at the skipped rungs.
This study changes nothing about that question.
