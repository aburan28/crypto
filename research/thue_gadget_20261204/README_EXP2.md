# X3 (experiment 2) — Thue reconstruction skeleton: 1.22b lower-bound slope, 0.65-0.70x the chained family

Date: 2026-12-04. Campaign NEXT.md item 3, second sub-experiment + the E4
semantic check. Same branch/worktree as X1/X2/X3-exp1.

## What was built

`thue-skel` relation: the unsigned skeleton of the Thue reconstruction
identity `a1*b1*c2 + a2*b2*c1 + q*p = Z` over the integers — six half-width
operands (`w = b/2 + 2` bits), `q` of `w+2` bits, `Z` the full sum — built
from nested schoolbook grids (w×w then 2w×w, so the widest gate is the
`prod-bh` class measured at 0.63× in experiment 1) plus two ripple adders.
The exact identity's sign bookkeeping (`a1 b1 c2 - a2 b2 c1 = q p`) adds
only narrow ripple/copy structure; this measures the wide gate skeleton.
Semantics validated by 2000 random positives/negatives per size (pass at
b = 8, 12).

## E4 semantic check (`thue_m31_check.json`, p = 2^31 - 1)

2000/2000 random instances: Thue pairs (u, v), |u|, v ≤ √p exist for every
field element (best-v scan), the integer identity
`a1 b1 c2 - a2 b2 c1 = q·p` holds exactly, |q| ≤ 40,592 < 2^{b/2+1}
(predicted bound 2^{b/2+2}), all coordinates ≤ √p, pair multiplicity ≤ 2.
The Thue premise is semantically sound at M31.

## Width measurements (schoolbook, this crate's metric — the same metric as
the campaign's NO_GO table: this harness's chained-s3-smallx lower bounds
25/34-35 at b=8/12 reproduce the NO_GO numbers 24-26/33-35)

| b | thue-skel lower | chained-s3 lower | ratio | thue-skel upper (min-fill) | chained upper |
|---|-----------------|------------------|-------|---------------------------|---------------|
| 8  | 19 | 25 | 0.76 | 56  | 70-72  |
| 12 | 25 | 35 | 0.71 | 80  | 112-116 |
| 16 | 29 | 42 | 0.69 | 106 | 161-162 |
| 20 | 34 | 49 | 0.69 | 120 (eager) / 172 (lazy) | 305 (lazy) |
| 24 | 39 | 60 | 0.65 | 212 (lazy) | 390 (lazy) |

Fitted **lower-bound slopes: thue-skel 1.225/bit, chained-s3-smallx
2.10/bit** (the campaign's 1.94-2.25b family). Upper-bound slopes are
loose (heuristic eliminations on the row-accumulator schoolbook grids);
the eager min-fill run at b=24 exceeded the 2-hour time-box and was
terminated — b=20/24 uppers are min-fill-lazy, recorded as such.

## Verdict

- **A2's prediction confirmed**: the Thue-relayed structure measures
  1.0-1.3b (measured 1.225b lower-bound slope), a real constant-factor
  width gain of ≈ 0.65-0.70× over the chained-S3 family in the same
  metric. Kill criteria NOT triggered (slope < 1.7; width strictly below
  chained-S3 at every size).
- **Honest ceiling, as A2 stated**: 1.22b is still far above the door-1
  budget (b/4 floor; b/3 single-solve regime). At m = 12 the total would
  be ≈ 2^{b/12 + 1.22b} = r^{1.30} — worse than rho. The Thue lead is a
  measured constant-factor improvement and a calibration of what
  operand-width engineering buys; it does not reopen door 1.
- Refinements not pursued (constants only, slope verdict established):
  the signed gadget (two's-complement mod-2^N bookkeeping), the
  reduce-early A/B/C coefficient layout, and the full m=3,4 chains.

## Reproduction

    ./target/release/tensor-treewidth --bits 8,12,16,20,24 \
      --relations thue-skel,chained-s3-smallx --multipliers schoolbook \
      --restarts 10 --minfill-max-bits 16   # eager b<=16, lazy above
    python3 - <<'PY'  # E4 check: see thue_m31_check.json
    PY
