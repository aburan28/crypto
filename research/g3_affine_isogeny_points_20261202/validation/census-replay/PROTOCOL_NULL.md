# Frozen design: fair-coin null and power control for the census label rule (red-team R4)

Frozen 2026-12-04, before the first run of `census-replay null`. Standing of every number it produces:
`[pcc:unverified]`. Public toy data (`research/g3_affine_isogeny_points_20261202/data/census_{main,aa}.jsonl`,
primes 53 to 97). Policy: `docs/experiment-seeds.md` (`isogeny-labs/experiment-seeds/v1`). Source:
`src/nullrun.rs` (its header comment is the same design); source hashes are in `SOURCES.sha256`.

## Question

Are the observed census statistics (Jacobian fraction `r` = 977/1973, at-least-one-usable = 736/1000,
agreement = 493/973) distinguishable from a null in which each kernel's label is an independent fair coin, and
what does the frozen decision rule of `native/PROTOCOL_CHI18_CENSUS.md` do under that null?

## Instances

The 1000 main-panel curves and the 100 A/A-panel curves, exactly as recorded (same `p`, same degenerate
kernels). Rows are processed in (`p`, `curve` numeric ascending) order, not file order.

## Arms

- **Coin null A (matched degenerate rate).** Kernels with recorded `S_L = 0` stay degenerate (27 of 2000 main,
  1 of 200 A/A; that rate is data, not a label decision). Every other kernel gets +1 or -1 with probability 1/2.
- **Coin null B (literal).** All kernels, degenerate or not, get a fair coin.
- **Label-shuffle null.** The 1973 observed non-degenerate labels (977 jac, 996 twist) are permuted over the
  same kernel positions. It fixes `r` and tests the pairing of the two kernels of a curve.
- **Alternatives (power).** Degenerate kernels kept; each other kernel is +1 with probability `q`,
  `q` in {0.50, 0.516, 0.55, 0.60, 0.70}; kernels independent. `q = 0.516` is the earlier study's `r`.

## Randomness (frozen)

SplitMix64 (Vigna; state += 0x9E3779B97F4A7C15, then the 30/27/31 shift-multiply mix; reference vector
0xE220A8397B1DCDAF for state 0 is checked at start). Master seed **20261205**. Stream seed for
(panel `P`, prime `p`, replicate `rep`): `seed + P*2^40 + 1000003*p + 1000000007*rep` (wrapping u64); one stream
per prime per replicate; one output per kernel in order (curve number ascending, `L` = 0 then 1), drawn
whether or not the kernel is degenerate, so arms A and B share draws. Coin: +1 iff `(output >> 11) < q * 2^53`
(`q = 1/2`: iff output bit 63 is 0). Panels: 0 main coin null, 1 A/A coin null, 3 label-shuffle (`p = 0`),
4+i main alternative `q_i`, 20+i A/A alternative `q_i`. The shuffle is Fisher-Yates from the end with
`j = output % (i+1)`. Replicates: 100000 (coin null), 100000 (shuffle), 20000 per alternative. A rerun after a
bug fix uses the same seed and replicate counts; every run's output is kept in `out/`.

## Statistics and decisions (frozen)

- Statistics per replicate: `r` = Jacobian kernels / non-degenerate kernels (A) or / 2000 (B); usable = curves
  with at least one +1 kernel / 1000; agreement = curves with equal labels / curves with two non-degenerate
  kernels (A) or / 1000 (B).
- "Distinguishable from the null" on a statistic: the observed fraction lies outside the null's Monte Carlo
  central 95% interval AND the two-sided exact p (minimum-likelihood rule; binomial, Poisson-binomial) is below
  0.05. Wilson 95% interval of the observed fraction is reported against the null centre.
- Frozen decision rule of `native/PROTOCOL_CHI18_CENSUS.md`, operationalised: (a) A/A: Wilson intervals of `r` at
  primes 53 and 59, main against A/A, overlap; (b) the at-least-one Wilson interval overlaps [0.727, 0.786];
  (c) the agreement Wilson interval contains 0.5. Its pass rate under the coin null is reported per clause and for
  all three.
- Pre-registered reading: if the observed fractions are inside the null's central 95% interval and the rule's
  all-clause pass rate under the coin null is at least 0.5, the three census statistics carry no information
  that separates the formula's labels from fair coins, and the decision rule has no power against "the labels are
  noise". Power table: detect-r (Wilson of `r` excludes 0.5), detect-usable (Wilson of usable/1000 excludes the
  null-A expectation), rule-fails (not all three clauses hold), per `q`.

## What this cannot show

It does not recompute `S_L`, so it says nothing about whether the labels are correct; it says whether these
three aggregate statistics could tell correct labels from coins.
