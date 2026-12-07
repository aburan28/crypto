# X2 — batched two-list harvest: the amortized generic benchmark

Date: 2026-12-04. Campaign: cuberoot-ecdlp round 2, NEXT.md item 2, from the
delphi batch's A3 answers (a3-mythos51-w2: the targeted two-list harvest and
the generic wall theorem `q >= sqrt(n_rel · r)`). Branch:
`research/neq-model-split-20261204` (same worktree as X1).

## Claim tested

The per-relation cost of prime-field ECDLP index calculus, measured as an
actual algorithm rather than a dense network, is
`total = r^{1/2 + 1/(2m) + o(1)}` group operations for the two-list
target-folded harvest — NOT the `2^{1.94b}`–`2^{2.25b}` dense-treewidth
numbers of the campaign's NO_GO report. This recalibrates door 1: the
amortized per-relation benchmark is `2^{(1/2 − 1/(2m))b}` (0.458b at m=12),
and the gap to the b/4 floor is a factor < 2 in the exponent, not ~8.

## Construction (new bin: `tensor-harvest`)

Factor base: the n = ⌈r^{1/m}⌉ smallest-x curve points (cofactor-1 curves
from the harness's own certified search, so every point lies in ⟨P⟩). Planted
instance Q = [secret]P. J = ⌈r^{1/(2m)}⌉ random folded targets per side
(list A: +R_a, list B: −R_b, R = αP + βQ, α, β known). Enumerate signed
half-tuples with carried partial sums (one addition per node; list A
overall-sign-quotiented, list B both signs), hash-join on x-coordinates,
resolve ±ε with one y-comparison, keep distinct term patterns, verify every
relation on the curve, solve the (e_1..e_n, k) system over F_r by Gaussian
elimination, and check [k]P = Q against the planted secret.

Two constants surfaced that the A3 answers did not state and that the
adaptive J-multiplier absorbs (slope-neutral, recorded per row):
- split multiplicity: each true m-term relation matches through several A/B
  half-splits of the same index multiset (measured ≈3.5× at m=4, ≈4.4× at
  m=6), so matches ≠ distinct relations;
- rows sharing a terms vector span at most 3 dimensions (terms + the
  (k, constant) affine part), so the dedupe key is the terms vector alone
  and the break condition demands ≈2n distinct patterns with full column
  coverage.

## Measurements (`harvest_rows.json`, b = 16..31, m ∈ {4, 6}, 3 seeds each)

- **30/30 runs recover the planted discrete logarithm**; every relation
  passes its curve identity check (0 failures across ~31.7k matches after
  the 16-bit payload packing fix — indices ≥128 corrupted the 7-bit pack at
  b=31/m=4 before that).
- Group-addition metric split into enumeration (the algorithm), folded
  targets (the algorithm) and verification (the audit):
  fitted slope of log2(harvest adds) vs b, recovered runs only:

  | m | all points | b ≥ 20 | b ≥ 24 | predicted 1/2 + 1/(2m) | verdict (±0.03) |
  |---|-----------|--------|--------|------------------------|-----------------|
  | 4 | 0.5940    | 0.6061 | 0.5854 | 0.6250                 | marginal (Δ 0.02–0.04) |
  | 6 | 0.5726    | 0.5671 | 0.5822 | 0.5833                 | **pass** (Δ ≤ 0.016) |

- The harvest runs at 2^{0.57–0.61·b} — far below the dense-network
  frontier (2^{1.94b}) and above rho (2^{0.5b}), exactly the A3 picture.
  The constant overhead is ≈ +2 to +3 bits (split-multiplicity margin,
  J ×2–×8 adaptive multiplier, factorial terms).
- Match counts vs the iid estimate 2|A||B|/p: pooled +7% (31,743 vs
  29,611); individual b=31 runs deviate up to ±10σ in both directions.
  Flagged honestly as an open caveat: the x-keys of structured half-sums
  are not exactly iid uniform; it does not move the exponent fits, but a
  χ² analysis of key dispersion is a worth-while follow-up before this
  number is quoted publicly.
- A b=36 extension run (n=512→465, |A|≈12M, |B|≈24M) exceeded 9.7 GB RSS on
  this host and was left running detached; the join needs streaming/partitioning
  (hash-bucketed disk join) to go past b≈32. Recorded as the harness's
  current memory ceiling, not as data. **Addendum (completed detached):** the
  run finished as a negative result — the adaptive J loop hit its ×32 cap
  (J=704, ~2.0M matches vs 1.98M expected, but the 2n+8 distinct-pattern
  requirement was not met at n≈465) and recovery failed for both seeds.
  The 2^28.77 additions figure is the capped-attempt cost, not a calibrated
  benchmark. Follow-ups: (i) streaming/partitioned join for memory, (ii)
  analyse why distinct term patterns lag matches by more than the measured
  small-b split multiplicity at large n before trusting the m=4 fit at
  b > 31.

## Consequences for the campaign map

1. NO_GO's construction table (row 1–2: "chained S3/S4/S5 width ≈ 2.2b",
   "xonly-smallx 1.94b") stays valid as *dense-network measurements* but
   must not be read as the cost of finding relations: the same relations
   are found generically at 2^{0.458b} amortized (m=12). The X1 model-split
   (certified finding width log b for a rank-2^b relation) and this X2 run
   together close the loop: the finding model, not the contraction model,
   is the one door-1 claims must answer to.
2. The generic wall theorem (a3) now has an achieving algorithm in-harness:
   any door-1 proposal must beat 0.458b amortized per relation at m=12, and
   the A4 single-solve regime is the only accounting that relaxes the
   budget (to b/3 at m ≥ 7).
3. Kill criteria outcome: m=6 passes; m=4 is marginal (0.585–0.606 vs
   0.625) — the residual is small-b offset decay plus r-vs-p Hasse wobble;
   a b≥36 streaming-join rerun would settle it (follow-up).

## Reproduction

    cargo build --release -p hashed-ecdl-tensor --bin tensor-harvest
    ./target/release/tensor-harvest --bits 16,20,24,28,31 --m 4,6 \
      --seeds 1,2,3 --out research/harvest_calibration_20261204/harvest_rows.json

Each row records n, J, the adaptive multiplier, list sizes, matches,
expected matches, distinct relations, identity failures, the split addition
counters, the fitted/predicted exponents, recovery, and wall time.

## Erratum (2026-12-04, see `research/harvest_streaming_20261204/README.md`)

- **The b=36 negative result above is withdrawn — it was a harness bug.**
  The enumeration stored factor-base indices in a `u8` array; for n > 256
  (b ≥ 33 at m = 4) every index ≥ 256 wrapped modulo 256, so any relation
  touching such an index failed its on-curve check and columns ≥ 256 were
  never covered (which is why the loop ran to the ×32 cap). The unmodified
  binary at b=33 (n = 274): 283,008 identity failures out of 1,190,927
  matches, rank 257 < 275 — while the match count itself was on target
  (1,189,229 expected). With `u16` indices and a bucketed streaming join,
  b=36/m=4 recovers at J multiplier ×2 (seed 1: 7,706 matches, 2,269
  distinct patterns, rank 466/466). The ×32 attempt was never short of
  distinct patterns.
- "Split multiplicity ≈3.5× at m=4, ≈4.4× at m=6" should read 3.43 and
  10.67 for full patterns: c_m = C(m, m/2)·2^(m−1) / (2^m − 2^(m/2−1)),
  independent of n. The lower m=6 figures above come from the O(1/n)
  shared-index admixture at small n.
- "Match counts up to ±10σ at b=31": the match count is compound-Poisson
  (one point identity spawns up to 6 matches at m=4, up to 20 at m=6, and a
  phantom-index identity about n), so σ = √E understates the spread by
  2–4×; the mean 2|A||B|/p is unbiased (60 independent batches, +1.4%).
- The marginal m=4 verdict is resolved by the follow-up (slope inside
  0.625 ± 0.03 once b = 36..44 points are included).
