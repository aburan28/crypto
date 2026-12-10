# Do Solinas-type primes change index-calculus cost? Protocol (counts, matched primes)

**Status: frozen** by the commit that adds the line `FROZEN.sha256`, before any
`ecbench run` of the specs in `specs/`. Goal: `docs/ACTIVE.md` ("find a pattern
for p+1", plus the earlier request to compare index-calculus yield on Solinas and
matched primes). Follows `research/solinas_distribution_20261023/` (the order
distribution matches the matrix model for the prime's residue class),
`research/pfdr_p_plus_1_subgroups_20261210/` (pair-sum coincidences: no growth)
and the frontier campaign `research/ic_frontier_campaign_20261015/` (arms,
frozen parameters, pricing).

## Question and claim classes

Does the shape of `p` (a low-weight signed-binary prime, Solinas-type) change the
measured cost of the repository's index-calculus arms **relative to matched rho on
the same curve**, beyond what the prime's size and residue class already do?

| sentence | class |
|:--|:--|
| per-curve `R_w = mean S(IC arm) / mean S(rho-neg)` at weight `w ∈ {0, 0.1, 1}` GAE per native operation, from verified `ecbench` counts | exact computation (counts, AGENTS.md §5a band) |
| `R` of Solinas-type primes differs from `R` of residue-matched or generic primes | comparative / statistical (this protocol) |
| theory: the pair-table cost depends on the factor-base size and the subgroup order, not on the form of `p` | heuristic estimate: the null is expected |
| anything about 224-bit primes, deployed curves, wall time or ECDLP security | out of scope: not established |

## Designs and arms

Curves are `y² = x³ − 3x + b` with the smallest `b` giving prime order, order counted
exactly and the generator checked by `[n]G = O`
(`examples/prime_role_curves.rs`; two curves per prime; seed 20261210). The primes
and curves are in `curves/` and `primes/`.

**Design A, generic pair-table IC**, sizes `n ∈ {20, 24, 28}` bits.

- *Solinas role:* primes `±2^e₁ ± 2^e₂ … ± 1` of exactly `n` bits with 3, 4 or 5
  nonzero signed digits (weights 3, 4, 5) and every other exponent `≥ 6`; three
  per weight where available (seeded order), 9 per size.
- *Matched role:* one random prime of `n` bits with the same `p mod 480`
  (`480 = 2^5·3·5`) per Solinas prime. *Generic role:* one random `n`-bit prime
  per Solinas prime.
- Arms: `rho-neg` (reference), `ic-pair` (frozen from the campaign's `params.json`:
  pair size 32 / 162 / 407, `max_trials` 1,410,236 / 4,243,777 / 26,479,085),
  `ic-pair-quarter` (positive control: pair size ÷ 4, same trials), `rho-neg-aa`
  (A/A control).

**Design B, PKM Kummer tower**, sizes `n ∈ {20, 22, 24, 26}` bits.

- *Solinas role:* primes `1 + Σ ±2^e` (2 to 4 signed powers, leading exponent `n − 1`
  or `n`) with 2-adicity `k = v₂(p − 1) ≥ t`, `t = 8, 9, 9, 10` (the campaign's
  registered ladder), up to two per weight.
- *Matched role:* Proth primes `c·2^k + 1` (`c` odd, random) of `n` bits with the same
  `k`, up to three per Solinas prime (fewer exist at 20 and 22 bits; the counts
  are below).
- Arms: `rho-neg`, `ic-pkm` (`prime-kummer:t = 8, 9, 9, 10`, `rootfind-mitm:m=3`,
  `max_trials` 2,000,000), `ic-pkm-lowt` (positive control: `t − 3`), `rho-neg-aa`.

Primes per role and size (final, from the committed curve files):

| design | bits | Solinas | matched | generic |
|:--|--:|--:|--:|--:|
| A | 20 / 24 / 28 | 9 / 9 / 9 | 9 / 9 / 9 | 9 / 9 / 9 |
| B | 20 / 22 / 24 / 26 | 6 / 5 / 6 / 6 | 14 / 14 / 18 / 18 | none |

Targets: 8 public targets per curve (`target_seed` 20261210100), 2 rounds, 1 warmup,
alternating order, `seed` 20261210201, isolation `L0` (counts only), spec schema
`ecbench.spec/v2` with `curve_policy` diagnostic (these primes are off the canonical
ladder).

## Statistic and decision rule

Per curve `log R_w`; per prime the mean over its curves; per size the difference of
the role means (Solinas minus matched, and for design A Solinas minus generic); `T_w`
the sum over sizes. Two-sided stratified permutation test of the role labels among
the primes of each size (200,000 draws, seed 20261210, add-one p-value).
`examples/solinas_yield_analysis.rs` computes exactly this; it reports the
geometric-mean `R` per role and size next to `exp(T_w)`.

Tests: design A, Solinas vs matched × 3 weights (confirmatory) and Solinas vs generic
× 3 weights (secondary); design B, Solinas vs matched × 3 weights: `m = 9`. `α = 0.01`,
Bonferroni threshold `0.0011`.

**Power check (arithmetic).** The smallest attainable two-sided p of a 200,000-draw
test is `1/200,001 = 5·10⁻⁶ < 0.0011`. The number of distinct label arrangements
exceeds the draws in every comparison (design A: `C(18,9)³ ≈ 1.1·10¹⁴`; design B:
`C(20,6)·C(19,5)·C(24,6)²` is larger still), so the permutation distribution is not
truncated by the number of primes. The detectable effect is set by the prime-to-prime
scatter of `log R`, which is not known before the run, so no minimum detectable effect
is claimed here; the report gives the observed scatter.

**Verdict wording.** "Differs from matched primes" only if `p < 0.0011`; otherwise "within
the matched-prime distribution". Effect size (`exp(T_w)`, the ratio of geometric means)
is reported next to every p-value.

**Instrument valid** only if all three hold, per design; otherwise the design's verdict
is "inconclusive":

1. *Verified:* every run of `rho-neg` and the frozen IC arm is verified on at least 90%
   of the curves of each role (a curve with an unverified run is excluded and counted).
2. *Positive control:* the median over curves of `S(control arm) / S(frozen IC arm)` at
   `w = 0.1` is at least 1.10 (the detector sees a base-size effect).
3. *A/A:* `|S(rho-neg-aa) / S(rho-neg) − 1| ≤ 0.01` at every weight on every curve.

## Route, custody and deviations

The default route is Iso Lab on EKS Spot (`isolab-eks`). It is **not available here**: the
experiment-commit verification (`check-experiment-git`) needs GitHub access that this
session's repository name no longer resolves, and no AWS identity is valid in this
container. Counts do not depend on the host, so the specs run **locally**
(`ecbench run --cpus none --allow-busy`, `L0`), a deviation from the repository default,
recorded here. No cloud money is spent. Raw sessions are large and go to the artifact
store when it is reachable; otherwise only their hashes are committed (see the report).

## Disclosures before the freeze

- The 20-bit design-A spec was run once locally to time the setup (5,184 records, all
  verified, 85 s) and its output band was passed through the analysis program to test
  parsing. Only structure was inspected (row counts, 0 unmatched curve ids, an A/A
  deviation of 0), plus two band rows displayed by accident: they show the positive-control
  arm costlier than the frozen arm on one curve. The effect statistic was not read. The
  frozen run of this spec replaces it (same seeds; counts are deterministic).
- Design-B generators stalled twice before an attempt limit was added; the shortfalls of
  matched primes at 20 and 22 bits are a property of the prime sets (few Proth primes with
  `v₂(p − 1) = k` exist at those sizes).

## What does not count

Changing sizes, weights, arms, frozen parameters, targets, seeds, the statistic or the
threshold after the first run of a frozen spec; dropping a curve; re-running a curve for a
different answer. A change is a new, labelled protocol; both are reported.

## Scope sentence (before the run)

A clean result covers counts of the repository's pair-table (design A) and PKM-tower
(design B) arms on `a = −3` curves of 20–28 and 20–26 bits with 8 public targets each. It
does not cover larger primes, other arms, timing, the full Solinas shapes of NIST sizes, or
any security statement. The number of Solinas-type primes at these sizes is limited by the
sizes themselves; the comparison cannot rule out an effect that appears only at
cryptographic sizes.
