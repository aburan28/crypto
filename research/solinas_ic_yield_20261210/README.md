# Do Solinas-type primes change index-calculus cost? Result: within the matched-prime distribution

Protocol [PROTOCOL.md](PROTOCOL.md), frozen in commit `cee035d` (hashes in `FROZEN.sha256`) before any
run of the specs. Counts only (`L0`), run locally (cloud route blocked here, recorded in the protocol).
Figure [yield_ratio.svg](yield_ratio.svg); analysis [result-A.json](result-A.json),
[result-B.json](result-B.json); audit summary [audit-summary.json](audit-summary.json). Instruments:
`examples/prime_role_curves.rs`, `examples/solinas_yield_analysis.rs`; orchestration `run_all.sh`.

## Result

Both designs are valid instruments and neither shows a difference between Solinas-type primes and
matched primes at the preregistered threshold.

| check (PROTOCOL.md) | design A (pair-table IC) | design B (PKM tower) |
|:--|:--|:--|
| runs verified, curves analysed | 162 of 162, 0 unverified | 172 of 174 (2 excluded, see below), 0 unverified |
| replay-all audit of the 7 sessions | all pass (`audit-summary.json`) | all pass |
| positive control: median `S(control) / S(frozen IC arm)` at `w = 0.1` (needs at least 1.10) | 2.26 | 2.65 |
| A/A: largest `abs(S(rho-neg-aa) / S(rho-neg) − 1)` (needs at most 0.01) | 0.0 | 0.0 |

`exp(T_w)` is the product over sizes of the ratio of the geometric-mean `R` (Solinas over the other
role): above 1 means the Solinas-type primes cost more relative to rho. Two-sided stratified
permutation test, 200,000 draws, Bonferroni threshold `0.0011` over the 9 tests.

| comparison | `w` (GAE per native op) | `exp(T)` | p |
|:--|--:|--:|--:|
| A: Solinas vs **matched** | 0 | 1.079 | 0.363 |
| A: Solinas vs **matched** | 0.1 | 1.075 | 0.398 |
| A: Solinas vs **matched** | 1 | 1.060 | 0.542 |
| A: Solinas vs generic | 0 | 1.015 | 0.863 |
| A: Solinas vs generic | 0.1 | 1.013 | 0.884 |
| A: Solinas vs generic | 1 | 1.002 | 0.980 |
| B: Solinas vs **matched** (Proth, same 2-adicity) | 0 | 1.204 | 0.057 |
| B: Solinas vs **matched** | 0.1 | 1.198 | 0.064 |
| B: Solinas vs **matched** | 1 | 1.176 | 0.113 |

**Verdict, in the protocol's wording:** for design A, Solinas-type primes are within the
matched-prime distribution (and within the generic-prime distribution); for design B, Solinas
primes are within the matched-prime distribution. No test is below `0.0011`; the smallest is
0.057.

## Distance to matched rho (the success-criterion view, not a pass/fail gate)

Geometric mean of `S(IC arm) / S(rho-neg)` on the same curve at `w = 0.1`; `1` is matched rho. Every
index-calculus arm stays above rho at these sizes whatever the role of the prime.

Design A (`ic-pair`):

| bits | Solinas primes | Solinas | matched | generic |
|--:|--:|--:|--:|--:|
| 20 | 9 | 8.70 | 8.37 | 9.05 |
| 24 | 9 | 11.88 | 11.59 | 11.57 |
| 28 | 9 | 19.31 | 19.11 | 18.80 |

Design B (`ic-pkm`):

| bits | Solinas primes | matched primes | Solinas | matched |
|--:|--:|--:|--:|--:|
| 20 | 6 | 14 | 21.50 | 20.77 |
| 22 | 5 | 14 | 42.22 | 37.14 |
| 24 | 6 | 18 | 29.09 | 28.82 |
| 26 | 6 | 18 | 47.66 | 47.27 |

![yield ratio](yield_ratio.png)

Descriptive, not part of the decision rule: in design B the Solinas-type primes cost more than the
matched Proth primes in all four sizes at `w = 0` and `w = 0.1`, and in three of four at `w = 1`
(`exp(T)` 1.18 to 1.20, uncorrected p 0.06 to 0.11). With 5 or 6 Solinas primes per size and this
scatter that is not distinguishable from chance; a protocol with more primes per size would be needed
to say more.

## What this does not show

- Counts of two arms (pair table, PKM tower) on `a = −3` curves of 20 to 28 bits with 8 public targets per
  curve. Nothing about larger primes, other arms, timing, the Solinas shapes of NIST sizes or security.
- The comparison cannot rule out an effect that appears only at cryptographic sizes. Solinas-type primes
  at these sizes are few, which sets how many primes each role has.
- It does not test the `p + 1` structure directly; design B's primes are the `p − 1` (Kummer) side. The `p + 1`
  side is covered by `research/pfdr_p_plus_1_subgroups_20261210/` (pair-sum coincidences, no growth) and
  `research/p_plus_1_pattern_20261209/`.

## Deviations and disclosures

- **Route.** Run locally, not on Iso Lab (the commit verification and AWS access are unavailable in this
  session). Counts do not depend on the host; recorded in the protocol.
- **Two curves excluded in design B.** Two matched primes at 20 bits (784897 and 690689) have the same trace,
  so the curve identifier does not identify which prime a curve belongs to; the frozen analysis program
  excludes such curves and counts them (`unmatched_curve_ids` = 2). Both are matched-role curves. The
  protocol named only unverified curves as an exclusion, so this is a disclosure, not a preregistered rule.
- **Pre-freeze run.** As disclosed in the protocol, the 20-bit design-A spec was run once before the freeze
  to time it; its effect statistic was not read, and the frozen run replaces it.
- **Prime sets.** Matched Proth primes are scarce at 20 and 22 bits (14 matched primes at each size, for 6 and 5 Solinas
  primes, where 18 and 15 were requested); weight-3 Solinas primes are few at some sizes (the share was filled from weights 4 and 5).
- **Raw data.** The 252 MB of session records are not in the artifact store (no valid AWS identity); only
  `audit-summary.json` (session ids, binary hash, audit flag) and the per-curve `R` rows inside
  `result-A.json` and `result-B.json` are committed. They suffice to recompute the statistics; the sessions
  are regenerated by `run_all.sh` (about 17 minutes) from the frozen specs.
