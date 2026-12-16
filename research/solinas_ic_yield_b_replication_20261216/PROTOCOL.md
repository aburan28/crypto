# Replication of the PKM-tower Solinas-vs-matched comparison on disjoint primes (preregistered)

**Status: frozen** by the commit that adds `FROZEN.sha256`, before any `ecbench run` of the specs in
`specs/`. Follows [`research/solinas_ic_yield_20261210`](../solinas_ic_yield_20261210/README.md) (design B:
`exp(T)` 1.18 to 1.20 for Solinas-type over matched primes, uncorrected p 0.057, 0.064, 0.113; reading
"within the matched-prime distribution" at the threshold 0.0011). That result was **not** significant after
correction. This study asks whether the direction replicates on disjoint primes with about twice as many
Solinas-type primes. Its origin is exploratory (the first run suggested it); the replication test itself is
confirmatory and uses a fixed rule.

## Question and claim classes

Does the PKM Kummer-tower arm cost more, relative to matched rho on the same curve, on Solinas-type primes
than on Proth primes of the same size and the same 2-adicity `v₂(p − 1)`?

| sentence | class |
|:--|:--|
| per-curve `R_w = mean S(ic-pkm) / mean S(rho-neg)` at `w ∈ {0, 0.1, 1}` from verified `ecbench` counts | exact computation |
| `R` differs between Solinas-type and Proth primes | comparative / statistical (this protocol) |
| anything about larger primes, other arms, timing or security | out of scope: not established |

## Design (unchanged from design B of the first study except where stated)

- Sizes `22, 24, 26` bits (the 20-bit size is dropped: too few primes). Arms: `rho-neg` (reference),
  `ic-pkm` (`prime-kummer:t = 9, 9, 10`, `rootfind-mitm:m=3`, `max_trials` 2,000,000), `ic-pkm-lowt`
  (positive control, `t − 3`), `rho-neg-aa` (A/A control). 8 public targets per curve, 2 rounds, 1 warmup,
  `L0`, spec `ecbench.spec/v2` diagnostic. **New seeds:** `target_seed` 20261216100, measurement seed
  20261216201, prime and curve generator seed 20261216.
- **Primes are disjoint from the first study** (the generator excluded every prime of its design-B files;
  overlap checked: 0). Solinas role: up to 5 primes per weight (3, 4, 5) among the unused Solinas-type
  primes (weight 3 is nearly exhausted); matched role: up to 3 Proth primes `c·2^k + 1`, same `k`, same size,
  per Solinas prime. Two curves per prime.

| bits | Solinas primes | matched primes | curves |
|--:|--:|--:|--:|
| 22 | 10 | 27 | 74 |
| 24 | 12 | 33 | 90 |
| 26 | 10 | 29 | 78 |

The first study had 5 / 6 / 6 Solinas primes at these sizes, so this is 32 against 17 (1.9 times).

## Statistic and decision rule

Same as the first study: per prime the mean of `log R_w` over its curves; per size the difference of the role
means (Solinas minus matched); `T_w` the sum over sizes; two-sided stratified permutation test of the role
labels within each size (200,000 draws, seed 20261216, add-one p). `examples/solinas_yield_analysis.rs`
(unchanged since the first study; its hash is in `FROZEN.sha256`).

- **Primary (confirmatory):** the three tests `w = 0, 0.1, 1` of this replication; `α = 0.01`, Bonferroni
  threshold `0.0033`. The effect **replicates** only if at least the `w = 0.1` test is below `0.0033` with
  `exp(T) > 1`. Otherwise: **not replicated** (within the matched-prime distribution).
- **Descriptive (not a test):** the pooled analysis of the first study's sizes 22, 24, 26 and this
  replication in one stratified permutation test, reported as such.
- **Instrument valid** only if: (1) every run of `rho-neg` and `ic-pkm` is verified on at least 90% of the
  curves of each role; (2) median over curves of `S(ic-pkm-lowt) / S(ic-pkm)` at `w = 0.1` is at least 1.10;
  (3) `|S(rho-neg-aa) / S(rho-neg) − 1| ≤ 0.01` at every weight on every curve. Otherwise "inconclusive".
- **Exclusion rule, stated in advance:** a curve whose identifier `(bits, trace)` is shared by more than one
  prime in the curve files cannot be assigned to a role and is excluded and counted (the first study hit
  this once; here the key `(22, 1299)` is shared by primes 3936769 and 2342401, so their curves are excluded).
  Unverified curves are excluded and counted.

**Power check.** The smallest attainable two-sided p of 200,000 draws is `5·10⁻⁶ < 0.0033`. The number of
label arrangements per size, `C(37,10)`, `C(45,12)`, `C(39,10)` (about `3.5·10⁸`, `2.8·10¹⁰`, `6.4·10⁸`), exceeds
the draws, so the test is not truncated. No minimum detectable effect is claimed: it depends on the
prime-to-prime scatter, which the report gives.

## Route, custody, what does not count

Local counts (`ecbench run --cpus none --allow-busy`, `L0`): the isolab route is unavailable in this session
(no valid AWS identity; experiment-commit verification not reachable). Raw sessions are not stored (no
artifact-store access); hashes, the audit summary and per-curve rows are committed. Changing sizes, primes,
arms, seeds, the statistic, the threshold or the exclusion rule after the first run of a frozen spec, or
dropping or re-running curves, is a new labelled protocol; both are reported.

## Scope sentence

A clean result covers counts of the PKM Kummer-tower arm on `a = −3` curves of 22 to 26 bits with 8 public
targets per curve. It does not cover larger primes or other arms, and says nothing about the pair-table arm,
timing or security. Replication on disjoint small primes does not test cryptographic sizes.
