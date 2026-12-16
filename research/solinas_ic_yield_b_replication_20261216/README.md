# Replication of the PKM-tower Solinas-vs-matched comparison: not replicated

Protocol [PROTOCOL.md](PROTOCOL.md), frozen in commit `4b7c313` (hashes in `FROZEN.sha256`) before any run.
Counts only (`L0`), run locally (recorded in the protocol). Figure [replication.svg](replication.svg); analysis
[result-B.json](result-B.json) (replication) and [result-B-pooled.json](result-B-pooled.json) (descriptive pooled
run); audit summary [audit-summary.json](audit-summary.json). Instruments: the study-1 generator and analysis
program (hashes in `FROZEN.sha256`), `run_all.sh`.

## Result

**Not replicated, in the protocol's wording: within the matched-prime distribution.** The first study's design B
read `exp(T)` 1.18 to 1.20 (uncorrected p 0.06 to 0.11). On 32 disjoint Solinas-type primes the ratio is below 1
at every weight and nowhere near the threshold `0.0033`:

| `w` (GAE per native op) | `exp(T)` | p (two-sided, 200,000 draws) |
|--:|--:|--:|
| 0 | 0.980 | 0.784 |
| 0.1 | 0.980 | 0.777 |
| 1 | 0.979 | 0.767 |

Instrument valid: 240 curves analysed, 0 unverified, 2 excluded (the shared `(22, 1299)` key, stated in the
protocol), replay-all audits of the 3 sessions all pass, positive control median `S(ic-pkm-lowt) / S(ic-pkm)` at
`w = 0.1` is 2.72 (needs 1.10), A/A deviation 0.

Per size at `w = 0.1`, geometric mean of `R = S(ic-pkm) / S(rho-neg)`:

| bits | Solinas primes | matched primes | Solinas | matched | ratio |
|--:|--:|--:|--:|--:|--:|
| 22 | 10 | 27 | 37.68 | 38.14 | 0.988 |
| 24 | 12 | 33 | 28.85 | 28.50 | 1.012 |
| 26 | 10 | 29 | 48.00 | 49.00 | 0.980 |

For comparison, the first study's per-size ratios at `w = 0.1` were 22 bits: 1.137, 24 bits: 1.009, 26 bits: 1.008; most of its excess sat at 22 bits, a size with 5
Solinas-type primes.

![replication](replication.png)

**Descriptive pooled run** (first study's 22, 24 and 26-bit primes plus these, one stratified permutation test,
not part of the decision rule): `exp(T)` 1.045, 1.043, 1.037 at `w = 0, 0.1, 1`, p
0.44, 0.45, 0.51; 15, 18 and 16 Solinas-type primes against 41, 51 and 47 matched primes per
size (6 curves excluded for shared identifiers across the two sets). The pooled ratio is 1.04 (product over three sizes) and is nowhere near significance.

## Reading

The 1.2× in the first study was within the scatter of five or six primes per size. No difference between
Solinas-type and matched primes has been found in the index-calculus counts of either arm (pair table, PKM tower)
or in the pair-sum coincidence ladder, at the sizes tested. That is the evidence; it is not a proof for larger
primes.

## What this does not show

Only PKM-tower counts at 22 to 26 bits with 8 public targets per curve. A difference at cryptographic sizes, in
other arms, or in wall time is not excluded; the primes of each size are few by construction.

## Corrections and disclosures

- The protocol's power line gives `C(45,12)` as about `2.8·10¹⁰`; the correct value is about `2.9·10¹⁰`. It does
  not change any statement (the number of arrangements still far exceeds the draws).
- The replication was prompted by a non-significant result of the first run: exploratory origin, fixed
  confirmatory rule, as the protocol says.
- Raw sessions (182 MB) are not stored (no valid AWS identity): only hashes, the audit summary and
  per-curve rows. `run_all.sh` regenerates them in about 9 minutes from the frozen specs.
