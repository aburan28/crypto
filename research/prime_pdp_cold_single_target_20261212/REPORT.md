# Cold single-target prime-field PDP decomposition cost

Task T-253, 2026-12-12. PR #7898. The lane's original question — a drastic
single-target reduction — stayed open through PR #7876, and the e2e result
(PR #7896) is warm-only. This task prices the cold path with the split table
in hand.

## Mechanism under test

**Lazy split search.** The left half-depth table is built once; right-half
2-sums are generated on demand in deterministic index order, each subtracted
from the target and looked up in the left table; the full DP prefix-sum rule
chain is re-checked on the concatenated witness before returning, exactly as
in the split query. No right table is ever materialized.

Arms, all charged construction + query in group-addition units on matched
LCG targets (seed 0x20261212): full split table, right-lazy, and direct
first-hit k-SUM (combinations with repetition, lexicographic index order).

Falsification target (declared before running): right-lazy cold total must be
below the full split cold total on a majority of the matched decomposable
targets, with every returned decomposition re-checked by exact group law.

## Measurements (toy tier, group-addition units, `[pcc:unverified]`)

### Main fixture: p=4093 prime order, b=30, m=4, 200 matched targets

| arm | construction | query (median) | cold total | found |
|---|---|---|---|---|
| full split table | 1680 | 9 | **1689** | 200/200 |
| right-lazy | 840 | 25 | **865** | 200/200 |
| on-demand 2+1+1 | 0 | 378 | **378** | 200/200 |
| both-lazy bounded | 0 | 303 | **303** | 200/200 |
| direct k-SUM | 0 | 24798 | 24798 | 200/200 |

**Lazy is below full on 200/200 targets; cold total 865 vs 1689 (1.94x lower) [pcc:unverified].**
Every witness in every arm re-checked by exact group law. Direct k-SUM is
~29x the lazy cold total at this density.

### Follow-up measurement: cheaper cold mechanisms (same fixture, 200 matched targets)

Two table-free mechanisms push the cold total below the right-lazy 865:

- **On-demand 2+1+1** (m=4 only): no left table; per right 2-sum, the
  complement is tested against the box by subtracting every box point and
  checking membership. Cold total **378** — the per-right-pair box scan
  (30 subtractions) is the cost driver, so the mechanism is box-size
  sensitive.
- **Both-lazy bounded**: right-pair scanning interleaved with left-state
  generation; each new left state is complemented and looked up in the
  scanned-right set; on left exhaustion the arm falls back to a regenerated
  left set and a right rescan. No construction, no box-size multiplier
  (~3 adds per step). Cold total **303** — the cheapest cold mechanism
  measured, 2.85x below right-lazy and 5.6x below the full split table.

Both arms agree with the split query on the found rate (200/200) and pass
the found-rate-agreement test; every witness re-checked by exact group law.
On the sparse fixture's misses (b=10, m=3), miss-query medians are: right-lazy
160, full split 40, both-lazy 180 — the miss case still favors the full
table, and both-lazy's fallback rescan is its most expensive path.

### Sparse fixture miss case: b=10, m=3, 190/200 targets non-decomposable

Left construction is 0 additions (one-coordinate half); right-lazy scans all
pairs on a miss: query median 160 vs the split arm's 40. Cold miss totals:
lazy 160 vs full split 120 — **the miss case flips to the full table.**

### Derived crossover (labeled)

With hit density d, lazy expected cold cost = 25d + 160(1-d); full split =
80 + 9d + 40(1-d) (sparse-fixture construction rates). Lazy wins for
d > ~0.39. The main fixture sits at d = 1 (lazy wins 1.94x); the sparse
fixture at d = 0.05 (full table wins). The crossover is a property of the
target density relative to the box, not of either mechanism's correctness.

## Decision

The lane's original question gets its first measured answer at toy tier: the
cold single-target decomposition cost drops from 1689 to 865 group additions
— a 1.94x reduction — when targets are decomposable at the fixture density,
with every answer exact. This is **not** a drastic (order-of-magnitude)
reduction, and it is density-conditional: below d ~ 0.39 the full table wins.
Class: engineering [pcc:unverified]. The direct k-SUM baseline is dominated
29x, so the table family is the right cold mechanism class at these densities.
The follow-up measurement answers the next question: both-lazy bounded
reaches cold total 303 at this density, with the trade-off that its miss path
is the most expensive of the three table mechanisms (fallback rescan).

## Caveats

- Group-addition units; box construction, root work, hashing, memory and
  witness clones unpriced and shared.
- Lazy query cost depends on the scan order (index order vs BTreeMap order);
  the comparison is between mechanisms, not a re-ranking of the split query.
- Toy tier only; no deployed-curve or asymptotic claim.
- Deterministic: repeated runs byte-identical raw-result.json
  (sha256 94db47c8...).

## Reproduction

```
cd research/prime_pdp_cold_single_target_20261212/native
cargo test --release   # 19/19
cargo run --release    # writes runs/raw-result.json; all hard checks pass
```