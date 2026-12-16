# Prime-field PDP relation finding: direct cost-reduction search

Date: 2026-12-11. Conductor: T-201. Branch: `research/prime-pdp-relation-cost reduction-20261211`.
PR: #7876. Tier: **toy**. Every measured value is `[pcc:unverified]`.

## 1. Scope and method

The task is to find a **drastic cost reduction for finding relations in the point-decomposition
problem (PDP) over prime fields**, excluding external asymptotic papers from the approach. Given
`E/F_p`, a small-abscissa factor base, and a residual `R`, the engine must return factor-base points
whose group sum is `R`, checked by exact curve arithmetic.

All selection and predictor panels use **first-hit** search: work stops at the first valid generic
decomposition, and a found target contributes exactly one relation. Shifted boxes that cross `p`
are evaluated as the two disjoint canonical intervals `[s,p)` and `[0,(s+B) mod p)`; no noncanonical
abscissa is admitted. The batch comparisons use identical target sets and the same one-relation-per-
found-target output, with DP setup and lookup verification counted in group additions.

The direct baseline is the measured root-finding/MITM family. No external asymptotic algorithm is
used.

## 2. Derived leads and outcomes

### Lead A — target-specific dilation or shifted-box selection (tested; obstructed)

Two exact ways to change the factor-base box were measured:

- **Dilation:** `E_u: y² = x³ + a u⁴ x + b u⁶`, `(x,y) ↦ (u²x,u³y)`. A decomposition on the dilated
  model is mapped back by `u^{-2}, u^{-3}` and checked on the original curve.
- **Shift:** use the abscissa interval `[s, s+B)` on the same curve, with the wrapped case handled
  as above.

Both can reduce the smallest successful box for individual targets (examples: base `B = 16` to
dilated `B = 4`; base `B = 32` to dilated `B = 2`; a target with no base hit in the grid obtains one
after dilation). The transport control checks the selected best-dilation hit on each panel row and
maps it back to the original target exactly.

**Obstruction.** The full selection scan is much more expensive than the base first-hit search, and
pilot-selected models can overfit. On the held-out panel, charged selection plus holdout work exceeds
the base panel in every measured cell; one selected shift also failed to exceed the base
holdout. This is not a cost reduction without a cheap, generalizable predictor.

### Lead B — cheap coordinate-only predictors (tested; small and inconsistent effects)

Predictors tested without oracle search during selection: per-target dilation minimizing the
presented target's x-coordinate; a shifted box centered on the target's x-coordinate; and a shared
pilot-selected dilation.

The centered box can raise coverage, but the first-hit cost per found relation changes only slightly
and inconsistently. Examples from the 16-target tradeoff panel (one relation per found target):

| p | m | B | base found / cost per relation | centered found / cost per relation |
|--:|--:|--:|--:|--:|
| 251 | 3 | 7 | 4 / 15.50 | 16 / 14.50 |
| 251 | 3 | 14 | 16 / 16.50 | 16 / 14.50 |
| 1019 | 3 | 5 | 8 / 13.50 | 16 / 12.50 |
| 1019 | 3 | 11 | 14 / 12.64 | 16 / 12.50 |
| 1019 | 3 | 22 | 16 / 12.50 | 16 / 11.50 |
| 4093 | 3 | 8 | 12 / 12.83 | 16 / 11.50 |
| 4093 | 3 | 16 | 16 / 12.50 | 16 / 11.50 |

These are small constant-factor movements in either direction, not a drastic relation-finding
reduction. The full panel, including zero-hit and wrapped-box cases, is in `tradeoff_panel`.

### Lead C — precomputed batch decomposition table (matched, mixed)

A batch table stores one canonical decomposition per reachable point. A state-based DP builder
retains one witness per reachable partial sum instead of enumerating every tuple; it produces the
identical key set and valid witnesses on every cell.

The **per-entry setup diagnostic** (setup additions divided by all reachable entries) is not a
cost reduction claim: it uses a different denominator from a target batch. The matched comparison therefore
uses the same targets and one first-hit relation per found target, with DP setup plus counted lookup
verification. At eight targets the direct/table ratios were:

| p | m | direct group adds | DP setup + lookup adds | direct / table |
|--:|--:|--:|--:|--:|
| 101 | 2 | 30 | 60 | 0.500 |
| 101 | 3 | 62 | 36 | 1.722 |
| 251 | 2 | 38 | 236 | 0.161 |
| 251 | 3 | 62 | 36 | 1.722 |
| 1019 | 2 | 20 | 1,232 | 0.016 |
| 1019 | 3 | 108 | 1,368 | 0.079 |

So the table wins two small `m = 3` cells and loses the others. A prefix scaling panel shows the
amortized trend rather than a universal verdict:

- `p = 101, m = 3`: direct/table **3.250** at 64 targets;
- `p = 251, m = 3`: **2.917** at 64 targets;
- `p = 1019, m = 3`: **0.304** at 64 targets (still behind);
- all measured `m = 2` cells at 64 targets except `p = 101` remain behind.

This is a **conditional amortized result on selected toy cells**, not a general batch cost reduction. Root
computations, hash-table work, allocations, and memory bandwidth remain unpriced; the ratios are in
group-addition units only.

**Rank control (matched DP tables).** Using the same curves and the DP table, with a
prime-subgroup generator and deterministic entry order, **no measured cell reached full rank** on
the batch curves. The largest-prime-subgroup orders on these fixtures are small (13, 13, 29), and
many table points lie outside the subgroup used for the rank test. The `p = 251, m = 3` fixture
supplied zero usable rows. Thus the table is a relation diagnostic, not a solver-ready source; the
per-entry and matched-batch measurements do not establish usable independent relations. Raw outcomes
(including curve coefficients) are in `rank_panel`.

### Lead D — what would still be needed for a drastic reduction

The missing object is a mechanism that lowers **total work per collected relation**, not merely a
higher-coverage box or a lower per-entry setup average. The next discriminating experiments are:

1. a cheap predictor evaluated on a large held-out panel with selection cost included and a null
   model;
2. a table construction below the DP's `|G|`-state space, with rank and witness correctness retained;
3. a matched batch measurement at enough targets to establish any amortized crossover, with hash and
   memory work priced.

## 3. Evidence and reproduction

Native crate: `research/prime_pdp_relation_speedup_20261211/native/`.

```
cargo test --release   # 11/11 arithmetic/oracle tests pass
cargo run --release    # all hard checks pass
```

Artifacts:

- `native/runs/raw-result.json` — `selection_panel`, `coverage_panel`, `holdout_panel`,
  `predictor_panel`, `tradeoff_panel`, `batch_panel`, `batch_scaling_panel`, and `rank_panel`;
- `native/runs/run-output-20261211.txt` — the complete console record;
- `pipeline.svg` — the visual summary.

Every batch lookup is checked by group re-addition, the direct and table found sets are required to
match, and the rank panel is deterministic. The transport control covers each selected best-dilation
hit; it is a correctness control, not a claim that every scanned decomposition was transported.

## 4. Decision

- **No drastic single-target PDP cost reduction was found.** Box selection and cheap predictors show
  coverage effects, but selection cost, overfitting, or small inconsistent first-hit changes prevent
  a cost reduction claim.
- **The batch table is a mixed, conditional amortized diagnostic.** It wins some small `m = 3`
  panels and loses others; the per-entry average alone is not evidence of a gain. The matched rank
  control reached full rank on none of the batch curves, so the table is not shown to be a
  solver-ready relation source.
- The general prime-field relation-finding exponent is unchanged. The next work must lower total
  work per collected relation on matched, held-out workloads.

## 5. Sources checked

KB revision `d47bbc4827ae4884b5df841f6110b2f2`, last_refresh 2026-11-20. Queries covered prime-field
PDP relation finding, root-finding baselines, and decomposition oracles. The direct prior-art
boundary was read from local committed records:

- `research/notes/index-calculus/RESEARCH_RESIDUAL_WALKS.md` §10.4–10.5 (measured S3/S4 and
  meet-in-the-middle oracle costs);
- `docs/ml-dataset/PRIME-ROOT-CHAIN.md` (signed-prefix S3 root search and group-lift checks);
- `research/cuberoot_engine_mitm_20261208/README.md` (the generic six-sum reference);
- `papers/rootfinding-decomposition/README.md` (the direct-subtraction root-finding baseline and its
  scope limits).

The external asymptotic papers excluded by the request are not used as mechanisms or evidence here.
