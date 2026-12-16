# PDP rank-preserving relation generation on the prime-order fixture

Task T-223, 2026-12-12. PR #7889. Follow-up of the split-state table study
(`research/prime_pdp_split_table_20261211/`, PR #7887) and PR #7876, whose
declared remaining gap was a full-rank relation cell: both prior studies
recorded that the batch table never reached full rank, so it stayed a
relation diagnostic rather than a solver-ready source.

## Hypothesis and design

The prior full-rank failures used the small batch curves, where the prime
subgroup has order 13 or 29: rows can only come from decomposable subgroup
targets, so rows_used is bounded by the subgroup size, while the factor-base
column count can be larger. On the p=4093 prime-order fixture the whole group
is the prime subgroup (n=3967), every decomposable point yields a relation
row, and the row right-hand side is the free known discrete log: targets are
[k]g for k=1..n-1, queried against the split-state table, with every witness
re-checked by exact group law.

Falsification target (declared before running): success = rank equals the
factor-base column count on the main fixture;
if rank < cols, diagnose the deficiency and try m variants; if no variant
reaches full rank, record the deficiency structurally. Every witness must
sum exactly to its target under the group law [pcc:unverified].

## Measurements (toy tier, group-addition units, `[pcc:unverified]`)

### Main fixture: p=4093 prime order n=3967, b=30, m=4

- Found 3966/3966 subgroup targets (100%), every witness re-checked by
  exact group law [pcc:unverified].
- Relation matrix over the 30 factor-base columns: **rank 30/30, full rank**.
- Counted cost: construction 1680 group additions; queries 50614 additions
  and 46648 lookups for all 3966 targets (~12.8 additions/target, dense-case
  first-hit scans); elimination derived at rank x rows x (cols+1) ~ 3.7M
  field operations (labeled derived, not counted in the binary).

### m variants on the same fixture

| m | found | rank | full | construction adds | query adds | query lookups |
|---|---|---|---|---|---|---|
| 3 | 2570/3966 | 30/30 | yes | 840 | 790128 | 787558 |
| 4 | 3966/3966 | 30/30 | yes | 1680 | 50614 | 46648 |
| 5 | 3966/3966 | 30/30 | yes | 13800 | 74430 | 70464 |

m=3 reaches full rank but pays 16x the query additions: its right half is
one coordinate deep, so the 34% missed targets each scan the whole right
table. m=4 is the balanced choice at this density; m=5 pays more in
construction (the 3-deep right half saturates) for no coverage gain.

### Structural panel: the small batch curves (m=4, explicit boxes)

| curve | subgroup n | cols | decomposable subgroup targets | rank |
|---|---|---|---|---|
| p=101, b=11 | 13 | 8 | 12 | 7/8 |
| p=251, b=16 | 13 | 16 | 12 | 11/16 |
| p=1019, b=20 | 29 | 22 | 28 | 19/22 |

Two distinct failure modes, both structural:

1. p=251: only 12 subgroup targets are decomposable while cols=16, so
   full rank is impossible before elimination runs (rows < cols).
2. p=101 and p=1019: enough rows exist (12 >= 8, 28 >= 22) but the exponent
   vectors of subgroup decompositions are dependent: rank 7/8 and 19/22.
   With the subgroup so small, the decompositions of its points are too
   few and too correlated to span.

The prior studies' missing full-rank cell is thus explained: it was a
subgroup-size bottleneck, not a table defect. On a curve whose whole group
is the prime subgroup, the same table reaches full rank.

## Decision

The split-state table is upgraded from relation diagnostic to a
solver-ready relation source on the prime-order fixture: 100% subgroup
coverage, full-rank exponent matrix, exact witnesses, priced end to end in
counted units. The class is engineering (same verified answers, the missing
rank leg now measured) [pcc:unverified]. The small-curve deficiency remains
structural and is recorded as such; closing it needs a different mechanism
(larger subgroup, or relations over a bigger factor-base span), not a
cheaper table.

## Caveats

- Toy tier only; the fixture is p=4093 with n=3967. No deployed-curve,
  single-target-solve, or asymptotic claim; no rho comparison.
- Group-addition units; box construction, root work, hashing, memory and
  witness clones unpriced and shared by all arms; lookups reported
  separately. Elimination cost is derived, labeled.
- Targets are the subgroup itself (known-dlog), which is the relation source
  an IC descent needs; it is not an adversarial or random-target workload.
- Deterministic: repeated runs give byte-identical raw-result.json
  (sha256 9362b1bc...).

## Prior work checked

- `research/prime_pdp_split_table_20261211/` (PR #7887): the split-state
  table, found-set equality, and the no-full-rank rank panel this study
  explains.
- `research/prime_pdp_relation_speedup_20261211/` (PR #7876, merged): DP
  builder, matched rank methodology.
- KB receipt: kb_status revision d47bbc48 (stale, refresh 2026-11-20);
  queries "relation matrix rank factor base descent index calculus prime
  field full rank" and "subgroup relations known discrete log exponent
  vectors independent echelon mod n PDP batch" returned generic hits only
  (source:d32ae1b8 hardness graph, source:91b6bbe9 README, idea cards); no
  prior subgroup-targeted PDP relation-rank study found. A miss is not proof
  of absence.

## Reproduction

```
cd research/prime_pdp_rank_relations_20261212/native
cargo test --release   # 15/15
cargo run --release    # writes runs/raw-result.json; all hard checks pass
```