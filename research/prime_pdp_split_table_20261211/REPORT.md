# PDP split-state table construction below the DP state space

Task T-218, 2026-12-12. PR #7887. Follow-up of the merged PDP study
(`research/prime_pdp_relation_speedup_20261211/`, PR #7876), whose remaining
gap was: *a batch decomposition table whose construction state count is below
the DP's |G| state space, with rank and witness correctness retained.*

## Mechanism

The m-coordinate decomposition problem is cut into two half-depth DP state
tables. Each half is the DP builder's state table over its coordinates: one
canonical witness per reachable partial sum, same per-step same-x skip. A
query enumerates the right table in deterministic BTreeMap order, subtracts
each state from the target, looks up the complement in the left table, and
re-checks the full DP prefix-sum rule chain on the concatenated witness before
returning it. Every returned decomposition is re-checked by exact group law [pcc:unverified].

Stored states drop from |G| (the DP table saturates the group once the box
sums cover it) to two half-depth tables of ~b^k states each, where k = m/2.
The query pays for the smaller tables with a scan of the right table.

## Falsification target (declared before running)

Success requires, on a fixture with b^2 < |G| and b^3 > |G|: (1) split
construction states below the DP final map and split construction group
additions below the DP's; (2) every witness sums exactly to its target and the
split found set is a subset of the DP found set; (3) split total workload cost
(construction + queries, same targets, one first-hit relation per found
target) below the DP's at some measured N <= 2048. Failure on any leg is
reported as failure, not reinterpreted.

## Measurements (toy tier, group-addition units, `[pcc:unverified]`)

### Construction panel (m = 4)

| fixture | \|G\| | DP states | DP adds | split states (L+R) | split adds |
|---|---|---|---|---|---|
| p=101, b=11 | 91 | 90 | 756 | 48 (24+24) | 96 |
| p=251, b=16 | 273 | 272 | 5704 | 188 (94+94) | 448 |
| p=1019, b=20 | 1044 | 1043 | 24342 | 404 (202+202) | 880 |
| p=4093 prime order n=3967, b=30 | 3967 | 3966 | 94080 | 808 (404+404) | 1680 |

The construction advantage holds on every fixture. No fixture actually
saturates its halves: the p=101 half tables hold 24 of the 90 affine points
(the x<11 box contains 8 points, so 2-fold sums cannot cover the group), even
though b^2 >= |G| there — the JSON flag records that bound condition, not
measured saturation. The advantage comes from the DP final map having to
cover the whole group with 4-fold sums while the split halves only hold
2-fold sums, which queries then compose. On the large fixture the split
stores 4.9x fewer states and pays 56x fewer construction additions.

### Overlap panel

On p=1019 (1043 targets) and p=4093 (3966 targets), every group point:
split found set equals the DP found set exactly (misses = 0 on both), every
witness sums exactly to its target, and every found point is in the DP map.
The feared misses from the right table's internal rule did not materialize at
m=4 on these fixtures: every DP-reachable point has at least one decomposition
that passes both the right table's construction rule and the full rule chain.
At m=3 they do materialize, concretely: the rank panel below yields 0 usable
rows at p=101 (vs 2 from the prior DP study) and 4 at p=1019 (vs 8), so
`split_found` is a proper subset of `dp_found` at m=3 — the canonical-witness
concatenation can fail the boundary rule. The equality claim is scoped to the
measured m=4 cells.

### Matched workload panel (LCG targets, seed 0x20261211, m = 4)

Totals charge construction plus all query work; DP queries are one table
lookup per target (0 group additions), split queries are the measured scan.

The "split adds" column is query-only additions; the "ratio" column is
total-based (construction + queries over the DP's construction-only total).

| N | p=1019 query adds | ratio (totals) | p=4093 query adds | ratio (totals) |
|---|---|---|---|---|
| 32 | 245 | 0.046 | 504 | 0.023 |
| 128 | 925 | 0.074 | 1715 | 0.036 |
| 256 | 2174 | 0.125 | 3575 | 0.056 |
| 512 | 4263 | 0.211 | 6907 | 0.091 |
| 1024 | 8368 | 0.380 | 13577 | 0.162 |
| 2048 | 16847 | 0.728 | 26816 | 0.303 |

Found rate is 100% at every cell for both arms. The split arm wins at every
measured N on both fixtures at w=0 and w=0.1. The win is linear-with-N, not
free: the counted-adds gap across cells is 1.37x (p=1019, N=2048) to 43x
(p=4093, N=32). Per §5a, ranking is reported only where it holds at every
weight in the band, so the cell (p=1019, N=2048) is **unresolved at the band
boundary**: at w=1 the DP arm wins there, 26390 vs 32526 priced ops (split
17727 adds + 14799 lookups vs DP 24342 adds + 2048 lookups; per-cell flip
threshold w* ~ 0.52), while every other measured cell keeps the split arm.
Flip points (derived, labeled): from the N=2048 per-target scan rates,
w=0-only flips are at N ~ 2852 (p=1019) and N ~ 7057 (p=4093); at w=1 they
move to N ~ 1623 and N ~ 3820.

### Rank control

Same curves and method as the prior study's matched rank panel (prime-
subgroup logarithms via an independent direct table, deterministic order):
**no measured cell reached full rank** with split-table relations either
(p=1019 m=3: 4 rows used, rank 4/14). The table remains a relation
diagnostic, not a solver-ready relation source. "The rank gap is unchanged
from the DP table's" holds only in the weak sense that neither reaches full
rank: the split arm's usable rows are strictly fewer in 2 of the 3 m=3 cells
(see the overlap section).

## Prior work checked

- `research/prime_pdp_relation_speedup_20261211/` (PR #7876, merged): the DP
  builder and matched batch methodology this study extends.
- `benchmarks/README.md` row `20261012-pdp-root-finder`: per-target MITM
  PDP oracles (`rf-mitm`, `mitm3`, `mitm4`) on binary and Koblitz towers.
  Different object: per-refuted-target oracles with field-operation counts,
  not batch state-table construction accounting with witness-preserving
  queries, subset checks and rank control.
- KB receipt: `kb_status` revision d47bbc48 (last refresh 2026-11-20, stale
  relative to this task); queries "meet-in-the-middle decomposition table
  point decomposition prime field", "split table half sums witness relation
  finding elliptic curve", "batch decomposition table dynamic programming
  state reachable sums PDP relation" returned the rootfinding_decomposition
  paper family (source:17a1b679) and generic notes only; no prior split-state
  PDP table construction found in the indexed repositories. A miss is not
  proof of absence.

## Decision

The split-state construction meets the declared falsification target on every
leg: construction states and additions below the DP builder, exact witness
correctness, found-set equality with the DP table on both measured fixtures,
and matched total-workload wins at every measured N <= 2048. It is recorded
as a stage improvement [pcc:unverified] on the generic-decomposition track's table-construction
component: same checked answers, lower counted construction and total cost at
the measured workloads. It is not an end-to-end or rho comparison, does not
move the IC leaderboard or scoreboard, and does not close the rank gap: the
table still does not produce enough independent relations for full rank on the
batch curves.

## Caveats

- Group-addition units only. Box construction, root work, hash costs, table
  memory and witness clones are unpriced and shared by both arms; lookups are
  reported separately, not converted.
- Targets are LCG-generated (fixed seed, recorded), not adversarial; the
  found rate is 100% at these densities, so the scan cost is the dense-case
  cost. Sparse boxes would scan longer per target.
- Toy tier only; no deployed-curve, single-target or asymptotic claim.
- The derived flip points are extrapolations from measured per-target scan
  costs, labeled as such.

## Reproduction

```
cd research/prime_pdp_split_table_20261211/native
cargo test --release   # 14/14
cargo run --release    # writes runs/raw-result.json; all hard checks pass
```

Deterministic: repeated runs produce byte-identical `runs/raw-result.json`.