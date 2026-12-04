# A fixed m8 coordinate filter has a finite row-supply ceiling

Date: 2026-12-04 UTC. This is a posthoc correction to the finite M61
projection in the [source-frozen coordinate-filter study](../m61_dickson_m8_coordinate_filter_20261204/REPORT.md).
The earlier p8191/B32 census and 18-partition result remain intact. This
audit makes no `PCC-*`, complete ECDLP, `Õ(B²)` extractor or matched-rho
speed claim. All new mathematical and model statements here are
`[pcc:unverified]`.

![A signed eight-row has only 70 directed four-subsets](figures/saturation.png)

[SVG](figures/saturation.svg) · [native Rust visual source](visual/src/main.rs) ·
[protocol](PROTOCOL.md) · [scratch custody](scratch/SCRATCH-UNCERTIFIED.md)

## The correction

Let `T_K={P∈E(F_p):D_K(x(P))=0}` and fix one residual `R`. Each signed
eight-column relation `P₁+⋯+P₈=R` has exactly `C(8,4)=70` directed choices
of its first four leaves. A chunk partition selects at most one of these
choices. Therefore repeating partitions can only reveal rows for which
**at least one** of the 70 four-sums is in `T_K`; it cannot keep creating
fresh filter chances for an already fixed row. This finite combinatorial
ceiling holds for any curve and any fixed `T_K`, independently of the
uniform-sum model. Its size is not known exactly on M61.

For the selected E40/M61 base, `L=2031` lifted x-columns and
`N=#E(F_p)=2305843009662956113`. The uniform signed eight-sum model gives
`λ₈=256·C(L,8)/N≈786274.8614` unfiltered rows per residual. If four-sums
behave uniformly and rational lifts give `|T_K|≈K`, the union bound gives

`E[distinct eligible rows] ≤ λ₈·min(1,70K/N)`.

The expectation is a **heuristic model bound**, not a deterministic M61
bound: the special Dickson base might bias four-sums toward or away from
`T_K`. Independence between a row's 70 four-sums is not required for the
union bound, but uniformity of their marginal distribution is assumed.

| Dyadic K | Model eligible-row upper bound | Expected first retained sums per balanced partition | Model filtered relations per partition |
| ---: | ---: | ---: | ---: |
| `2⁴³` | `209.958` | `254,048` | `0.00730848` |
| `2⁴⁶` | `1,679.664` | `2,032,380` | `0.05846781` |
| `2⁴⁷` | `3,359.329` | `4,064,760` | `0.11693562` |

At `K=2⁴³`, the prior per-partition mean times 277,897 partitions is an
**occurrence count**, not 2,031 distinct rows for fixed `R,T_K`. Even an
unbounded partition schedule cannot be *modeled* as achieving rank 2,031
from a pool whose expected eligible size is at most about 210. The
necessary model threshold is `K≥85,087,786,952,579`; since `4K` must
divide `p+1=2⁶¹` for this dyadic torus root set, the next eligible power
of two is `2⁴⁷`. This only clears a supply necessary condition before
deduplication, base coverage and rank. About 4.06 million retained first
sums at `K=2⁴⁷` already require roughly 130 MB at 32 bytes each per
partition, before indexing. Explicit middle joining still visits
132,931,863,168 pairs per balanced partition at either K.

Known-log residual shifts or independent filter sets can reset the
fixed-`R,T_K` ceiling. Under the same model, at least ten idealized
`K=2⁴³` residual/filter pools would be needed even to bring the sum of
their *upper bounds* past 2,031 rows; overlap, rank, setup and query work
can only worsen that requirement. This is a possible supply repair, not a
fast extractor. The complete cold algorithm still needs coordinate-input
relation discovery including failures, witness recovery, sparse rank and
solve, target descent, and verification within `Õ(B²)` total. The current
explicit search remains `Θ(B⁴)`.

## Reproducibility status and toy diagnostic

The committed [protocol](PROTOCOL.md) pins the complete p8191/B32 m8
census, six Dickson degrees `K=64…2048`, all 70 directed subsets per row,
the earlier 18 deterministic partitions, a native producer, and an
independent native verifier with a mutation refusal. Producer source and
protocol were frozen in `feb0f944dd`; a formal scientific call was **not
launched**. The required `scripts/checkpoint.sh push` and `gate` both
exited 1 before that call: there was no AWS profile or checkpoint upload
token in this runtime. The exact refusal text, local scratch pre-call
manifest, sources and raw output are preserved in [scratch/](scratch/).
No benchmark record or admitted performance result is inferred from the
blocked formal run.

An earlier one-call **`[SCRATCH-UNCERTIFIED]`** native diagnostic used the
same pinned census and local 10-second/512-MiB caps. It reported the
following exploratory counts; these are not substituted for the blocked
source-frozen run or its independent verifier:

| Toy K | Rational filter points | 70-subset incidences | Distinct eligible rows of 1,385 | Distinct rows in 18 fixed partitions |
| ---: | ---: | ---: | ---: | ---: |
| 64 | 60 | 771 | 593 | 2 |
| 128 | 126 | 1,461 | 901 | 4 |
| 256 | 260 | 3,063 | 1,245 | 13 |
| 512 | 548 | 6,506 | 1,378 | 25 |
| 1,024 | 992 | 11,797 | 1,385 | 34 |
| 2,048 | 2,060 | 25,147 | 1,385 | 54 |

The K512 scratch line suggests seven census rows cannot pass **any**
four-subset test for that fixed filter; the qualified earlier 18-partition
study selected 25 rows with rank 18/18. The exact 70-subset toy result
requires the frozen independent replay after checkpoint transport is
restored. It is not evidence of an M61 relation yield or complexity law.

## Next discriminating work

Restore checkpoint transport, run the frozen native producer and copied
independent verifier once under the pinned caps, reject a one-field
mutation, and publish raw custody and a closed benchmark record. Then test
an **implicit coordinate-input incidence extractor** that emits enough
independent witnesses without enumerating the `Θ(B⁴)` joins, accounting
for the larger K or varied residual/filter pools. The exact toy census
can check emitted row IDs, rank, coverage and held-out descent. The
70-subset correction does not prove such an extractor impossible.

Sources: the [complete m8 census](../m61_dickson_m8_census_20261204/REPORT.md),
the [coordinate-filter study](../m61_dickson_m8_coordinate_filter_20261204/REPORT.md),
and [Wagner 2002](https://www.di.ens.fr/~fouque/ens-rennes/gbp.pdf) for the
composable-bucket condition. The repository research KB was unavailable
in this runtime; no novelty or literature-absence claim is made.
