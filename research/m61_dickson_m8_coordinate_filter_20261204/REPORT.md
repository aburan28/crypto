# A Dickson coordinate filter finds toy relations, with explicit quartic discovery cost

Date: 2026-12-04 UTC. This is a source-frozen control on
`E/F_8191: y²=x³−3x+40`, using the 18 lifted columns of `D_32` and the
target-independent filter `D_512(x(S))=0`. The [protocol](PROTOCOL.md)
fixed 18 partitions, a residual and a held-out coordinate target. One native
Rust panel completed with an [independent verifier](verifier/src/main.rs)
and a one-field mutation refusal. The exact row supply and descent are
`[pcc:unverified]` under the repository claim policy: this study makes no
`PCC-*`, `Õ(B²)` extractor, complete ECDLP or matched-rho speedup claim.

![Four-list filter and its explicit middle-join cost](figures/coordinate-filter.png)

[SVG](figures/coordinate-filter.svg) · [Rust visual source](visual/src/main.rs) ·
[visual receipt](visual/visual_receipt.json) ·
[run report](reports/run-20261204T0511Z/RUN.md)

## Exact finite result

The independently checked [panel](evidence/run-20261204T0511Z/panel_summary.json)
reports `verified_complete` and `custody_valid=true` at frozen source HEAD
`4d583cb6e38f7c3d7c0a1fa195bc9a6450d8c801`. The producer receipt
SHA-256 begins `a97f6511…`; the independent verifier stdout SHA-256 begins
`a7210665…`. Their full hashes are pinned in the linked panel summary;
the [run report](reports/run-20261204T0511Z/RUN.md) displays prefixes.
The frozen complete [m8 census](../m61_dickson_m8_census_20261204/REPORT.md)
is the truth oracle, with original JSON SHA-256 beginning `8aaa84d1…`
and the full digest in the [frozen protocol](PROTOCOL.md) and
[build manifest](evidence/run-20261204T0511Z/custody/build_manifest.json).

| Quantity | Exact observation |
|---|---:|
| Curve order; subgroup order; projection cofactor | `8024; 59; 136` |
| `D_512` x-roots; rational filter points | `512; 548` |
| Fixed partitions; signed pair-list sizes each | `18; (24,24,16,16)` |
| Explicit middle joins, first plus second | `14,976 = 10,368 + 4,608` |
| First / translated-second filter hits | `750 / 319` |
| Sign-blind orientation proxy candidates | `1,448` (first joins) |
| Unfiltered / filtered relation occurrences | `335 / 26` |
| Distinct filtered rows; rank; base coverage | `25; 18/18 over F_59; 18/18` |
| Distinct section `u` values among selected rows | `25` |
| Held-out `Q=(2823,3685)` query joins / witnesses at first seed | `256 / 2` |
| Recovered target scalar | `21 mod 59`, with `[21]G=Q` checked |

The producer enumerated signed pair sums for the four list pairs
`(0,2),(1,3),(4,5),(6,7)` in each fixed eight-chunk partition. Its
complete first and second joins used `24²=576` and `16²=256` point-pair
tests per partition. It retained first four-leaf sums `S₁` in the fixed
set `T={P:D_512(x(P))=0}` and checked `R−S₂∈T` for second four-leaf sums.
The translated condition is essential: applying the same nonadditive
coordinate test separately to `S₁` and `S₂` would lose another filter
density conditional on `S₁+S₂=R`.

Every partition's **exact signed row-ID set**, including four empty
partitions, matched the corresponding subset of the committed 1,385-row
census. The independent verifier rebuilt all pair lists and middle joins
with separate affine arithmetic, checked all emitted point sums, and
recomputed rank and coverage. Section `u` occupancy was looked up from the
hash-pinned census row-to-section map; no new section interpolation was
performed in this control. One row appeared in two partitions, so 26
partition occurrences yielded 25 distinct rows. The selected 25 `u`
values were distinct; this small observation does not imply concentration
or a larger-field batching mechanism.

Using only these 25 rows, the Rust producer solved all 18 projected base
logs modulo 59. The independent verifier solved them again and checked
`[lᵢ]G=[136]Pᵢ` for each base point. The held-out query supplied
`Q=(2823,3685)` by coordinates; the cached first lists and first target
partition used 256 second-join tests, including unsuccessful candidates,
and found two eight-leaf witnesses. A witness gave
`d=136⁻¹ Σ εᵢlᵢ=21 (mod 59)`, verified by `[d]G=Q`. The planted
scalar `[257]G` appears only in post-recovery validation. This is one
held-out target, not an all-scalar coordinate-input gate.

The copied mode-0555 independent verifier passed its pre-call self-check.
After the original receipt passed, the runner changed one sign field in a
**copy** of an emitted aggregate row ID. The unchanged copied verifier
rejected it with exit code 1 and identified the missing and extra row IDs.
The original receipt and its hash were preserved. A separate launcher-only
attempt failed before any child call because the evidence parent directory
was absent; its benchmark record is closed as invalid and is not counted as
a scientific run. The [run report](reports/run-20261204T0511Z/RUN.md)
records both calls and custody boundaries.

## Charged discovery and query work

The `14,976` middle-join count is **not** the producer's entire work. The
source also constructs `18·80=1,440` signed pair-list entries, computes
`R−S₂` for each of 4,608 second joins, and evaluates the sign-blind
`T(A+B) or T(A−B)` proxy after failed first predicates. Short-circuiting
caused `10,368−750=9,618` additional `A−B` point additions. Thus the
main enumerating loops alone invoke at least `30,642` point additions
before the separate target query; the query adds 256 second sums and 256
translations. These counts exclude the complete-census comparison,
replayed witnesses, `D_512` field squarings, inversions inside point
addition, root/lift scan, rank elimination and base-log/target point checks.
The source does not instrument a complete field-operation ledger.

The toy reference stores all 576 unfiltered first joins per partition to
compare its unfiltered row set with the truth census. Dropping this audit
map can reduce retained middle-list memory, but it does **not** eliminate
the explicit `n²=Θ(B⁴)` discovery time. The 18 first filtered lists were
cached for the target query; caching many partitions at M61 must be charged
or replaced by a charged rebuild. The observed producer call took
18.596 ms wall, 16.767 ms user CPU and 6,692 KiB peak RSS; the independent
verifier took 26.018 ms wall, 23.965 ms user CPU and 7,684 KiB peak RSS
under 10 s / 512 MiB caps. These are one small-host diagnostic calls, not
matched-rho measurements or a phase-isolated target benchmark.

## The algebraic lead and where it stops

For fixed first-list point `A` with `u=x(A)`, variable pair-list abscissa
`X=x(B)` and `t=x(A+B)`, the degree-two summation polynomial is

`S₃(u,X,t)=(u−X)²t²−2[(u+X)(uX−3)+80]t+(uX+3)²−160(u+X)`.

The coordinate predicate has a compact circuit because
`D_{2k}(z)=D_k(z)²−2`. But the natural sign-blind eliminant
`Res_t(D_K(t),S₃(u,X,t))` has degree at most `2K` in `X`; expanding a
dense version can carry `Θ(K)` coefficients per `A`, and straightforward
construction and multipoint intersection across `n` first-list entries
costs `Õ(nK)`. The observed `1,448` sign-blind proxy candidates versus
`750` true signed first hits show why an x-only candidate still needs an
oriented witness check. The proxy computed `T(A+B) or T(A−B)` using actual
point additions; **no resultant was constructed or timed**.

At M61 with `B=4096`, `L=2031`, and eight balanced chunks, the four
pair-list sizes would be
`(258064,258064,258064,257048)`. The dyadic torus permits `K=2⁴³`
because `4K` divides `p+1`. For group order
`N=2305843009662956113=7·329406144237565159`, the explicit method would
perform **132,931,863,168 middle joins per partition** before filtering.
The diagnostic unfiltered first map alone would hold about `6.66·10¹⁰`
entries, over 2 TB at 32 bytes each before indexing. The compact filter
would avoid materializing `K` roots, but it does not find passing middle
pairs faster than the `Θ(B⁴)` enumeration in this implementation.

Under a *uniform-sum and rational-lift model* with `|T|≈K`, one balanced
partition retains about 254,048 first and 253,047 translated-second
middle sums, has about 1,916 unfiltered relations, and only
`n₁n₂n₃n₄K/N²≈0.00730848` filtered relations. Even granting an
unimplemented fast extractor, dividing 2,031 by this per-partition mean
gives roughly 277,897 **relation occurrences** before rank loss or
deduplication. That quotient cannot be treated as 2,031 distinct rows for
the fixed residual and fixed filter in this control: every signed eight-row
has at most `C(8,4)=70` directed first-four subsets, regardless of how many
chunk partitions are retried. Under the same uniform-sum model with
`|T|≈K`, the expected number of distinct rows eligible under *any* such
partition is bounded by `λ₈·min(1,70K/N)`, where
`λ₈=256·C(2031,8)/N≈786274.8614`. At `K=2⁴³`, this is about 209.958,
below the 2,031 columns.
This is a model-based supply ceiling, not a deterministic impossibility or
an extractor lower bound. Independently varied known-log residuals or filter
sets can reset the ceiling, but their setup, repeat work and rank must be
charged. The [follow-up saturation audit](../m61_dickson_m8_filter_saturation_20261204/PROTOCOL.md)
records the exact 70-subset test design and the pre-run checkpoint status.

For one fixed residual, the next dyadic `K` whose model union bound reaches
2,031 is `2⁴⁷`; it raises the expected first retained list from about
254,048 to 4,064,760 entries per partition and still gives only about
0.11694 relations per partition before duplicate and rank loss. The
earlier estimate of roughly 410 independent partitions for a 95% target
hit is likewise only a first-occurrence model; coordinate target shifts or
fresh filters must be charged if used to obtain independence. Caching first
retained lists for 277,897 `K=2⁴³` partitions would require about 2.3 TB
at 32 bytes per entry, or else a
charged rebuild. These are **model-based finite-parameter estimates**, not
M61 measurements or guarantees. The cold cost also needs factor-base
construction, curve-order/projection checks, sparse linear algebra,
rank retries, failed target queries and final verification.

Every homomorphism from the odd-order M61 group to a dyadic group is
trivial, so the Dickson root-set test is not a composable Wagner bucket.
Assigning a scalar representative to a general point would already require
its discrete logarithm. The precise remaining obligation is a
coordinate-input **implicit batch** that finds the passing structured
pair-list pairs and emits enough independent witnesses in `Õ(B²)` total,
including misses, setup, memory, rank and target descent. The failure of
this explicit implementation is not a universal lower bound against such
a batch algorithm.

Sources: the [m8 truth census](../m61_dickson_m8_census_20261204/REPORT.md),
[Semaev 2004](https://eprint.iacr.org/2004/031.pdf) for summation
polynomials, and [Wagner 2002](https://www.di.ens.fr/~fouque/ens-rennes/gbp.pdf)
for the generalized birthday join. The source review supports this
specific comparison, not a literature-absence or novelty claim.
