# A conditional Boolean incidence path for Dickson m8 relations

Date: 2026-12-04 UTC. **Analytic and unverified.** This study specifies the
missing coordinate-input primitive for an `Õ(p^(2/5))` index-calculus
route on `E40: y²=x³−3x+40` over `p=2⁶¹−1`, and gives exact finite costs
for four candidate dyadic bases. It does not implement that primitive,
solve a new ECDLP, or claim a matched-rho win. The prepared native control
in `producer/` has **not** made a scientific census call: the required S3
checkpoint gate refused in this runtime. No `PCC-*` claim is made.

![Conditional m8 incidence route and finite entry model](figures-incidence.png)

[Editable SVG](figures-incidence.svg) · [Rust visual source](visual/src/main.rs) ·
[unrun native protocol](PROTOCOL.md). The figure is arithmetic and a
conditional flow, not measured performance.

## The missing oracle and coordinate-only construction

For a dyadic Dickson degree K, let
`T_K={P∈E(F_p)\{O}: D_K(x(P))=0}`. Suppose `Report_T(A,B)` accepts two
arbitrary length-n lists of elliptic points by coordinates and reports
**all indexed pairs** `(i,j)` with `A_i+B_j∈T_K`, including signs and
indices, in `Õ(n+h)` setup and time and `Õ(n+h)` or streamed memory
for h reported pairs. It must not
enumerate the K Dickson roots, use point scalar logs, or hide `n²`
preprocessing or failed predicate work. It must also accept a common
target-dependent translation of one input list with the same cost and
memory bound. **No such oracle is known here.** The existing compact
summation-polynomial norm/gcd predicate still costs `Õ(n²)` across
first-list abscissae; the explicit method tests `Θ(n²)` pair sums.

Let L be the number of rational factor-base columns. Form `E2` from all
`±P_i±P_j`, `i<j`, keeping signed labels. Then
`n=4·C(L,2)=2L(L−1)`. One `Report_T(E2,E2)` call produces the signed
four-column sums in T. Canonicalize their labels and retain full points
as F. There are `U=16·C(L,4)` possible signed four-column sets, and each
has six ordered 2+2 representations. For an arbitrary target Q supplied
**only by coordinates**, form lists `C_i=Q−E2_i` and `D_j=−E2_j`, costing
n translations and n negations. `Report_T(C,D)` produces
`G_Q={Q−S_4∈T_K}` with labels. Hash or externally sort F and G_Q by
the **full elliptic point**, intersect them, reject overlapping column
supports, and replay every eight-label sum to Q. This is a complete
coordinate-only witness extractor **conditional on oracle completeness**.
Setting Q to a known-log residual supplies linear relations; setting it
to a held-out coordinate target after a rank-complete relation solve
gives target descent by the same translated oracle. An oracle limited to
unshifted pair lists leaves descent unresolved.

Under a uniform-sum and rational-lift model `|T_K|≈K`, the number of
unique filtered four-label sets is `M≈U K/N`, where `N=#E(F_p)`.
Setup and one target query make two reporter calls, with at least
`2(n+6M)` list-entry and valid-output events before group arithmetic,
deduplication, sorting, failed outputs, rank or a target miss. For an
asymptotic family `L=Θ(B)`, `N=Θ(B⁵)`, `K=Θ(B³)`, both n and M are
`Θ(B²)`. A complete ECDLP attempt needs at least **three** calls:
one F setup, one known-log residual R for relations, and one coordinate
target Q for descent. More residuals or target attempts add calls.
A sparse rank-complete solve could also fit `Õ(B²)` field
work, but no rank guarantee or full cost proof is available. The
incidence oracle is the unsolved step.

The unrestricted `E2×E2` reporter also outputs invalid overlapping
columns. Exactly `6U=16·C(L,2)·C(L−2,2)` ordered cells have four
distinct labels; `n²−6U` do not. At L=2031 this is
**133,879,782,960** invalid cells, with about 8,171,373 modeled
K=2⁴⁷ predicate hits; at L=8275 it is **9,063,433,923,600** cells,
with about 33,764 modeled K=2³³ hits. Actual hits could be biased and
must be charged. An optional exact-disjoint construction uses
four-colorings and only queries signed pairs from colors `(0,1)` against
`(2,3)`. A fixed four-set is rainbow with probability `3/32` per random
coloring; t independent colorings miss it with probability `(29/32)^t`.
All-four-set coverage with error at most δ needs
`t≥[ln C(L,4)+ln(1/δ)]/−ln(29/32)=O(log L)`, or a deterministic
4-perfect hash family. Its setup, t oracle calls, and deduplication
must be paid. Coloring removes invalid outputs; it does not supply the
Boolean oracle.

## M61 supply and finite entry costs

For this curve `N=2305843009662956113=7r`, with prime
`r=329406144237565159`. A fixed known-log residual has uniform-model
unfiltered row mean `λ₈=256·C(L,8)/N`. Each distinct signed eight-row
has at most 70 directed four-subsets; hence its eligibility under a
fixed T is bounded by their union. The **deterministic** 70-subset
ceiling applies to any partition schedule. Only the numerical estimate
`E[eligible distinct rows]≤70λ₈K/N` assumes uniform four-sum marginals
and `|T_K|≈K`. For L=2031, this upper mean is 209.958 at K=2⁴³ and
3,359.329 at K=2⁴⁷. K=2⁴⁷ first clears the *necessary model supply*
screen for L rows; it proves neither distinct yield nor rank. A second
known-log residual may add equations but incurs another translated
oracle call and may repeat rows or fail rank. At K=2⁴³, at least ten
idealized nonoverlapping residual/filter pools are needed even to bring
the sum of upper means above L.

The next table varies dyadic base B **at the fixed M61 field**. The L
values beyond B=4096 are candidate rational-lift counts from an
**unqualified native [scratch receipt](scratch_candidate_lifts/README.md)**
([raw stdout](scratch_candidate_lifts/m61_census.stdout), SHA-256
`62f802a233e6736fd9bd0714a78aa86903d98af7373d0708eb240902e221348c`);
B=4096/L=2031 also appears in the committed m8 study. Given each L,
choose the smallest dyadic K above
`K_min=ceil[L N²/(70·256·C(L,8))]`. The numbers are arithmetic model
estimates, not measured M61 relation counts. `6M` excludes invalid
overlap hits and assumes a reporter capable of emitting valid hits.

| B | Candidate L | K | n signed pairs | Valid raw `6M` hits | One pass `n+6M` | 32-byte pair-list payload |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4,096 | 2,031 | `2⁴⁷` | 8,245,860 | 4,141,865,683 | 4,150,111,543 | 0.264 GB |
| 8,192 | 4,092 | `2⁴⁰` | 33,480,744 | 533,993,051 | 567,473,795 | 1.071 GB |
| 16,384 | 8,275 | `2³³` | 136,934,700 | 69,819,572 | **206,754,272** | **4.382 GB** |
| 32,768 | 16,531 | `2²⁶` | 546,514,860 | 8,690,585 | 555,205,445 | 17.488 GB |

The minimum three-call arithmetic is about 12.450 billion, 1.702
billion, **620.263 million**, and 1.666 billion entry events,
respectively, before the excluded costs and rank failures. These are
not group-step timings or matched-rho comparisons.

The B=16,384 row minimizes this **limited model entry count**, but
requires more than four GB for one minimally encoded pair list, before
indices, hit storage, field arithmetic and rank. Its implicit filter has
K=`2³³≈8.59` billion x-roots: enumerating them is not within the
proposed near-linear budget. The per-pass figure excludes overlap
outputs, any color-family multiplier, memory traffic, linear algebra,
multiple known-log residuals and failed target attempts. It cannot be
equated to Pollard-rho iterations. The existing eight-chunk K=2⁴⁷
alternative has smaller pair lists `(258064,258064,258064,257048)` and
about 4,064,760 retained first sums *per partition*, but incurs many
partitions and the same fixed-filter finite supply ceiling.

## Scoped structural failures and prepared control

For `A=(a,u), B=(b,v)` on E40,
`(a−b)²x(A+B)=(a²−3)b+a(b²−3)+80−2uv`. The right side has a
four-term separable form after the indicated displacement, so the
**raw x(A+B)** matrix has a structured fast matrix-vector product.
This identity does not apply the Boolean Dickson filter. Exploratory
local transformed-matrix probes were not checkpoint admitted and are
not used as evidence in this report.

There is a rigorous scalar-kernel obstruction. Monic `D_K(x(P))−c`
has one pole of order 2K at the elliptic identity. Distinct translates
`D_K(x(A_i+Q))−c` have separate poles at `Q=−A_i`, so are linearly
independent as rational functions. A universal exact scalar separable
representation of this transformed addition kernel therefore needs
rank at least the number of distinct A_i. On rational points the
zero/pole count gives independence for m translates if
`N>(2K+1)m`; at E40/M61 K=2⁴³ this covers m≤131,072, far less than
the global n. This theorem does **not** lower-bound the Boolean zero
set, specialized list rectangles, or output-sensitive reporting.

The full-group Boolean translate matrix has a separate exact support
bound. For any nonempty T in a finite group G of order N, set
`H[a,b]=1_T(a+b)`. Each column has exactly `|T|` nonzeros. If r
columns span all columns, the union of their supports must cover all N
rows, since every row has a nonzero in some translate. Therefore
`rank(H)≥ceil(N/|T|)` over **any** field. For M61, `|T_K|≤2K`, so this
gives at least 131,073 at K=2⁴³ and 134,217,729 at K=2³³. This rules
out a constant-rank *global* Boolean separable kernel; it does not
imply full rank or slow zero reporting on the particular signed-pair
rectangle.

The staged native Rust `producer/` is a deliberately **explicit**
seed-0 target-index baseline: it builds all 256 second joins, then
compares indexed coordinate target queries to direct scans and the
committed census. [The protocol](PROTOCOL.md) pins its source and input
hashes. `cargo check --offline` passed on the byte-identical scratch source;
no scientific producer or independent replay call was made. A formal
call requires a successful S3 checkpoint gate, separate build/pre/post
manifests, an independent verifier and mutation refusal, and a closed
benchmark record. Both `scripts/checkpoint.sh push` and `gate` in the
predecessor saturation lane exited 1 because no AWS profile or upload
token was present.

The next discriminating result is either a concrete translation-stable
Boolean `Report_T` with end-to-end `Õ(n+h)` cost and exact coordinate
witnesses, or a clearly scoped lower bound against a specified
algebraic-batch model. A pointwise-query Bernoulli model needs
`Ω(n²)` tests for `Θ(n)` hits when density is `Θ(1/n)`; that is **only**
an oracle-model barrier, not a lower bound on the actual Dickson matrix.

Prior-art boundary: [Semaev 2004](https://eprint.iacr.org/2004/031.pdf)
introduces summation polynomials but leaves fast bounded-solution finding
conditional. [Diem 2011](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/59B877810708C90F6287972486A5BF0C/S0010437X10005075a.pdf/on-the-discrete-logarithm-problem-in-elliptic-curves.pdf)
analyzes extension-field families, not this fixed prime-field oracle.
[Petit--Kosters--Messeng 2016](https://people.maths.ox.ac.uk/petit/files/16PKC_primeECDLP.pdf)
already proposes low-degree composed-map factor bases and leaves their
polynomial-system cost open. The November 2026
[fast-ecdlp v2 preprint](https://github.com/kaarelkaarelson/fast-ecdlp/blob/main/v2/README.md)
claims a generic coordinate-input decomposition machine with
`p^o(1)` cost for fixed arity and a conditional `p^(2/m+o(1))` index-calculus
reduction; it has no practical M61 evaluator. This report does not
claim a new asymptotic ECDLP bound.
[Wagner 2002](https://www.di.ens.fr/~fouque/ens-rennes/gbp.pdf) uses
composable additive buckets, which the Dickson coordinate predicate
does not supply without the missing incidence primitive.
The [3SUM-indexing lower-bound paper](https://cs.au.dk/~larsen/papers/3SumIndexing.pdf)
states unconditional data-structure lower bounds are far weaker than
quadratic; it supplies no obstruction for this special Dickson filter.
No literature-absence or novelty claim is made.
