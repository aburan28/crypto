# Frozen coordinate-filter control on E40/F8191

Date: 2026-12-04 UTC. Draft PR #6756. This is a confirmation of an exploratory
scratch idea, not a blind discovery run. Historical Python scratch was
unqualified under the repository's implementation-language rule; its numbers
are not evidence. The formal attempt uses only the Rust producer, a separately
copied immutable qualifier, a separate Rust verifier, and a Rust capped runner.

## Input and fixed decisions

- Curve: `y²=x³−3x+40` over `F_8191`; group order `8024=136·59`.
- Base: the 18 lifted columns of `D_32`, taken from the committed m8 census.
  Truth rows and section coefficients are used for exact comparison.
- Frozen input: `../m61_dickson_m8_census_20261204/evidence/` then
  `p8191_b32_20261204T0422Z_packed/packed/census.json.gz`, SHA-256
  `30a16f03dc25ea1a4e28b9c28eea9a65263a85b81f41f047886f56aa246693a1`.
  Decompressed JSON SHA-256
  `8aaa84d1abc6d8082348c9a62902377468d95e01661f1e0560af022b3d214cd1`.
- Target-independent filter: `T={S∈E(F_8191):D_512(x(S))=0}`; the identity
  is outside `T`. The second middle sum `S₂` uses the translated condition
  `R−S₂∈T`, so the target relation pays for one filter rather than two.
- Residual `R=(2228,404)`. Held-out query is supplied to the search solely
  as coordinates `Q=(2823,3685)`; its planted scalar `[257]R` appears only
  in a post-recovery validation assertion.
- Exactly 18 deterministic partitions: for seed `s=0..17` and position
  `j=0..17`, put column `(5j+s) mod 18` in chunk `j mod 8`. Pair lists use
  chunk pairs `(0,2),(1,3),(4,5),(6,7)` with both signs. No adaptive seeds.
- The producer **explicitly** tests every point pair from first lists and
  second lists. Each partition has pair-list sizes `(24,24,16,16)` and exactly
  `24²+16²=832` middle join tests. Setup cap: 14,976 join tests. Target
  query cap with retained first lists: 4,608 second-join tests.
- A join test is not a total-work unit. For each partition the producer also
  builds 80 signed pair entries, adds `R−S₂` for all 256 second joins, and
  tests the sign-blind `A−B` diagnostic after each failed first predicate.
  It scans the full 1,385-row truth list, replays emitted point sums, and
  performs rank and projected-log solves. The toy reference keeps all 576
  unfiltered first sums for its exact census check; extrapolating that
  diagnostic map would itself take `Θ(B⁴)` memory. A candidate that drops
  the map still pays `Θ(B⁴)` explicit join time and must supply another
  completeness control.
- Process caps: 10 s wall and 512 MiB address space for producer and
  verifier; one scientific producer call and one original-receipt verifier
  call. Copy the **independent verifier** as the 0555 immutable qualifier,
  pin its hash, and run its `--self-check` before producer; run the producer
  `--self-check` separately. A fresh evidence directory is required.
  Build/pre-call/post-call manifests differ.

## Required controls

The producer and independent verifier both compare exact emitted signed
eight-column row identifiers with the committed complete m8 truth census for
all 18 partitions, including empty partitions. Each candidate replays its
point sum to `R`; the rank of distinct rows is computed over `F_59`, and
coverage and section `u` occupancy are recomputed from the hash-pinned
census row-to-section metadata, without interpolating fresh sections. The
18 projected base
logs are solved from emitted rows and verified by group multiplication. The
held-out query includes every failed partition/query test before its first
witness; its recovered scalar is verified by point multiplication. The
verifier must mutate exactly one sign field in a copy of an emitted receipt
row after the original call, then the copied verifier qualifier must reject
that changed receipt in a separate capped call. Preserve the original
receipt and hashes; if no row exists, mark this control censored. Any cap,
output mismatch, or mutation acceptance
is a reported failure, not a reason to silently rerun.

## Algebraic cost hypothesis and refusal rule

For a fixed first-list point with `u=x(A)`, `X=x(B)` and `t=x(A+B)`, the
degree-two summation polynomial is

`S₃(u,X,t)=(u−X)²t²−2[(u+X)(uX−3)+80]t+(uX+3)²−160(u+X)`.

The sign-blind eliminant `Res_t(D_K(t),S₃(u,X,t))` has degree at most `2K`
in `X`; its roots can include the wrong sign of `B`, so coordinates and
witness labels must be replayed. A dense expanded eliminant can carry
`Θ(K)` coefficients per `A`; with `n=Θ(B²)` first-list entries and
`K≈N/n=Θ(B³)`, that straightforward expansion/multipoint route is
`Õ(nK)=Õ(B⁵)`. Compact Dickson evaluation uses `O(log K)` field work per
actual sum but still requires explicit `n²=Θ(B⁴)` middle sums in this
implementation. No universal lower bound against a future structured
implicit batch extractor is claimed.

The toy `sign_blind_candidates` counter is a **proxy** for the eliminant's
orientation ambiguity: it directly tests `T(A+B) or T(A−B)` with group
arithmetic. No resultant is constructed or timed in this run.

For M61, use `L=2031`, balanced chunk sizes seven 254 and one 253,
`n_i=(258064,258064,258064,257048)`, and `K=2^43` (the torus supports
the roots because `4K | p+1`). The heuristic relation mean for one
partition is `n₁n₂n₃n₄·K/N²`, using `N=#E(F_p)` and the unmeasured
M61 rational-lift density `|T|≈K`. Charge construction of all four pair
lists, *all* first and translated-second join tests including misses,
witness replay, rank and sparse solve, cached first-list memory or rebuild,
  and target descent. The 14,976 setup join tests exclude extra sign-blind
  additions, truth-oracle replay, rank, section lookup and field inversions;
  the run report will account for them separately. A cheap scalar-log bucket
  is forbidden: `#E=7r` has no
dyadic quotient of size `Θ(B²)`, and computing a general scalar
representative is the ECDLP being sought. This control makes no `PCC-*`,
complete ECDLP, or matched-rho speed claim.

Context: the [m8 source and exact census](../m61_dickson_m8_census_20261204/REPORT.md)
is the truth reference. The summation-polynomial candidate follows
[Semaev 2004](https://eprint.iacr.org/2004/031.pdf); the missing additive
bucket is the condition in [Wagner 2002](https://www.di.ens.fr/~fouque/ens-rennes/gbp.pdf).
