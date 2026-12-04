# Exact m8 relation supply on an E40 toy, and the missing fast extractor

Date: 2026-12-04 UTC. Scope: `E: y²=x³−3x+40` over `F_8191`,
`D_32(x)=0`, and one fixed nonzero known-log residual. The [preregistered
protocol](PROTOCOL.md) was amended from the sparse `p131071/B32` input
**before** any scientific census; the initial registration remains in Git
history. This is a finite relation census and a conditional algorithmic lead,
with no `PCC-*`, cold ECDLP solver, or speedup claim. All numerical findings
below remain `[pcc:unverified]` despite native independent replay.
The separate [native design probe](design_probe/README.md) reproduces the
pre-run sizing and Wagner counterexamples without invoking the census.

![Exact toy supply, coefficient occupancy, and extraction cost](figures/m8-toy.png)

[SVG source](figures/m8-toy.svg) · [native visual generator](visual/src/main.rs)

## Exact output and controls

The source-frozen [one-run evidence](evidence/p8191_b32_20261204T0422Z_packed/manifest.json)
has source HEAD `a9b92095562cf189bc6d52eea37fed65ceb39b60`. The
native analysis (stored losslessly as
[`analysis.json.gz`](evidence/p8191_b32_20261204T0422Z_packed/packed/analysis.json.gz)) reports
`verified_complete`, `custody_valid=true`, and no censor. The producer receipt
SHA-256 is `8aaa84d1abc6d8082348c9a62902377468d95e01661f1e0560af022b3d214cd1`.
The [run report](reports/run-20261204T0422Z/RUN.md) records the calls,
hashes, caps, and complete phase ledger.
The post-run [Rust evidence packer](evidence_pack/README.md) stored all 19
nonbinary raw files under their original SHA-256 values and excluded the
copied verifier executable while pinning its hash. Its archive manifest
SHA-256 is `23c2515ceed934d732c9247d24ed8c17d3a2f0fd11ecae7ab05d8628af4e0d5c`;
the independent [archive audit](evidence/archive_audit_p8191_b32.json)
(SHA-256 `f4ed50b2c2e578355893efd1022f2bf10c98fc2ccb2fa4c9ffdbf290a1cdeec7`)
passed decompression of all 19 nonbinary files against pinned original
hashes and rechecked the census metadata. The local original raw directory
was not changed or rerun. The qualifier executable bytes are omitted from
Git; its frozen hash and source remain pinned.

| Quantity | Exact observation |
|---|---:|
| Field, Dickson degree, group order | `p=8191`, `B=32`, `#E=8024=136·59` |
| Dickson roots / lifted x-columns | `32 / 18` |
| Residual supplied by coordinates | `R=G=(2228,404)`, log `1` used only in validation |
| Signed distinct eight-tuples | `11,202,048` |
| Uniform-sum model `λ₈=T₈/#E` | `1,396.0678` |
| Exact relations / column coverage / rank over `F_59` | `1,385 / 18 of 18 / 18` |
| Signed four-sum entries / complement lookups | `48,960 / 48,960` |
| Raw matches / overlap rejects / disjoint matches | `297,521 / 200,571 / 96,950` |
| Section `u` distinct values / largest bin | `1,275 / 4` |

Each accepted row has eight distinct sorted `(column,sign)` labels. The
producer's explicit 4+4 search counted `96,950=70·1,385` disjoint ordered
partitions, the required multiplicity for every unique row. The independent
[verifier](verifier/src/main.rs) directly scanned all `x∈F_8191` for roots,
used Jacobian point arithmetic, rebuilt the signed four-sum table and sorted
row set, replayed all 1,385 point sums, checked rank 18, and checked all 1,385
projected logarithm equations. It reproduced the normalized section and
octic divisibility for each row. The group projection multiplies a relation
by `h=136`, so its right-hand side is `h mod 59=18`, not `1`.

For each row, the nine points consisting of eight signed leaves and `−R`
determine a section of `L(9O)`:

`F(x,y)=A₄(x)+y(x³+u x²+v x+w)`.

The leading `yx³` coefficient cannot vanish for nine distinct zeros: a
nonzero function in `L(8O)` has a zero divisor of degree at most eight. The
producer and verifier independently computed the nine point equations and
checked that `[f(x)(x³+ux²+vx+w)²−A₄(x)²]/(x−x_R)` is a monic octic with
the eight leaf x values as roots and divides `D_32(x)`.

The observed 1,385 rows are 11.07 below the uniform-sum mean, about 0.30
times `√λ₈`; this is a descriptive comparison, not a distribution test.
The `u` occupancy bins have multiplicity `1/2/3/4` at
`1,171/99/4/1` values. They contain exactly 117 colliding row pairs;
independent uniform `u` values would have expectation
`C(1385,2)/8191=117.0089`. This close agreement is limited to one toy
residual and one coefficient. Shared columns and curve geometry may induce
dependence, and the test says nothing decisive about joint coefficients or
compressed algebraic batching.
Exactly `6,916` of the `8,191` possible `u` values have no row in this
one-residual toy census. The uniform model gives only
`λ₈/p≈0.1704` rows for a prescribed `u` here and about
`786,275/(2⁶¹−1)≈3.41·10⁻¹³` at M61/B4096. Thus a single fixed `u`
slice has no modeled multi-output supply; a successful section-slicing
method would need a demonstrated concentration mechanism or a charged
search across many slices. This is a model-based obstruction, not a proof
that every algebraic coefficient filter fails.

The original frozen verifier compared the full `u_histogram` with the rows
but did not compare the receipt's redundant `u_distinct` and `u_max_bin`
fields; a post-run one-field mutation of either field was accepted. It also
did not compare the receipt's `roots` array, `partition_multiplicity` field,
or `four_table_payload_bytes` metadata, although it independently rebuilt
the roots and relation table for the core check. The separate
[post-run Rust audit](postrun_audit/README.md) checked these fields on the
immutable original receipt, rejected one-field derived-metadata mutations,
and wrote a [passing audit receipt](evidence/p8191_b32_20261204T0422Z_packed/raw/postrun_audit.json)
(SHA-256 `66130e80dd09e87d9402d5531d9eb9708d1bba45ed1fb2ef835f87768232ab8b`).
This audit is **not** the pre-call qualifier and does not alter the frozen
source or rerun the census. It does not independently instrument operation
counts or replace the original point/section verifier.

## Charged reference cost

The explicit signed four-table has `16·C(L,4)` entries when all ordinates
are nonzero: `48,960` here. Its payload is `1,566,720` bytes. The producer's
in-process RSS snapshot was 10,468 KiB; the wrapper's final child peak below
is the authoritative measured RSS. The producer counted 7,314,834 `F_8191`
multiplications in total, **including** powers used to compute inverses,
and 256,120 group-add calls. Its main phases were 3,964,800 field
multiplications for table generation, 1,583,139 for complement search and
row replay, 1,546,047 for section recovery, and 212,897 for the full curve
order census. Rank over `F_59` charged another 176,598 field
multiplications. The wrapper measured 0.1009 s / 11,364 KiB for the producer
call and 0.0611 s / 9,892 KiB for independent verifier replay; these are
small-host diagnostics, not a matched-rho comparison.

For `L≈B/2` at M61/B4096, the same explicit reference table would have
`16·C(2031,4)=11,310,054,559,440` entries and a 32-byte payload of
361,921,745,902,080 bytes (about 362 TB), before indexing overhead. Thus
the reference method is `Θ(L⁴)=Θ(B⁴)` in setup and per-target complement
lookups. Its toy success does not supply the required cold `Õ(B²)` m8
extractor. The producer's operation counters are not independently
instrumented; the verifier validates relation mathematics and core counts.

## Conditional four-list route and precise obstruction

Partition the signed base into eight disjoint chunks and form four lists of
pair sums, each with `n=Θ(B²)` elliptic points and a two-leaf witness. A
Wagner-style join would need a cheaply computed homomorphism
`φ:E(F_p)→H` with `M=|H|≈n`: bucket `A+B` with `φ(A+B)=0` and `C+D`
with `φ(C+D)=φ(R)`, then match full sums. Under uniform-list heuristics,
both retained lists have `n²/M=Θ(B²)` entries, and the expected number of
target relations is

`(n²/M)²/(N/M) = n⁴/(MN) = Θ(B)` when `N≈p≈B⁵`.

Generating four pair lists and the two joins would take `Õ(B²)` if this
composable bucket existed. That arithmetic is the conditional new path;
it includes the cost of list construction and uses each pair's leaf witness.
If it returned `Ω(B)` independent constant-weight rows, selecting and
solving a sparse `B×B` system by black-box linear algebra would also cost
`Õ(B²)` field operations. For a previously unseen subgroup target `Q=[d]G`
given only by coordinates, the same join would have to find
`Σ εᵢPᵢ=Q` with its own `Õ(B²)` miss-inclusive cost. With
`lᵢ=log_G([h]Pᵢ)` from the relation system and `h=7` at M61, that witness
would give `d=h⁻¹ Σ εᵢlᵢ (mod r)`, followed by `[d]G=Q` verification.
Known curve order, factor-base construction, rank retries, witness recovery,
and the complete target query all belong in the cold cost. Neither the
rank-success guarantee nor the target-guided join is supplied by the toy
census. Wagner's original
four-list tree explicitly relies on an efficiently computable quotient; his
generic-group discussion warns that a generic fast k-sum algorithm would
yield fast DLP [Wagner 2002](https://www.di.ens.fr/~fouque/ens-rennes/gbp.pdf).

The E40 M61 group has order `N=7r`, with prime
`r=329406144237565159`. For `B²=16,777,216`, every homomorphism from
this odd-order group to a 2-power group is trivial. Even a different
size-`Θ(B²)` quotient has image of order at most seven unless it contains
the large prime `r`. A scalar representative modulo `B²` is not a
homomorphism: `(r−1)+1=0 (mod r)` but `r mod B²=1,864,935`. It also
presupposes discrete logs for general points. Coordinate low bits fail
directly: on E40/F8191, `(0,2791)+(1,1857)=(4109,1627)`, and the x
coordinates modulo 64 give `0+1≠13`. The native scratch source for this
counterexample has SHA-256
`8cf0fdd47519596b97c49127daa8c072213edda2976c1727d293ff889102eda9`.
The committed [design probe](design_probe/src/main.rs) reproduces both
counterexamples; its source SHA-256 is
`96a41ca92afb36d9fc69701fb14404a5868d69d54212dfef794c73762729d44d`.

Without a composable bucket, **explicit** pair-of-pair enumeration visits
`n²=Θ(B⁴)` sums before a coordinate hash can be tested. This is not a
universal lower bound: an implicit algebraic filter on the structured
Dickson pair lists remains a concrete open possibility. At finite M61,
one balanced eight-way partition has approximately `n=(2·254)²` signed
pair choices per list, about 1.9k unfiltered relations, and only about
0.007 retained relations under a hypothetical `M≈n` bucket. The global
eight-row model has `λ₈≈786,275` across all column choices. A practical
Wagner route would need many partitions or overlapping lists with exact
deduplication and rank accounting even if the bucket obstruction were
resolved.

## Next discriminating obligation

Construct an **implicit coordinate-input filter** for two pair-sum lists
that emits `Ω(B)` independent signed eight-leaf witnesses for a fixed
residual in `Õ(B²)` **total**, including failed searches and witness
recovery, without using any precomputed scalar logs. Test it against this
exact toy census as a truth oracle: rows, distinctness, coverage, rank,
and section `u` distribution must agree on emitted witnesses. Then run an
arbitrary previously unseen target by coordinates, charge all reusable
setup to that single target, solve the sparse base-log system and verify
the recovered scalar. A rank-full toy table is evidence of supply, not of
that extractor or descent.

Sources checked: this repository's
[m4 y-chart](../m61_dickson_y_matrix_20261204/REPORT.md),
[root-spectrum study](../m61_root_spectrum_20261203/REPORT.md),
[six-sum grid](../m61_five_sum_grid_20261129/REPORT.md),
[Semaev 2004](https://eprint.iacr.org/2004/031.pdf),
[Petit–Kosters–Messeng 2016](https://www.iacr.org/archive/pkc2016/96140156/96140156.pdf),
and [Wagner 2002](https://www.di.ens.fr/~fouque/ens-rennes/gbp.pdf).
The repository research KB was unavailable in this sparse runtime; no
literature-absence or novelty conclusion follows.
