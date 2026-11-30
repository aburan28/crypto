# P-192 nonlinear conic relations: three promoted columns per rank

## Result

The frozen nonlinear-section run passed its bounded efficiency gate. It found
512 nonsingular conics after 2,869 deterministic five-anchor candidates. Every
complete degree-eight section was zero in the actual Khuri--Makdisi quartic
Jacobian, transported through the retained back map, and independently replayed
as a P-192 zero sum. The 512 rows have rank 512.

The run promoted exactly 1,536 quartic points and 1,536 projected P-192
columns: **three columns per unit of rank gain**. The accepted vertical
expansion used `10111/413 = 24.482` columns per rank, so this changed residual
universe is **8.1606x more column-efficient** on the predeclared finite gate.
This is the requested relation-collection breakthrough at bounded scope. It is
not yet a matrix solve: all 1,536 promoted columns are private, combined
nullity is zero, and no target coefficient is present. [pcc:unverified]

## Frozen construction

The accepted input contains 9,978 affine points on the retained smooth plane
quartic, 9,977 canonical projected P-192 columns and 428 independent rows.
For candidate `a`, the collector takes point indices

```
a + [0, 1997, 3991, 5987, 7981]  (mod 9978).
```

Five generic points determine a conic. The checker and producer independently
normalize its six coefficients, reject singular or duplicate conics, and
parameterize it from the first anchor having nonvertical conic tangent. Bézout
gives eight intersections with the plane quartic. Dividing the degree-eight
restriction by the tangent parameter at the base anchor and the four chord
parameters to the other anchors leaves a cubic. A relation is admitted only
when that cubic has three distinct rational roots and all eight factors
multiply back exactly.

The accepted candidate census is:

| Frozen measure | Result |
|---|---:|
| Raw candidates | 2,869 |
| Nonsplit residual cubics | 2,357 |
| Split residual cubics / admitted relations | 512 / 512 |
| Split yield | 17.8459% |
| Singular, rank-deficient or duplicate conics | 0 |
| Repeated residual cubics | 0 |

The ordered candidate and relation streams have SHA-256
`cbd544d52486e011064b2dd45f6ecd898eef9c5372056150eb67c03f3fd24cee`
and `9dab250beaf22f96de9daa03270dac5244b4f22d1c65067317e21500f68f3637`.

## Actual quartic and transfer checks

For a conic `Q` with complete intersection divisor `D_Q`, every admitted row
checks the principal relation

```
D_Q - 2 H_ref = div(Q / L_ref^2) = 0.
```

The producer forms the actual degree-12 KM representative `D_Q + H_aux`, with
a disjoint accepted vertical fibre `H_aux`, and compares it with `3 H_ref`.
All 512 KM calls returned zero.

The retained typed transfer is

```
F = phi o pi^* : E[r] -> J(C)(F_p)
B = pi_* o phi^vee : J(C)(F_p) -> E(F_p),
B F = [6].
```

Because `r` is prime and `gcd(6,r)=1`, the retained certificate is injective on
the P-192 subgroup. For this run, the producer evaluates every residual point
through the executable rational map `B=f_*`, verifies P-192 incidence and
order-`r` membership, merges projected images only up to elliptic negation,
and checks

```
B(D_Q) - 2 B(H_ref) = O.
```

All 512 transported sums passed. None of the 1,536 residuals used the local
chart or mapped to infinity. The separate checker also re-evaluated all 9,978
old images, including the retained one local and one infinity representation,
and checked the four public `B F=[6]` companions with OpenSSL.

## Independent replay

The checker shares typed JSON, not producer field or polynomial code. Its GMP
implementation independently repeats the five-by-six elimination, conic
normalization and singularity determinant, rational parameterization, complete
candidate schedule, cubic classification, eight-factor product and all point
incidences. Its separate rational-map evaluator and OpenSSL named-curve path
repeat every subgroup and row sum.

| Independent check | Result |
|---|---:|
| Retained point images | 9,978 |
| Candidate reconstructions | 2,869 |
| Conic relation/OpenSSL sums | 512 / 512 |
| Producer KM results bound | 512 |
| Public composition companions | 4 / 4 |
| Corruption controls | 7 / 7 |
| Checker conic / combined rank | 512 / 940 |

The checker is independent for geometry, map evaluation, elliptic arithmetic
and sparse elimination. It binds the 512 producer KM outcomes; it is not a
second KM implementation.

## Yield, independence and remaining matrix gap

| Quantity | Conic expansion | Prior vertical expansion |
|---|---:|---:|
| New relations | 512 | 413 |
| New projected columns | 1,536 | 10,111 |
| Rank gain | 512 | 413 |
| Columns per rank gain | **3.000** | **24.482** |
| Column-efficiency ratio | **8.1606x** | 1.000x |
| Left nullity | 0 | 0 |

There were no old-base hits, repeated residual points or projected-image
collisions. Every promoted column occurs in exactly one conic row. This proves
the rows are independent cheaply, but also explains why they do not yet close:
the matrix grows by three private unknowns per equation. A useful next stage
must reuse these residuals across a second nonlinear family or root them with a
costed large-prime tree; extending the same five-anchor schedule alone cannot
create a dependency on this observed prefix.

## Complete measured cost

The primary continuation includes strict builds, one producer and the separate
checker. The mandatory deterministic replay is shown separately and is also
charged in the replay-qualified total.

| Accepted v2 stage | Wall s | User s | System s | Peak RSS KiB |
|---|---:|---:|---:|---:|
| Producer build | 22.491707106 | 20.863892 | 1.619151 | 459,200 |
| Checker build | 7.045752154 | 6.680023 | 0.352937 | 328,668 |
| Producer | 236.211285907 | 235.793175 | 0.108936 | 53,452 |
| Separate checker | 11.246498810 | 11.081166 | 0.148065 | 57,372 |
| **Primary continuation** | **276.995243977** | **274.418256** | **2.229089** | **459,200 max** |
| Deterministic producer replay | 212.304091736 | 212.029008 | 0.066821 | 53,412 |
| **Replay-qualified v2** | **489.299335713** | **486.447264** | **2.295910** | **459,200 max** |

Within the first producer, candidate construction used 11.127731 seconds,
actual KM checks 199.683000 seconds, map/promotion/P-192 checks 24.737767
seconds, sparse rank 0.014769 seconds and controls 0.042691 seconds. Stage
receipts are separate from deterministic relation JSON.

The retained construction/base/fixed-line path costs 2,139.284 seconds.
Charging it once gives 2,416.279243977 seconds through the primary continuation
or 2,628.583335713 seconds including the deterministic replay. Failed strict
v1 is preserved separately at 462.367658627 wall seconds: all arithmetic
matched, but its mandatory byte gate rejected embedded timing fields. Charging
retained path, v1 and replay-qualified v2 gives a complete strict development
ledger of 3,090.950994340 seconds. An earlier unwrapped development diagnostic
is disclosed in the session log but is not substituted for these resource
receipts.

For context only, the conic primary continuation used 0.5410 wall seconds per
rank gain versus 1.6277 for the earlier vertical continuation, a 3.0087x
functional ratio. The collectors perform different work and these are single
functional observations, not an isolated matched benchmark.

## Reproduction and evidence standing

From the repository root:

```bash
study=research/p192_quartic_conic_expansion_20261129
"$study/run.sh" \
  research/p192_quartic_transfer_scale_20261128/evidence/replay-20261128-v4/relations/result.json \
  "$study/evidence/replay-local"
```

The wrapper pins one CPU, caps each process at 1 GiB, verifies immutable input
and source manifests, performs strict builds, runs producer/checker/replay and
requires exact byte equality. Accepted `result.json` and
`result-replay.json` share SHA-256
`d715ce902e5bba18487610da294f1b98a5e07554e2bfd85ea43ae123c8b4f1bb`;
the checker result is
`536c935946f34553193eae5965ff4356316fb140355ba026b475032d5725b7a4`.

The method follows Diem's plane-section and factor-base-expansion accounting
in *On the discrete logarithm problem for plane curves*, JTNB 24 (2012),
Sections 3.1--3.3, <https://doi.org/10.5802/jtnb.815>. The repository sources
and fallback search scope are frozen in `PROTOCOL.md`. The research-KB service,
lead-atlas helper and preferred EKS runner were unavailable in this runtime.
This report is a bounded measured relation-generation result and remains
`[pcc:unverified]`.
