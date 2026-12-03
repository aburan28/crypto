---
title: "P-192: scaled quartic relations and complete transfer replay"
date: "2026-11-28"
geometry: margin=0.7in
fontsize: 10pt
---

The frozen 10,000-candidate run completed and met its functional acceptance
gate. It constructed **428 non-reference principal relations** on the retained
plane quartic, checked every one in the actual quartic Jacobian, transported
every row through the actual degree-six map, and checked all 428 P-192 sums in
a separate GMP/OpenSSL implementation. Both implementations compute sparse
rank **428** and left nullity **zero**. [pcc:unverified]

The result is useful but negative for discrete-log recovery: every row owns
four singleton projected columns, the 9,977-column transported factor base has
column-rank deficiency 9,549, and sparse elimination has no dependency to feed
to a recovery step. This is a completed relation-transfer experiment, not a
completed P-192 attack or a speedup. [pcc:unverified]

## Acceptance result

| Frozen obligation | Recorded result |
|---|---:|
| Vertical candidates | 10,000 (`x=0,...,9999`) |
| Quartic rational points / projected columns | 9,978 / 9,977 |
| Fully split fibres / non-reference relations | 429 / **428** |
| Target-Jacobian zero checks | **428 / 428** |
| Separate candidate factorizations / image checks | 10,000 / 9,978 |
| Separate P-192 row checks | **428 / 428** |
| Producer / checker sparse rank | **428 / 428** |
| Left nullity / dependency products | **0 / 0** |
| Singleton columns / rows owning one | 1,712 / **428** |
| Producer / applicable checker controls | 1 / 4, all reject |

The relation yield is 4.28% per candidate (4.29% fully split including the
reference) and 4.289% per collected rational point. The rows are 100%
independent as rows, but they cover only 428 dimensions of a 9,977-column
matrix. “Independent” therefore does not mean “sufficient.”

## Actual quartic relations

For each candidate, the producer freshly factors the degree-four restriction
`C(x,Y)`. Every rational simple point joins the factor base. If all four roots
are rational and distinct, their sum is a hyperplane section `H_x`. The first
split fibre is the fixed reference `H_ref`; each later fibre gives

$$H_x-H_{\rm ref}=\operatorname{div}
  \left((X-x)/(X-x_{\rm ref})\right).$$

The producer does not accept this formal identity alone. It encodes
`H_x+2H_ref` as an actual degree-12 Khuri--Makdisi representative and requires
equality to the Jacobian identity `3H_ref`. All 428 calls return zero. The
complete raw factor base, split supports, mapped images and sparse rows are
emitted by `scaled_relation.cpp`; `run-relations.sh` binds their inputs,
binaries and output by SHA-256.

The separate checker recomputes `gcd(C(x,Y),Y^p-Y)` for every one of the
10,000 restrictions, reconstructs the complete rational root products and
checks that the producer omitted neither a point nor a split fibre. It shares
JSON only with the producer's path.

## Transfer to P-192

Every quartic factor-base point is evaluated by the retained rational
degree-six map `f:C->E`, including its local chart. The run encountered one
local-chart point and one image at infinity. Every finite image passes the
P-192 equation and order-`r` subgroup check, then is signed canonically and
deduplicated. Applying `B=f_*` to `H_x-H_ref` is the sparse signed sum of those
images; all 428 sums are the identity.

The checker independently evaluates all 9,978 images with separate finite
field/series code and OpenSSL's named `prime192v1` group. It reconstructs the
deduplication, all coefficients, subgroup tests, elliptic sums, column
frequencies, rank and nullity. Changed coefficient, curve point, mapped point
and `[6]` companion controls reject. A dependency mutation is inapplicable
because the measured dependency set is empty.

Sparse elimination never materializes a dense 428-by-9,977 matrix. Its maximum
intermediate row support is eight; it takes 0.006056 seconds in the producer.
Every new fibre contributes four columns of frequency one, accounting for all
1,712 singleton columns. Consequently every row pivots and no left-kernel
witness exists.

## Independent composition and exceptional representations

Fresh committed-source replays complete the map side:

- `composition_verification_20261126` checks generic quartic incidence,
  separability, the exact weighted differential trace multiplier three and
  the actual degree bound. It reports `deg(BF)<=5184` and
  `deg(BF-[6])<=6084<p`, giving
  `B F=[6]` on the retained smooth models under the stated standard Jacobian
  hypotheses. Five mutations reject.
- `composition_verification_20261126/check-references.sh` matches all three
  source-infinity special fibres and binds the software reference subtraction;
  three mutations reject.
- `correspondence_audit_20261124` reconstructs five nonidentity forward tensor
  bindings, five transpose traces and six full norms for
  `O,G,-G,2G,Q,-2G`. The old-shift exceptional `-2G` representation is in that
  panel. All norms equal `[6]P`; five mutations reject.
- `km_pushforward_20261126` passes twelve callable `B` cases: infinity
  multiplicities zero through three, two nonzero infinity representations,
  `F(G)`, its double, a special RR-dimension-two class, repeated reference
  supports and the retained triple pole. The standalone evaluator and the
  one-key class-only facade agree; the off-ambient canary has its required
  exit 1.

These are separate native arithmetic replays but not independently signed
PCC verdicts. [pcc:unverified]

## Measured cost

The accepted relation run uses one allowed CPU and a 1 GiB per-process cap.
Its elapsed costs are non-nested unless described otherwise.

| New relation stage | Wall (s) | Peak RSS (KiB) |
|---|---:|---:|
| Producer build | 19.132 | 429,960 |
| Separate-checker build | 5.249 | 239,460 |
| Producer: all collection, KM, transfer and sparse LA | 331.425 | 23,044 |
| Separate checker | 31.696 | 41,948 |
| **Relation subtotal** | **387.501** | — |

The producer's nested stage clocks are: input/field 1.623 s; 10,000 candidate
collection 49.820 s; KM setup 0.251 s; 428 Jacobian checks 189.603 s; all map
images, subgroup checks and deduplication 89.933 s; row construction and
elliptic sums 0.062 s; sparse elimination 0.006 s; producer control 0.001 s.

| Fresh map replay | Wall (s) | Peak RSS (KiB) |
|---|---:|---:|
| Correspondence panel | 115.718 | 317,952 |
| Global actual composition | 212.254 | 325,348 |
| Infinity/reference specialization | 11.487 | 313,460 |
| Twelve-case KM extraction/verification | 197.665 | 445,208 |
| Standalone KM pushforward evaluation | 30.388 | 315,636 |
| One-key class-only facade | 10.586 | 22,080 |
| **Map subtotal** | **578.098** | — |

The relation subtotal plus the memory-accounted fresh map subtotal is
**965.599 seconds**. The complete accepted v4 one-command orchestration before
the added memory replay was independently 998.001 seconds: 387.501 seconds for
relation build/run/check and 610.068 seconds across the six legacy map
wrappers, plus subsecond orchestration overhead. This is a local functional
diagnostic, not an isolated performance benchmark.

The retained upstream construction replay is separately 1,072.613 seconds on
one CPU and rebuilds five artifacts byte-for-byte. Adding it to the final
memory-accounted 965.599-second path gives **2,038.212 seconds**. This sum still
excludes the historical generation of the
initial torsion basis, module records and selected kernel, which remain given,
unpriced inputs. It also excludes recovery because recovery was not reached.

## Native comparison and boundary

For the prime subgroup order

```
r = 6277101735386680763835789423176059013767194773182842284081,
```

the ideal negation-aware Pollard-rho expectation is

$$\sqrt{\pi r/4}=7.0214\cdot10^{28}\approx 2^{95.82575}$$

group operations. That is a model, not a measured wall-clock baseline. The
quartic run does not reach a closed relation matrix or scalar recovery, so no
ratio against rho is meaningful. The experiment supplies no P-192 speedup,
complexity-exponent or complete-attack claim.

## Reproduction and evidence standing

Run from this directory:

```
bash run-all.sh evidence/replay-YYYYMMDD
```

The command rebuilds both new binaries, executes the fixed 10,000-candidate
run, performs the independent check and replays all map suites. Each new worker
records command, exit, wall/user/system seconds and maximum RSS; every source,
input, binary and output boundary is hashed. `RESULTS.json` records the accepted
hashes and exits. The first launch failed before arithmetic because GNU `time`
was absent; a repository-owned `wait4` wrapper replaced it. Two later guarded
development attempts found and fixed pivot-move accounting and signed-JSON
comparison bugs. Neither was accepted as a complete run. The final run and
separate memory replay exit zero.

The repository research KB and Conductor were unavailable. The cited factor
base method follows Diem 2012, DOI <https://doi.org/10.5802/jtnb.815>; the
large-prime graph context is Gaudry--Thériault--Thomé 2004,
<https://members.loria.fr/PGaudry/publis/DoubleLargePrime.pdf>. No novelty or
signed independent-verification claim is made. [pcc:unverified]
