# Shared split-graph extraction is exact but generic

Status: complete producer-side component experiment; no independent PCC
replication and no end-to-end ECDLP claim. `[pcc:unverified]`

![One public signed-base scan supplies both the four secant branches and the dense roots at identical discovery cost](figures/shared-extraction.png)

## Finding

The missing shared extractor works. One triangular pass recovered the exact
root set of every one of the 14,040 regenerated dense and secant systems,
including the complete F127 degree-5 population containing all 26 systems
whose original recursive extractor hit its assignment cap. Every extracted
root zeroed every corresponding polynomial, and a separately implemented
group law replayed every relation. `[pcc:unverified]`

It is not a split-graph advantage. The pass is ordinary public two-sum lookup:
for each signed base point `P`, compute the line through `P` and `-R`, derive
the third point, and query the same public factor-base index. The same-base
dense arm uses exactly the same pass. All 27 field/degree/base cells therefore
have identical setup and discovery tuples when each arm is charged in full.
The preregistered special-advantage gate fails. `[pcc:unverified]`

This closes the proposed extraction compensation mechanism, not sparse FGLM
in general and not prime-field index calculus.

## Exact mechanism

For target `R=(r,s)` and signed base point `P=(x,y)`, the extractor computes

```text
x != r:  m = (y+s)/(x-r)
P = R:   skip the finite system; the other summand is O
P = -R:  m = (3r^2+A)/(2(-s))
z = m^2-x-r
w = m(z-r)-s
```

A public index hit for `(z,w)` gives the dense root `(x,z)` and classifies the
unique secant branch/root `(epsilon,eta,x,z,m)`. No producer pair references,
saved F4 bases, coordinate cube, target pair table, planted index or secret
scalar entered discovery. `expected_roots` was read only after extraction for
set comparison. The implementation and frozen decision rule are in
[src/lib.rs](src/lib.rs) and [PROTOCOL.md](PROTOCOL.md).

## Correctness census

| Check | Observed |
| --- | ---: |
| Regenerated field/degree cells | 9/9 |
| Dense plus four-sign systems | 14,040 |
| Exact producer root-set matches | 14,040/14,040 |
| Ordered signed relations replayed | 6,768 |
| Double relations | 432 |
| Identity inverse pairs | 432 |
| Root-set mismatches | 0 |
| Nonzero polynomial replays | 0 |
| Independent group replay failures | 0 |
| Dropped/extra/wrong-branch mutations rejected | 3/3 |
| New SAT / CAS calls | 0 / 0 |

Every arm also passed the independent finite-group identities: for signed base
size `K`, the all-target finite relation total was `K^2-K`, with `K` doubles,
`K` target-point identity skips, `K` negative-target tangent cases and `K`
inverse pairs at the identity. The two clean release builds had identical
binary SHA-256, and both canonical result and manifest files were byte equal.
`[pcc:unverified]`

## Counted discovery

The table shows the degree-5 candidate base, the preregistered held boundary.
The “secant/dense” column compares complete charged discovery tuples, not wall
time. Field operations retain separate units.

| Field | Targets | Signed `K` | point scans | lookups / inversions | adds | muls | secant/dense discovery | saved-basis F4 pair ratio | saved-basis F4 row ratio |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| F83 | 78 | 20 | 1,560 | 1,540 / 1,540 | 9,280 | 18,540 | exact equality | 3.085 | 3.086 |
| F101 | 96 | 20 | 1,920 | 1,900 / 1,900 | 11,440 | 24,760 | exact equality | 3.018 | 3.020 |
| F127 | 138 | 20 | 2,760 | 2,740 / 2,740 | 16,480 | 41,160 | exact equality | 2.919 | 2.924 |

Across all candidate and two-control arms, discovery charged 44,928 public
point scans, 44,496 index lookups and inversions, 267,840 field additions and
608,112 field multiplications. The exact structural alternatives were 179,712
four-branch rescan candidates and 15,342,664,896 coordinate-cube candidates;
neither alternative was executed. `[pcc:unverified]`

The F4 ratios are separately frozen proxy counts from the prior panel's
[compact summary](../prime_factor_base_degree_20261031/parallel_20261031/results-summary.json),
not field operations and not added to the extraction counts. The original
F127/d5 v1 row remains censored; its ratio above uses the separately versioned
saved-basis replay while preserving the original 12 candidate-secant caps.

## What survives

Two real positives remain.

1. The split-graph presentation still has the previously established lower
   handled degree.
2. Once roots are already known, candidate secant polynomial replay uses fewer
   multiplications than dense replay on this panel (for example, 14,788 versus
   48,520 at F127/d5). This is verification after discovery, not a cheaper
   relation locator.

Neither changes the oracle result. With direct public lookup, both
presentations collapse to the same `O(K)` target scan and polynomial solving is
unnecessary. If polynomial solving is retained instead, the frozen secant F4
pair/row proxies are about 2.71--3.09 times dense across the complete cells.
There is therefore no measured extraction gain available to compensate for
the prior branch-summed loss. `[pcc:unverified]`

## Decision and boundaries

- H1, exact shared extraction: supported on all frozen cells.
- H2, a split-graph-specific extraction primitive at most 0.90 of dense:
  rejected; every charged setup/discovery primitive is equal.
- H0, generic public two-sum lookup: supported on this finite panel.
- Component disposition:
  `EXACT_GENERIC_TWO_SUM_PASS_NO_SPECIAL_DISCOVERY_ADVANTAGE`.

This is not a lower bound. It does not test a genuinely different
multiplication-matrix algorithm, higher-arity decomposition, relation rank,
linear algebra, scalar recovery or a cold one-target comparison with rho. The
26 original cap IDs cannot be individually labelled without the unavailable
raw archive, but the deterministic full F127/d5 population containing them is
included. The result has producer standing only. `[pcc:unverified]`

The next ranked discriminator is GAG presentation planning on these same
systems. It must include presentation search, construction, misses, lifting,
witness recovery and exact semantic equivalence; a smaller matrix alone does
not advance the prime-field route.

## Evidence and sources

- Canonical result: [artifacts/producer/result.json](artifacts/producer/result.json),
  SHA-256 `99cf6e6a8fc47f16640cdb192cda9bd42f58eb99ea442b40f5b797ec1ab02692`.
- Custody manifest: [artifacts/producer/manifest.json](artifacts/producer/manifest.json).
- Commands, environment and all input hashes: [RUN-RECEIPT.md](RUN-RECEIPT.md).
- Prior exact theorem and review:
  [SECANT_GRAPH.md](../prime_factor_base_degree_20261031/SECANT_GRAPH.md) and
  [MATHEMATICS.md](../prime_factor_base_degree_20261031/parallel_20261031/review/MATHEMATICS.md).
- Prior F4 result and retained caps:
  [RESULTS.md](../prime_factor_base_degree_20261031/parallel_20261031/RESULTS.md).
- Primary chord/tangent source: MIT 18.783,
  [Lecture 2](https://math.mit.edu/classes/18.783/2023/LectureNotes2.pdf).
- Prime-field factor-base framework: Petit--Kosters--Messeng,
  [PKC 2016](https://people.maths.ox.ac.uk/petit/files/16PKC_primeECDLP.pdf).

The local research-KB executable and Conductor were unavailable. The pinned
December KB source IDs, current repository evidence and connected private
research ledger were checked before protocol freeze; no novelty claim is made.

