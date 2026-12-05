---
title: "P-192 quartic transfer: complete fixed-base line closure"
date: "2026-11-29"
geometry: margin=0.7in
fontsize: 10pt
---

The complete declared line family adds **no relation** to the accepted P-192
quartic transfer. Two implementations enumerated all **49,770,220**
nonvertical point pairs and found zero repeated exact slopes, then checked the
tangent at every one of the **9,978** factor-base points. None of those 9,978
tangent restrictions has its complete degree-four divisor supported in the
fixed base. The combined transported matrix therefore remains 428 rows of
rank 428, with left nullity zero and no recovery input. [pcc:unverified]

This closes a meaningful bounded family, but it is negative evidence for a
P-192 attack. It does not weaken the earlier successful functional result:
the retained run generated 428 actual quartic relations, checked all 428 with
Khuri--Makdisi arithmetic, transported them through the retained degree-six
map, and independently checked all 428 P-192 sums. The continuation confirms
that simply closing those 9,978 points under all line sections cannot supply
the missing rank or dependency.

## Result against the frozen gates

| Obligation | Result |
|---|---:|
| Accepted factor-base points / projected columns | 9,978 / 9,977 |
| Recovered complete vertical sections | 429 / 429 |
| Exact nonvertical pairs | 49,770,220 |
| Repeated full-field slopes | **0** |
| Tangents checked | 9,978 / 9,978 |
| New fixed-base closed sections | **0** |
| New actual KM calls | 0 (no candidate relation) |
| Separate OpenSSL row checks | 428 / 428 retained rows |
| Combined rows / rank | 428 / **428** |
| Rank gain / left nullity | **0 / 0** |
| Producer / checker controls | 7 / 7, all reject |
| Recovery | not reached |

The primary positive gate was combined rank greater than 428. It was not met.
The accepted negative gate was a complete, independently agreeing null family;
that gate was met. No row difference or duplicate was counted as research
yield. A duplicate-row dependency exists only inside the declared corruption
control and is excluded from the matrix.

## Why the enumeration is complete for lines

For each point, the producer computes the exact field slope to every later
point with a different x-coordinate. A nonvertical line containing at least
three distinct base points is found at its least-indexed point because two
later points have the same slope. Slopes are stored as all three 64-bit limbs
of the canonical 192-bit residue; no truncated or probabilistic hash decides
equality. The observed repeated-slope count is zero.

A degree-four line section not covered by that scan must have fewer than three
distinct support points, hence a repeated intersection. On the retained smooth
quartic that line is tangent at a support point. The run constructs the unique
tangent at every base point, including vertical tangents. Each candidate line
is restricted to the actual quartic, divided by every supported linear factor
with its full multiplicity, and accepted only when the residual is constant
and the multiplied product equals the original restriction. This covers
bitangents `(2,2)`, flexes `(3,1)`, and hyperflexes `(4)` as well as ordinary
tangencies. No tangent candidate closes over the base.

Vertical coordinate groups are checked separately. All 429 simple complete
vertical sections agree exactly with the accepted input. A repeated vertical
section would also enter through its tangent, so it is not omitted.

The checker independently repeats this geometry from the quartic coefficients
and agrees on every count. It shares typed JSON, not the producer's field,
polynomial, line, sparse-elimination, or group implementation.

## Transfer and Jacobian checks

There is no new accepted section, so the new-KM obligation is vacuous and the
run honestly records **0**, not 9,978, actual KM calls. The executable contains
the live path: any accepted section is encoded with a disjoint auxiliary
hyperplane section, supports multiplicities through four in either smooth
local chart, and must equal the KM identity before transport. That path was not
triggered by this result.

The 428 retained vertical relations are not re-labelled as new. Their accepted
input hash binds the prior 428/428 actual KM checks. The independent checker
reconstructs all 428 sparse rows from point projections and the fixed reference
fibre, and checks every sum with OpenSSL's named `prime192v1` group. It then
recomputes combined rank 428 and left nullity zero. The earlier fresh map suite
also remains charged: the global actual-map proof of `B F=[6]`, the
`O,G,-G,2G,Q,-2G` correspondence panel, and all twelve callable exceptional KM
representations are not silently replaced by this closure scan.

## Yield, independence, and interpretation

The incremental yield is zero closed relations from 49,770,220 secant pairs
plus 9,978 tangents. The total retained relation yield remains 428, and those
428 rows remain mutually independent. They span only 428 dimensions of 9,977
projected columns; independence is therefore insufficiency, not progress
toward a square relation system.

This result rules out one tempting continuation: reusing line sections on the
same point pool. Further progress requires a materially different family—such
as base expansion, nonlinear sections, or a partial/large-prime construction—
with its own complete cost and recovery obligations. The earlier 652-point
study already exhausted its specified line, conic, norm, residual-graph, and
ramification domains, so those are not presented as new evidence here.

## Measured cost

The accepted continuation ran on one pinned CPU with a 1 GiB virtual-memory
cap per worker.

| Continuation component | Wall (s) | Peak RSS (KiB) |
|---|---:|---:|
| Producer build | 17.824 | 454,856 |
| Checker build | 6.321 | 291,912 |
| Producer | 52.735 | 45,024 |
| Independent checker | 24.193 | 46,332 |
| **Continuation total** | **101.072** | — |

The producer's non-nested internal stages are: input validation 0.228 s;
vertical reconstruction 0.023 s; complete secant enumeration 19.496 s; tangent
enumeration 0.197 s; all restriction checks 32.523 s; KM setup/no-candidate
gate 0.197 s; transfer/baseline setup 0.024 s; sparse elimination 0.002 s; and
controls 0.001 s.

The previously accepted relation and fresh-map path costs 965.599 seconds.
Adding this continuation gives **1,066.671 seconds** through fixed-base line
closure. Adding the retained upstream synthesis receipt of 1,072.613 seconds
gives **2,139.284 seconds**. This still excludes the historical initial
torsion-basis, module, and kernel-generation inputs, exactly as the prior
report discloses. Recovery is not assigned a zero cost; it is not reached.

The native comparison remains the ideal negation-aware Pollard-rho expectation
`sqrt(pi*r/4)`, approximately `2^95.82575` group operations. It is a model, not
a matched measured wall clock. With no dependency or recovery, there is no
speedup or complexity-exponent claim.

## Controls, hashes, and reproduction

Both implementations pass the toy collinear-triple control and reject an
omitted pair, changed curve point, changed tangent, changed support
multiplicity, changed transported coefficient, and changed duplicate-row
dependency coefficient. All strict builds and runs exit zero. The producer
result SHA-256 is
`3074cf390d2c3cbc40e63f6bb33fa0e6327db02f8103c4996aba814a8afa9b6f`;
the checker result SHA-256 is
`83ec11b5cfb9c5f1e7edf4e5a2a0c3b1a20acf8769ebaad65ce15fcc1e96a906`.
`RESULTS.json` binds the prerequisite, sources, binaries, results, resource
receipts, and cumulative ledger.

Follow `README.md` and run `run.sh` with the accepted scale result. The wrapper
refuses any prerequisite except SHA-256
`2d774d5d1e6bfe68122e550daaf23f24d2630d007faaaf52cf520bbf46c74500`,
pins one CPU, caps memory, and hashes every source/input/binary/output boundary.

The factor-base and line-section context follows Diem, *On the discrete
logarithm problem for plane curves* (2012), DOI
<https://doi.org/10.5802/jtnb.815>. The large-prime context is
Gaudry--Thériault--Thomé (2004),
<https://cacr.uwaterloo.ca/techreports/2004/corr2004-29.pdf>. The repository
research KB and Conductor were unavailable, so no novelty claim is made. All
evidence remains producer-unverified and unsigned. [pcc:unverified]
