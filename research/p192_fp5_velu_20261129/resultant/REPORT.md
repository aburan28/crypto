---
title: "Native short-Weierstrass resultant jets: source qualification"
date: "2026-11-30"
geometry: margin=18mm
fontsize: 10pt
---

**The native FLINT implementation passes the current small-curve controls.**
It evaluates four Taylor coefficients of the kernel polynomial with the
standard baby-step/giant-step resultant construction and recovers the
normalized full signed point. P-192 qualification and timings have not yet
been run. This report records the source-freeze stage. [pcc:unverified]

![Implemented path and pending comparison.](resultant-flow.png)

## Toy evidence and development failures

The F7 degree-three, F71 degree-19 and F71^2 degree-29 cases compare all
11, 56 and 56 finite rational source points respectively against direct
GMP Vélu. Four-coefficient jet equality holds at 14, 142 and 142 base or
extension abscissas, plus all 2, 18 and 28 nonzero kernel points. Targets
agree; infinity and wrong-kernel/composite-degree controls pass. The
degree-29 generator is non-rational. `development/toys-attempt4.json`
contains the native counts and outputs. The same jets and signed outputs
also pass the degree-one FLINT context used for the base-field control.
These are correctness counts,
not performance measurements or independent author/host replication.

The first build failed due to missing explicit FLINT integer headers.
After that correction, the first toy run failed because its zero x
coordinate was represented by an untrimmed coefficient vector. The
canonical fixture fixed this; both failures and subsequent successful
logs are retained. External-header warnings were isolated with system
include paths, and the PARI/FLINT `ulong` macro boundary was made explicit.

## Method and costs to test

The candidate uses 9 giant-step, 8 baby-step and 11 residual abscissas at
degree 311. A reciprocal jet reconstructs the leading coefficients and
target directly from the generator. Query work includes polynomial
products/remainders, truncated-jet products, normalization, source/target
checks and full signed output encoding. Dense polynomial allocations and
library overhead remain charged. A scalar multiplication constructs each
of the 28 stored kernel multiples; full kernel enumeration is reference
qualification only, not candidate construction.

The prospective matrix has eight families, three workloads, two arms and
nine paired rounds: 432 measured batches after 48 warmups. It includes
FLINT resultant/Fp5, FLINT Horner/Fp5, FLINT Horner/Fp, GMP rational, PARI,
and three affine-addition references. See `PROTOCOL.md` for exact boundaries,
setup stages, source hashes, controls and finite stopping conditions.

The existing external matrix (#5785) remains the latest measured result;
its dashboards, progress graphs and benchmark copies are unchanged because
this source stage contains no new performance data. A resultant speedup
is neither assumed nor established by these toy checks. The next step is
the frozen P-192 qualification followed by the prescribed matrix.

## Source and dependency receipts

The reviewed primary algorithm is Sage's `FastEllipticPolynomial`, commit
`82c3b42bdf65b8a3a00dff3d978aa1d8e44ecc51`, implementing the existing
Bernstein--De Feo--Leroux--Smith construction. Its Python was read only.
The full-point normalization uses this repository's existing polynomial
evaluator formula. The obsolete SQISign native source is x-only Fp2
Montgomery, so it is not a direct full-point P-192 comparator. An upstream
FLINT-source archive download failed HTTP 502. Research KB was unavailable;
these primary sources, hashes and URLs are in `DEPENDENCIES.json`.

FLINT comes from official Debian amd64 packages version 3.1.3-2, checked
against published SHA-256 values and extracted locally. Its header reports
3.1.0; the output preserves both identifiers rather than hiding the
discrepancy. The build is native C++17, GMP/PARI/OpenSSL references are
unchanged, and Python performs no research arithmetic or driver work.

The source curve is P-192 (`EC1P192Cp192h20829656e5e9`) with the previously
qualified degree-311 map over Fp[Z]/(Z^5-Z-8). This stage changes evaluation,
not the map, subgroup or target. The existing exact certificate continues
to define the map; new-source compatibility is pending its frozen replay.
No new scalar extraction, walk collision law, cadence optimum, hardware
advantage or degree-scaling result is claimed.
