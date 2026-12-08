# Prospective native resultant benchmark, 2026-11-30

Owner requirement: continue until the available local degree-311 evaluator
benchmarks are exhausted. This stage implements the remaining native
short-Weierstrass baby-step/giant-step resultant route. Tracking PRs #5787
and #5789 follow the completed external matrix #5785. No claim about an
ECDLP solver, orbit-walk acceleration or a global fastest implementation is
part of this experiment. Round-72 extraction stays separately open.

## Fixed map and construction

Use the exact standard P-192 source, Fp[Z]/(Z^5-Z-8), degree-311 generator,
codomain, and signed fixtures frozen in the preceding study. The runner
checks the three input SHA-256 values before constructing anything.
The source curve UID is EC1P192Cp192h20829656e5e9. Target coefficients are
checked against the existing GMP certificate. All maps are normalized;
there is no Montgomery conversion or post-isomorphism.

For odd prime ell, b=floor(sqrt(ell-1))/2 and c=floor((ell-1)/(4b)).
I={2b(2i+1):0<=i<c}, J={1,3,...,2b-1}, K={4bc+1,...,ell-2} with odd steps.
I+J, I-J and K partition the odd representatives of the nonzero kernel
modulo sign. Degree three uses the empty I/J and residual-only case.
At 311 these sizes are 9, 8 and 11. Only these 28 kernel multiples are
materialized by the candidate constructor, using scalar multiplication;
the reference constructor separately enumerates the entire kernel.

For x_i=x([i]K), the standard short-Weierstrass biquadratic identity is

    F0(X,Y) = (X-Y)^2
    F1(X,Y) = -2(XY+a)(X+Y)-4b_curve
    F2(X,Y) = (XY-a)^2-4b_curve(X+Y).

Let hI(T)=product_i(T-x_i). Form EJ(T,alpha)=product_j
(F0(T,x_j)alpha^2+F1(T,x_j)alpha+F2(T,x_j)). The monic kernel polynomial
D(alpha) is product_k(alpha-x_k) times Res_T(hI,EJ), divided by the
constant Delta=Res_T(hI,product_j F0(T,x_j)). This is the existing
Bernstein--De Feo--Leroux--Smith identity, not a novelty claim.

The implementation uses FLINT dense polynomial multiplication, a balanced
product tree and a fixed hI remainder tree over Fp5, with four truncated
Taylor coefficients in epsilon. Leaf products handle zero factors without
inverting a leaf. The only normalization inverse is the nonzero Delta.
The reciprocal substitution F0+F1*t+F2*t^2 and residual factors 1-x_k*t
gives the top four coefficients of D. It reconstructs the root sum and
target curve without importing D into the candidate constructor. The known
normalized full-point formula then uses D(x+epsilon) mod epsilon^4.
No asymptotic or degree-scaling performance conclusion follows from one
degree; this implementation deliberately retains allocation and generic
polynomial-library overhead.

Primary source reviewed, not executed: Sage `hom_velusqrt.py`, commit
82c3b42bdf65b8a3a00dff3d978aa1d8e44ecc51, SHA-256
8be5a3be65b98c564fd1f0fa6a2b47c67b4653f8d167e2663b1ad0ef9cd55f53,
FastEllipticPolynomial and _choose_IJK. Our full-point normalization instead
uses the already frozen polynomial evaluator formula. New source is
GPL-3.0-or-later. The old GMP and PARI bridge sources remain byte-for-byte
unchanged. The native SQISign x-only Fp2 Montgomery implementation was also
reviewed, but is not a compatible full-point P-192 control. Upstream FLINT
archive download returned HTTP 502; no archive was executed. Research KB
executable unavailable; primary sources were inspected directly.

## Native dependencies

Pinned Debian amd64 packages extracted outside the repository:
libflint-dev and libflint19 3.1.3-2; libmpfr-dev 4.2.2-1. Package URLs and
official SHA-256 values are in DEPENDENCIES.json. Installed headers and
binary, not development-version online documentation, define the API.
The Debian FLINT header reports FLINT_VERSION=3.1.0 despite package version
3.1.3-2; both are reported, with actual linked library hashes. GMP, PARI and
OpenSSL versions/hashes are retained from the prior matrix. No Python or
Sage arithmetic, driver, timer or statistical calculation is used.

## Qualification before measurement

Before freeze: native exhaustive rational-point comparisons for F7 degree
3, F71 degree 19, and a degree-29 non-rational F71^2 kernel. Compare all four
Taylor coefficients at every base abscissa, one full extension line, and
every nonzero kernel point. Check target equality, infinity and rejection
of wrong order, composite degree and the zero kernel. Preserve development
compile failures and the initial noncanonical-zero toy fixture failure.

After source/qualifier/hash publication, the measured process repeats these
controls, then checks the P-192 target, root sum, all 72 quadratic factors
against exact [I-J]K and [I+J]K points, all four Taylor coefficients at the
40 fixtures, 310 kernel points and 32 fixed extension abscissas. The same
index partition and pair factors certify the entire monic D, not only a
finite collection of successful evaluations. All 40 signed full outputs
must agree across five map families, and all three additions must agree.
Negative checks reject off-curve, noncanonical and extension inputs at the
base API; derivative mutation and output negation must be detected by exact
signed-byte comparison. A failure stops measurement and is retained.

## Finite benchmark matrix and query boundary

Eight families, each with identical A/B arms:

| Family | Minimum calls per batch |
|---|---:|
| FLINT resultant in Fp5 | 32 |
| FLINT Horner jets in Fp5 | 128 |
| FLINT Horner jets in Fp (degree-one fq context) | 256 |
| GMP rational / PARI map | 512 / 512 |
| GMP / PARI / OpenSSL affine addition | 4096 / 4096 / 4096 |

Three workloads: one point, the original positive six (indices
0,2,4,6,8,10), and all 40 signed fixtures. A batch uses enough complete
sweeps to reach the minimum. One warmup per arm/workload, then nine paired
rounds: 48 warmups and 432 measured batches. Workload and arm rotations
and reversal are fixed in runner.cpp. There is no tuning after observing
P-192 candidate timings, optional stopping, or unchanged retry to remove
an unfavorable control.

Input parsing and native import are outside timing. Each query checks a
canonical base input, validates the source, evaluates the map/addition,
validates the target and returns 49 canonical signed bytes (all-zero record
for infinity). FLINT points are preimported; its membership guards and map
arithmetic use FLINT, with base extraction and GMP byte export charged.
All arithmetic allocations and encodings are inside timing. The full last
output for every fixture is checked after each batch. The FLINT Horner
controls share the normalized formula and output boundary, isolating
resultant overhead and field representation. Their D import is separate
setup. GMP/PARI retain their original APIs and checks.

Setup records separate reference construction, FLINT context/candidate
construction, reciprocal target reconstruction, D/fixture import and
qualification. Nested stages must not be summed twice. The candidate starts
from the kernel generator; Horner and PARI use a preconstructed D, whose
construction cost appears separately. Kernel discovery is an input cost
not measured here. No setup is free.

Thread CPU uses CLOCK_THREAD_CPUTIME_ID; wall uses steady_clock. Native C++
computes raw values, summaries and paired ratios. Preserve incremental
JSONL after each batch. Admission is per family/workload/clock: median A/B
in [0.90,1.10] and every ratio in [0.75,1.25]. A pairwise comparison also
requires both A/A controls; wall comparisons require the isolation receipt
to show uncontended execution. Ranges are observed min/max, not confidence
intervals. No multiple-comparison significance claim is made.

Run once through benchrec and isolated_bench on CPU 0; single-thread library
environment, 2 GiB address-space limit, 240-second timeout. Freeze the
copied executable, library dependencies, sources, protocol and fixture
hashes; record pre/post manifests, source commit, machine and receipts.
An invalid/timeout run is retained; code fixes require a new freeze/run.
Scientific output and calculations stay native; Python is only the
repository's metadata/isolation/report tooling and presentation renderer.

## Acceptance and remaining scope

Ship all successful, failed and inconclusive observations, native replay
audit with corruption checks, a visual report/PDF and benchmark copies,
canonical dashboard/progress updates, and remote PR verification. Existing
matrix results remain immutable. S3 custody failure is recorded separately
from Git/raw checks; no L2 or independently signed replication is claimed.

Passing this matrix exhausts the currently implemented compatible local
paths. It does not exhaust all possible optimization or libraries, degree
scaling, cold-start distributions, target hardware, or the E4 walk and
Round-72 extractor. Cadence optima require a complete walk objective and
cannot be inferred from isolated map/addition costs alone.
