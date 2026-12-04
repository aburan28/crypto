# Batched norm inversions toward the original80-bit crossing

The required result remains an actual ordinary-curve isogeny crossing with
prime End-conductor ratio of at least80bits, explicit quotient/non-kernel
images and matched endpoint ECDLP measurements. This component changes native
construction work; smaller controls do not discharge that requirement.
The completed40-bit pair and its32-target L0 endpoint panel remain retained
in results PR5863. [pcc:unverified]

Use Montgomery's established batch inversion in the commutative residue ring
Fp[X]/h. Prefix products, one inverse and a backward pass cost3(n-1) modular
multiplications for n unit denominators. Polynomial remainders/recovery cost
and extra prefix/jet storage are included in execution, not treated as free.
If the product inverse fails, fall back to the original individual checks:
a nonconstant GCD means a kernel collision; an unexplained inverse failure
remains an error. No quotient-ring field assumption is made.

Sources: [Bernstein et al., OpenSSLNTRU, section2.2](https://www.usenix.org/system/files/sec22-bernstein.pdf),
existing Rust batch_to_affine/negation_strong code, the exact installed FLINT2.9
primitives and [FLINT's batch-inversion documentation](https://flintlib.org/doc/algorithms/arithmetic/batch-inversion.html).
The latter is3.7-dev and flags LLM-generated material; published paper,
source inspection and independent arithmetic checks provide separate controls.
KB unavailable: scripts/research-kb status exits127 (no executable).

Protocol before any run: owner-authorized Git checkpoint and exact hashes of
new source/binary, unchanged primitive library, frozen qualifier, retained
reference, input and independent PARI data. Fresh raw directory per attempt;
finite caps; no heavy overlap. Both norm strategies must pass the frozen
18-complete/470-PARI-point/8-rejection qualifier. The26-bit degree33555419
control uses all33 published signed points, scale2, max-window/block4096,
projective batch64 and300seconds/12GiB. Compare all mathematical fields to the
prior PARI-checked result and assert successful batch inverse1 versus34
individual inverses,99 prefix/recovery modular products,34 reductions and
zero fallback/GCD checks. Report actual counters if geometry changes.

Then retry the exact original80-bit prime/202-bit field/33-signed-point input,
scale1, max-window500000000000, block64, batch64,60seconds/12GiB, after requiring
the already-passed independent source check. Retain any timeout/progress and
all failures. Runtime/count observations remain L0 diagnostics; no wall speed
or complete-cost claim follows. Further construction/field panels require
separately declared inputs/bounds and do not replace the original target.

Both strategy qualifiers pass18/470/8 with fresh PARI point checks. In14 batch
output fixtures a nonunit-product fallback is actually exercised. The complete
33-point26-bit control reproduces all prior independently checked mathematical
fields for both modes: individual34 inverses; batch1 inverse plus99 products
and34 reductions, no fallback/GCD checks in this particular full control.
[Source-linked control report](../reports/run-20261130T0607Z/REPORT.md) and
[PDF](../reports/run-20261130T0607Z/report.pdf) retain one fixed-order process
observation per mode (8.207/6.597s), L0 unadmitted. No34x whole-constructor
speedup follows from inverse counts; added work is explicit. Whole raw control
archive passes extracted hashes/exact repack. control.sha256 pins both full
outputs/comparisons and the successful control before original80 retry.
[pcc:unverified]

Original80-a on the qualified batch build reaches the exact60second limit,
exit124, no quotient/result file or nonkernel image output. The last record is
norm-batch-start at i0,j23680 with elapsed_ns59944193832. This is partial
kernel processing, not a completed80-bit crossing. The complete original80-a
raw archive, its hashes and extraction/exact-repack receipt are retained;
no retry/seed selection or budget increase occurred. [pcc:unverified]
