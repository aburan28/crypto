# Degree-311 base-field evaluator protocol — 2026-11-29

Continue the owner's local execution instruction and PR #5719's evaluator
study. Tracking PR #5723. Public P-192 fixtures only; no change to Round-72.
Freeze this source, binary hash and protocol in GitHub before the native run.

## Method and prior work

For the already qualified sign-paired kernel roots u_i, construct the monic
polynomial D(X)=product(X-u_i) over Fp5 and require all coefficients in Fp.
Degree D=155, map degree ell=311. Let f=X^3+aX+b, s=sum(u_i), L=D'/D,
S2=L^2-D''/D, S3=L^3-(3/2)L D''/D+(1/2)D'''/D. Evaluate

    R = ell*x - 2*s - 2*f'*L + 4*f*S2
    R' = ell - 2*f''*L + 6*f'*S2 - 8*f*S3
    (x,y) -> (R(x), y*R'(x)).

A four-component Taylor-jet Horner pass computes D, D', D''/2, D'''/6
without factorial division; one Fp inversion supplies every quotient.
Infinity maps to infinity. A valid source point with D(x)=0 maps to infinity.
Noncanonical, off-curve and extension-field inputs are rejected. The existing
trace implementation remains the baseline, including its per-call guards.
The new evaluator performs its source guards with native Fp arithmetic.

This is the standard odd-kernel Vélu–Kohel representation, not a novelty claim.
Primary implementation checked: SageMath `ell_curve_isogeny.py`, odd-kernel
phi and normalized omega construction, commit
`82c3b42bdf65b8a3a00dff3d978aa1d8e44ecc51`:
https://github.com/sagemath/sage/blob/82c3b42bdf65b8a3a00dff3d978aa1d8e44ecc51/src/sage/schemes/elliptic_curves/ell_curve_isogeny.py
Fetched source SHA256:
`7db8a859befdc5561e4d7ef684a8e057c56d9618d608260f915f1b6d68239f10`.
The official Sage isogeny reference was checked for the kernel-polynomial
input convention. Existing direct/paired formulas and prior qualification
are in `REPORT.md` and PR #5686. KB status failed because its executable is
absent; Conductor is absent, with source fallback as documented in
`docs/CONDUCTOR.md`. Source review is not a Sage execution or timing result.

## Required evidence and failure conditions

| Requirement | Fixed evidence |
|---|---|
| Toy correctness | Existing exhaustive F7 degree-11 base-point checks include the polynomial map; degree-13 rational kernel points all map to infinity; exact identities and mutated-y-numerator rejection on both toy maps |
| Exact target equation | Form N=R D^2 and M=N'D-2ND'; check every coefficient of f M^2-N^3-a' N D^4-b' D^6 is zero, retain D/N/M; reject M+1 mutation |
| P-192 complete points | Compare original, paired, trace and polynomial at scalars 1,2,3,5,8,13,17,19,23,31,47,89,127,257 and both signs: 28 outputs; existing six positive fixtures also match their pinned JSON images |
| Map controls | Infinity, eight fixed additive pairs, off-curve, extension and noncanonical input rejection, and mutated full-image rejection |
| Query operation counts | Record base additions/subtractions, multiplications (constant scales included), opaque inversions for every qualification input; require one base inversion and no increment in extension counters per nonzero query |
| Setup | Preserve all prior setup phases, add polynomial construction/descent, exact identity/mutation certification and extended qualification separately; no cold setup sample distribution is claimed |
| Timing | Trace A/B: 4 sweeps each; polynomial A/B: 128 sweeps each; Rust Fp affine: 1024; OpenSSL projective A/B: 4096; OpenSSL affine encoding: 1024. Each sweep uses the same six positive prior fixtures |
| Noise | One warm-up per arm; 9 interleaved rounds, rotating eight arms and reversing odd rounds; native wall and thread CPU clocks; retain and check each fixture's last output after each batch |
| Admission | Frozen A/A median A/B in [0.90,1.10], all paired ratios in [0.75,1.25], separately for trace, polynomial and OpenSSL projective and separately for each clock |

Falsifiable prediction: this representation has lower per-call thread CPU
than trace on the stated six-input workload after its setup is completed.
A positive comparison requires correct outputs, the exact identity, controls,
and a paired trace/polynomial median ratio greater than 1 with both evaluator
A/A pairs passing. Addition ratios also require the OpenSSL A/A pair for that
clock. Report ratios even if negative; do not admit failed-clock performance
claims. Wall comparisons additionally require an uncontended wrapper receipt.
No threshold relaxation or unchanged retry to remove noise. The prior trace
wall failure remains historical evidence; this is a different implementation
comparison, not a rerun of the previous experiment.

The target-equation certificate proves the cleared polynomial equality in
this implementation; it does not replace subgroup/normalization arguments
or independent implementation replay. Full-point and additive checks remain.
No external implementation of this same map is installed or timed; OpenSSL
is an addition reference only. No fastest-implementation claim.

## Bounds and reproducibility

One native process, one thread, 120-second outer limit and 2-GiB virtual
memory ceiling. Local/Git custody exception continues; no cloud spend or L2
admission. Use `tools/isolated_bench.py` on CPU0, settle 2 s, max-other-cpu
0.10, max-psi 5.0 and cooperative lock. No concurrent agent builds/tests.
One measured process unless a concrete implementation defect requires a
corrected run; at most two admission attempts, second only after observed
contention changes. Retain every refusal, timeout, failure and partial file.

Native observations go to `basefield/local-20261129-a/`. Preserve source and
binary hashes, full commands, stderr/stdout, exit code, isolation receipt,
host and memory snapshots. Register, execute and close through benchrec;
publish the report, source-linked plots, inspected PDF and benchmark copy.
Git raw objects are retained; no S3 upload is asserted without a receipt.

Conditional trigger model, for an admitted clock: K is polynomial-call cost
in units of each addition baseline; ceil(K/epsilon), epsilon 0.10 or 0.01,
prices additional evaluator overhead under one baseline addition per ordinary
step. Setup, carrier updates, return maps, routing and mixing remain separately
excluded from that model. It does not optimize cadence or distinguished-point
frequency. No end-to-end walk or ECDLP cost is measured here.
