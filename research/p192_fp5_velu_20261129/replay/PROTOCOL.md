# Degree-311 implementation-diverse replay — 2026-11-29

Continue the owner's local-execution instruction. Tracking PR #5739 merged
before source publication; the source freeze uses the replay-source branch.
This is a correctness replay of public fixtures, not a performance benchmark.
No original timing, noise threshold, kernel choice or source data is changed.

## Requirements and acceptance criteria

| Obligation | Frozen check |
|---|---|
| Arithmetic diversity | C++/GMP 6.3.0, generic polynomial Euclidean inversion and affine point operations; no Rust producer library, binary call or producer pass flag |
| Field/source | Pin standard P-192 p, r, a and b; check source nonsingularity; establish irreducibility of Z^5-Z-8 using fifth Frobenius and the linear-factor gcd test |
| Kernel | Parse the saved generator, establish its exact order by enumerating 310 distinct nonzero points and reaching infinity at 311; compare every saved kernel point; check Frobenius(K)=[6]K |
| Reconstruction | Rebuild D from 155 sign-paired abscissae; require all coefficients in Fp; recompute target coefficients from the complete kernel; construct Kohel N and derivative numerator M; compare every D/N/M coefficient |
| Rational-map checks | Degrees 155/311/465 and monic leading coefficients; gcd(D,D')=gcd(D,N)=gcd(D,x^3+ax+b)=1; exact cleared target equation; M=N'D-2ND' normalization |
| Frozen fixtures | Regenerate all 28 signed input points from the standard generator and their exact scalar/sign labels; compare saved full outputs with independent Horner evaluation of N/D^2 and yM/D^3 and with direct full-kernel Vélu sums |
| Additional controls | Scalars 512,1024,4093,65537,104729,1000003 with both signs, rational/direct equality; eight pairs ([i]G,[i+19]G), i=1..8; infinity and source/target subgroup orders |
| Mutations | Reject D[0]+1, N[0]+1, M[0]+1 and target a'+1/b'+1 via the target identity; reject changed kernel/output y, off-curve input, extension input and noncanonical D[0]+p |
| Sign ambiguity | Negated M must still satisfy the target equation and must fail the normalized differential identity. A curve-equation check alone cannot choose the signed normalized map. [pcc:unverified] |

Success requires every named check and all output comparisons to pass, with
native exit 0. Any disagreement stops the replay and is retained. The primary
result is agreement or a concrete counterexample, not a predicted run time.
Additional fixed scalars are reproducible controls, not a random sample or
an independently selected statistical holdout. Exact polynomial arithmetic
checks the supplied identities; it does not constitute a formal proof of
every map property or an independently signed validation admission.

The native self-test precedes source freeze: all 48 nonzero elements of
F7[Z]/(Z^2+1) have checked inverses; the degree-three kernel on y^2=x^3+1
has an explicit symbolic map, all 12 rational source points agree between
rational/direct evaluation, and all 144 ordered additive pairs pass. Kernel
poles, infinity, a zero inverse and a mutated numerator are also checked.

## Sources and independence boundary

Repository inputs are PR #5686's corrected qualification and #5728's
polynomial result. Their raw hashes are respectively
`d805fd0a3622d05bcb5a661f01fff412eefbf1a8d266b0680b6daac3438d1183`
and `b58aef592d824ad512826d7e0b79240869fad180bd16c4dd237f6d613d6f5b60`.
The independent implementation consumes their coordinates and coefficients,
not their success booleans, timing summaries or operation counters.

Primary sources read:

- [Sage isogeny reference](https://doc.sagemath.org/html/en/reference/arithmetic_curves/sage/schemes/elliptic_curves/ell_curve_isogeny.html): kernel-polynomial conventions, normalized separable isogenies.
- [Pinned Sage source](https://github.com/sagemath/sage/blob/82c3b42bdf65b8a3a00dff3d978aa1d8e44ecc51/src/sage/schemes/elliptic_curves/ell_curve_isogeny.py), lines 2635–2727: odd-kernel numerator and normalized y numerator. The source is reviewed; Sage is not executed.
- [GMP integer arithmetic](https://gmplib.org/manual/Integer-Arithmetic.html) and [number-theoretic functions](https://gmplib.org/manual/Number-Theoretic-Functions.html): exact operations and modular-inverse return semantics.

These are established formulas, with no novelty claim. KB unavailable:
`scripts/research-kb status` found no executable. Conductor is also absent;
`docs/CONDUCTOR.md` documents source fallback. This is a separate arithmetic
implementation by the same author, on the same host, after reading the
producer and primary formulas. It is not independent authorship, external
review, L2 admission or a fastest-implementation comparison. Round-72 and
carrier/return/walk costs remain separate.

## Reproduction and execution boundary

Compile with g++ 14.2, GMP 6.3.0 and OpenSSL 3.5.7 (hashing only). JSON parsing
uses nlohmann v3.11.3, fetched from its tagged single-header source:
`https://raw.githubusercontent.com/nlohmann/json/v3.11.3/single_include/nlohmann/json.hpp`.
Its required SHA256 is
`9bea4c8066ef4a1c206b2be5a36302f8926f7fdc6087af5d20b417d0cf103ea6`.
Place it under `$P192_REPLAY_DEPS/nlohmann/json.hpp`; `build.sh` checks its
hash. The default dependency cache is `/workspace/.p192-replay-deps`.

After self-tests, copy the qualifier to `build/frozen-replay`, make it
read-only/executable, and publish source, protocol, build log and input
manifest before the P-192 call. `run-local.sh` refuses an existing run
directory, checks the frozen manifest, and creates distinct pre-call and
post-call manifests. It executes the copied qualifier once, single-threaded
on CPU0, under a 120-second timeout and 2-GiB virtual-memory ceiling. No
cloud spend. Retain stdout, stderr, exit code, hashes, host, source revision
and native resource observations. A defect permits a separately recorded
corrected attempt; no silent retry or altered acceptance criterion.

Raw results go to `replay/runs/local-20261129-a/`; reports remain outside that
directory. This correctness replay does not estimate per-query performance
or repeat the previous timing experiment. Whole-process resource fields only
document execution against the cap. No new benchmark row or timing series is
created. Git custody continues; no S3 upload is asserted without a receipt.
