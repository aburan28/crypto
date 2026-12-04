# Rust coordinate-input Miller-cover prototype — uncompiled

[pcc:unverified] This source implements a proposed alternate compact curve representation. It has been parsed/formatted by rustfmt; it has **not been compiled, executed or independently checked**. The live44-bit conventional Rust isogeny probe continues separately. The original80-bit crossing criterion, explicit conventional quotient coefficients, general smooth-normalization/duality certificate and measured endpoint requirements remain open. No native build or new numerical trial may overlap the existing probe.

The source takes `conductor.miller-coordinate-input/v1` JSON containing decimal strings p,ell,d,source/auxiliary Weierstrass coefficients,kernel,subgroup_order,source_group_order,points, distinct source/cover object identifiers and an external parameter-certificate reference. Unknown JSON keys are rejected. No generator, generating scalar or logarithm is an evaluator argument; `Context::evaluate_point` accepts just finite source coordinates. Bounds are p at most256bits, ell at most120bits, at most4096 public points. Prime/count/CM evidence is an **external obligation**: the binary carries the supplied reference, does not load or certify it, and cannot promote it into independent validation.

## Proposed construction and representation

Let T:y²=x³+aT*x+bT, E=T^(d) with d nonsquare and odd ell dividing p-1. A fixed rational kernel point K on T is required to be ell-annihilated; exact order additionally needs an externally certified prime ell. Source point membership and subgroup/order annihilation are checked, with gcd(ell,N)=1. Compile a constant-base binary Miller program on K using monic line numerator yA+lambda*(X-xA)-Y and positive vertical X-xA; the final prefix must be infinity. Serialized steps include every field constant, square flag and denominator.

For finite P on E, compute R=[ell]P, X=xR/d,C=yR/d², a=fell,K(X,sC),n=-(X-xK),s²=d. Compute e=ell^-1 mod(p+1),k=(ell*e-1)/(p+1), then Z=a^e/n^k=A+sB. The prototype checks Norm(a)=n^ell, Z^ell=a, Norm(Z)=n and the auxiliary source equation. Proposed target is the smooth pointed normalization of

    d*C² = X³ + aT*X + bT,
    (A+sB)^ell = fell,K(X,sC),
    A²-d*B² = -(X-xK), s²=d,

where the two components of the middle equation are expressed by the serialized Miller arithmetic circuit. The origin is a separate projective branch Z*t=1 over O; this finite-coordinate prototype does not implement its API. Zero line/vertical/norm/field-inverse charts fail explicitly. General-degree geometric degree, connectedness, normalization, descent, origin and dual-isogeny identities are not certified by the local checks. Field exponentiation on rational points is not presented as a universal degree-ell rational formula over the algebraic closure.

The output separates `source_object_uid`, `cover_object_uid` and `arithmetic_source_uid`; source coefficients are never labeled target coefficients. It preserves `certified_End_conductor_target:null`, `target_Weierstrass_coefficients:null`, `independently_verified:false`, `ECDLP_measured:false`, `original80bit_goal_complete:false`. Passing local equation checks is a component result only.

## Arithmetic and accounting

BigUint reference arithmetic is used for clarity. The unpriced ledger records Fp additions/subtractions/multiplications/inverses, Fp² multiplications, affine group additions and Miller steps. Fp²/group/power counters overlap constituent Fp calls and must not be added into a total work unit. Inversion includes its exponentiation and product check in base-field multiplication counts. Miller denominators remain in one Fp accumulator, inverted once at the end of each query. Cold context setup is separate; per-point counts include source membership/order checks, source multiplication, coordinate conversion, Miller/root calculation and local verification. Parsing, allocation, comparisons and reduction internals are not separately priced. No cycles, wall-time, bit-work, memory-use or performance conclusion is reported.

Any later endpoint evaluation must account for full cover membership, cheap public dual projection, subgroup transport, recovery and verification, with rescaled-generator and coordinate-isomorphism controls. A destination implementation using source arithmetic must preserve these distinct object identifiers. Direct cover arithmetic and endpoint ECDLP are not implemented here.

## Frozen next controls and execution budget

1. After the existing44-bit probe finishes, archive/publish that outcome and run the unchanged bounded GP degree3 control in `../miller-cover-20261130/` once (all4 lines/all42 points). Retain all failures before any correction; no unchanged retry.
2. Build this focused crate offline once with a300s/4GiB cap into a new dedicated target directory; record exact source/native hashes and stdout/stderr/exit. Do not overwrite any qualified constructor, endpoint or audit binary.
3. Independently emit coordinate-only JSON from the actual GP fixture; compare every native cover coordinate with the GP norm-root output and degree3 cubic/Weierstrass/Velu checks. Mutate source membership, kernel, square d, and target norm/root coordinates; archive actual rejection outcomes.
4. Before increasing degree, add the nonanomalous degree19/p1787/order1771/q23 fixture as a separately frozen protocol, fresh primality/counts, all20 kernel lines and independent dense Riemann--Roch Miller polynomial checks. Those parameters and counts remain unexecuted predictions.
5. Only after actual controls, consider a fresh independently certified large-degree source instance. Conventional target coefficients and original80-bit requirement stay open throughout this alternative-model assessment.

`build.sh FRESH_LABEL` enforces the isolated build cap, source manifest, clean exact-published head and no numerical job. Its compiler stderr is preserved, including normal compiler output. Every successful query is flushed to a separate exclusive `.partial.jsonl` file, retained if a later point fails.

No stage above has run. `Cargo.lock` was resolved offline without compilation. `protocol.pdf` is a source-preparation report, not an execution receipt. Full-root release gate unestablished. Compiler failures, invalid points, timeouts and model mismatches must remain in raw custody and invalidate the relevant trial. No PCC identifier or speedup claim. [pcc:unverified]

## Sources checked

KB unavailable: repository wrapper status exits127/no executable. Scoped existing conductor notes, frozen finite control #5956, [MIT18.783 Lecture23 pp19–20](https://math.mit.edu/classes/18.783/2022/LectureSlides23.pdf), [Miller–Stoll1010.3334 §2](https://arxiv.org/pdf/1010.3334), [Schaefer–Stoll p-descent](https://mathe2.uni-bayreuth.de/stoll/papers/p-descent-long.pdf) and [Stacks03PK](https://stacks.math.columbia.edu/tag/03PK) were read before the approach. They establish background for normalized functions and torsors; they do not certify the proposed compact-model evaluator or its runtime. No novelty assertion.
