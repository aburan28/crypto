# Actual80 compact quotient: executable binding and proof argument

The independent native Rust binding passes all100 actual Miller prefixes,99 exact cubic norm identities and the final vertical step. Five altered program/kernel inputs reject. The new degree3 control passes12 polynomial identities,168 explicit compact-to-Weierstrass/independent-Vélu comparisons and7396 group pairs. The CM19 degree5 control distinguishes2 horizontal from4 descending lines. These are exact correctness results; no wall performance claim is made.

The following global argument links those instance checks to a proposed80-bit conductor crossing in a compact normalized model. It is a source-linked mathematical argument, **pending independent mathematical review**. It is not a machine-formalized certificate or an official conductor-ledger promotion. The conventional80-bit target Weierstrass coefficients remain uncomputed. The existing actual endpoint measurements are linked unchanged below.

![Typed correspondence; global proof review pending.](correspondence.png)

## Requested requirements and evidence

| Requirement | Status and exact evidence |
|---|---|
| Prime gap of at least80 bits | Candidate ratio ell=604462909808096348171963 (80-bit integer); primality in preserved independent GP source receipt; conductor inference below pending independent review |
| Explicit quotient and nonkernel images | Compact function-field presentation and32 evaluated actual coordinate tuples preserved; new global proof binding below; conventional80 Weierstrass coefficients open |
| Ordinary curves and actual End orders | Ordinary trace/discriminant and explicit CM5 nonstability receipt preserved; source maximal-order and target-conductor argument below |
| Matched endpoint ECDLP and different scalars | Completed original32-target,6-measured-round panel, rho/BSGS/bounded generic two-sum IC,7 scalar values; linked unchanged;32-bit subgroup, L0 clocks |
| Multiple fields and repeated measurements | Existing degree3/19 controls and conventional44-bit measurement milestone retained; full actual80 panel is one field, not a multi-field high-fidelity certification |

Here “conductor” means the geometric endomorphism-ring conductor `[O_K:End(E)]`. It is not an elliptic curve's arithmetic conductor over a number field; isogenous curves over a fixed number field have the same arithmetic conductor.

## Exact objects and executable certificate

Use p=1826877046668354101948113807385072434962748194883 (161 bits), ell as above, d=2, q=2489023279 (32 bits). T has short coefficients

    aT=1826877046668354101948113807385072432609888354371
    bT=1826877046668354101948113807383681951265641775171
    K=(1131486547676595486322179262180313107722950400194,
       172856325018856986230691572283607973577988214580).

Let E=T^(d), with coefficients d²aT,d³bT modulo p. Preserve identifiers `cm19-80-source` and `cm19-80-compact-cover`; they identify different objects. The source tuple, actual100-step circuit and coordinate images are bound by SHA256:

    2fb3d8290219b2e7fc913c0cb444e0d35e6acd38b238c67a1e6b4a1beeb98bfa

Its historical pending flags remain unchanged.

The circuit uses monic numerator `lambda*X+beta−Y` and denominator X−x(A+B), with a final positive vertical X−x(A). New Rust independently reconstructs each addition and checks coefficients of

    (lambda*X+beta)^2 − (X^3+aT*X+bT)
      = −(X−xA)(X−xB)(X−x(A+B)).

It propagates full free-abelian divisors on torsion indices, and rational norm factors on exact x-coordinates, through each squaring/multiplication. Every prefix matches its expected divisor; the final results are exactly

    div(f)=ell[K]−ell[O],        f(X,Y)f(X,−Y)=−(X−xK)^ell.

The independent GP source receipt certifies prime ell, nonzero K and [ell]K=O, hence exact order. Native checks do not themselves prove primality. At O take t=−X/Y. Each monic ratio has leading coefficient1 and pole order1, and the final vertical has leading coefficient1 and pole order2. Consequently `f*t^ell` has residue1. This leading-term argument uses the checked monic circuit and no assumed floating-point approximation.

## Global normalized cover, descent and dual kernel

Work first over the algebraic closure. Define C0 as the smooth projective normalization of T in `k(T)(z)` with z^ell=f. Since ell is prime and char(k) does not divide ell, it suffices for connectedness that f is not an ellth power. If f=h^ell, its divisor would force div(h)=[K]−[O], impossible for nonzero K by the Abel–Jacobi isomorphism (Sutherland Lecture23, Theorem23.17). Thus the Kummer extension is geometrically connected of degree ell. Ambro Theorem0.1/Lemma3.5 gives ramification index ell/gcd(ell,ord(f))=1 at every point, since div(f)=ell([K]−[O]). The normalization is smooth (normal curves over perfect fields) and unramified; Hurwitz therefore gives genus1.

In the chart `w=z*t` above O the residue equation is w^ell=1. The residue root w=1 is rational and simple, since ell is invertible. It defines an Fp-rational origin O0. The projection pi0:C0→T is a pointed finite degree-ell morphism, hence an isogeny.

The exact norm identity defines an involution

    tau:(X,Y,z) ↦ (X,−Y,−(X−xK)/z).

It lifts negation on T. Since t↦−t, its action on the origin residue is w↦1/w, fixing w=1. Therefore tau is a pointed automorphism. The image of tau+id lies in the finite kernel of pi0; a connected curve has constant image in a finite group, and the origin forces that constant to be zero. Thus tau=[−1].

Twisting by the nonsquare d gives the Fp model Cd in compact coordinates X,C,A,B with s²=d, Y=sC and z=A+sB:

    d*C²=X³+aT*X+bT,
    (A+sB)^ell=f(X,sC),     A²−d*B²=−(X−xK).

This means the pointed smooth projective normalization, not the possibly singular affine circuit equations alone. Over Fp2 eliminate A−sB=−(X−xK)/z; the other conjugate equation follows from the exact norm identity. This recovers C0, so the displayed descent has no added geometric component. The explicit projection is Pi:Cd→E, `(X,C,A,B)↦(d*X,d²*C)`, with the separately implemented origin.

To identify the dual kernel, let Phi0=dual(pi0). The divisor of z is `pi0*([K]−[O])`. Choose any S above K. Its fibers are S+H and H, where H=ker(pi0). The group sum of the pulled-back degree-zero divisor is `ell*S` (the H terms cancel). A principal divisor has group sum zero by Theorem23.17, and `Phi0(pi0(S))=[ell]S`; hence Phi0(K)=O. Both kernels have prime order ell, so ker(Phi0)=span(K). This directly proves the identification rather than citing point tests as duality.

The twist gives Phi:E→Cd and `Pi*Phi=[ell]`. On the origin fiber, deck roots lie in mu_ell⊂Fp; twisted Frobenius sends each root to its inverse. Since ell is odd, the only rational kernel point of Pi is O. Isogenous Fp curves have the same point count, so Pi is a bijection on Fp points. Therefore the implemented unique norm-compatible lift above [ell]P is exactly Phi(P) wherever its checked affine chart is valid; origin maps to origin. Its root exponentiation is an evaluator on Fp points, not a universal geometric rational map of that exponent's degree. The previous explicit Fp2 origin-fiber certificate checks these root/norm/Frobenius statements on a primitive kernel generator.

## Endomorphism conductor inference

The preserved GP counts give trace(E)=ell−2 and discriminant `Dpi=−19*ell²`, with p not dividing the trace. Ordinary endomorphism algebras are K=Q(sqrt(−19)); their orders lie between Z[pi] and O_K. Hence the target geometric End conductor divides ell and is either1 or ell. For geometric endomorphisms, apply the ordinary result over finite extensions: the commutative algebra is still K, so geometric endomorphisms commute with Frobenius and are defined over Fp. Twisting preserves the geometric End order.

The actual source receipt constructs a degree5 self-endomorphism psi of T from a Vélu quotient and an explicit normalized isomorphism. Degree is reduced norm (Lecture12 Lemma12.7), and psi is not an integer since5 is not an integer square. Write `psi=(a+b*sqrt(−19))/2` in O_K. Its norm5 gives a²+19b²=20; integrality/parity and b nonzero force a=±1,b=±1. Thus Z[psi]=O_K and the source has maximal End order. This avoids relying on a Frobenius discriminant alone, or on an unjustified characteristic-zero specialization.

If C0 also had maximal End order, conjugation by Phi0 would carry the unique maximal order of the quadratic field onto End(C0). Then `psi'=Phi0*psi*Phi0^−1` is integral, so `Phi0*psi=psi'*Phi0` and ker(Phi0)=span(K) is psi-stable. The actual GP receipt instead gives

    e_ell(K,psi(K))=1247829485451603262035869155880768758459665753937 ≠1.

The nondegenerate Weil pairing shows psi(K) is outside span(K), a contradiction. Therefore, **under the source-linked global identifications just proved and pending their independent review**, `End(Cd)=Z+ell*O_K` and the ratio to End(E) is ell. This is a proposed proof certificate with executable hypotheses, not an already independently signed canonical result.

## Discriminating finite controls

For each of four degree3 kernels K=(r,y0), m=(3r²+aT)/(2y0), let D=4m³−27y0 and

    F=A³+3dAB²+mA²−mdB²−y0,
    X=r−A²+dB², C=−3A²B−dB³,
    alpha=−D/(27d), beta=−m²/(3d), gamma=−2m/(9d), delta=−1/(27d).

The explicit birational map is u=3A−m, xW=alpha/u, `yW=alpha*B/u`, then xShort=xW+beta/3. GP checks the exact polynomial identities and inverse, nonsingularity, and normalized agreement with a separate Vélu computation. The short coefficients on p43 are (3,28),(25,13),(31,8),(34,24); all168 nonzero input checks and7396 pairs pass. The anomalous source order43 serves geometry only.

The p131 CM19 control has24 nonzero rational5-torsion points,6 kernel lines and2 horizontal/4 descending moves. All6 stability tests agree with the independent j classifier. Thus the End argument explicitly requires nonstability; prime-degree movement alone does not establish a conductor change.

## Existing endpoint measurements and costs

The completed [actual endpoint report](../rust-compact-endpoints-20261130/reports/run-20261130T1539Z/REPORT.md) retains32 targets,6 measured rounds plus warmup,6762 rows,1372 verified recoveries and301056 scalar calls. Each arm's rho and BSGS recover192/192 measured logs; bounded generic two-sum IC B32/cap10000 recovers0/192. This is not a claim about a general efficient elliptic index-calculus algorithm. All cores use source-E arithmetic; compact membership, projection, recovery and scalar root lifts are charged separately. It measures a compact representation using that transport, not independent native arithmetic on an uncomputed conventional target equation. Its L0 clocks remain unadmitted, counters overlap and are unpriced, and q is32 bits. No new timing run was needed for this geometry step.

## Custody, failures and reproduction

`runs-v2.tar.xz` is the valid whole raw tree,27,744 bytes, SHA256:

    d1c34d185167d3e1e801420782f0a13e0ea0861d982a3e953a24c44e1cef1343

It includes both build/run attempts, full ledger, geometry certificates, exact inputs, prior source/function/kernel receipts and primary-source hashes. All member hashes and exact deterministic repack pass. The earlier `runs.tar.xz` and `extraction.txt` are preserved **invalid custody**: the root checksum list included itself and failed one hash. No scientific result changed.

Native v1 build succeeded but its run exited2 because a neutral first-step square mutation was accepted. V2 changes the mutation to the second step; all five non-equivalent mutants reject, with exact reasons retained. Geometry v1 was never executed; its pre-execution inverse assertion typo was corrected in v2. No failed run or raw archive was removed. Owner-authorized whole Git custody is used; no S3 upload is claimed.

From the repository root, extract with `tar -xJf <study>/runs-v2.tar.xz -C <fresh-dir>` and run `sha256sum -c SHA256SUMS` inside its runs directory. Compile `ledger-v2/Cargo.toml` offline with the committed lock; the raw command records toolchain, exact source, binary hash and caps. Run the ledger against extracted `runs/prior-bindings/native-result.json` to an exclusive new output file. Run `geometry-v2.gp` with GEOMETRY_FIXTURE pointing to degree3-fixture.gpvec and GEOMETRY_OUT to a fresh directory. Historical source manifests are checked from repository root.

Remaining requirements are independent mathematical review, conventional actual80 target coefficients, and any additional actual80 fields/high-fidelity timing panel. The canonical completed conventional crossing/endpoints milestone remains44 bits. No PCC claim, world-record assertion, security reduction, formalization or full-goal completion is made.

## Sources checked

KB unavailable: no loaded KB MCP and repository wrapper absent (127); scoped existing actual80 Miller/source/point/endpoint artifacts were read instead. Primary sources actually read:

- [Sutherland2022 Lecture23](https://math.mit.edu/classes/18.783/2022/LectureNotes23.pdf), §23.3 and Theorem23.17: line divisors, Abel–Jacobi and principal-divisor group sums.
- [Ambro, arXiv1310.3951v2](https://arxiv.org/pdf/1310.3951), Theorem0.1, §§2-B/3, Lemma3.5: normalized cyclic covers, connectedness factorization and tame ramification; apply over the algebraic closure with characteristic prime to ell.
- [Stacks03PK/03PL](https://stacks.math.columbia.edu/tag/03PK): invertible-degree Kummer exact sequence and local unit-root étaleness.
- [Sutherland2022 Lecture5](https://math.mit.edu/classes/18.783/2022/LectureNotes5.pdf), §5.4: unramified Hurwitz formula and pointed quotient; [Lecture6](https://math.mit.edu/classes/18.783/2022/LectureNotes6.pdf), Theorem6.7: dual isogeny.
- [Lecture12](https://math.mit.edu/classes/18.783/2022/LectureNotes12.pdf), Lemma12.7 and Theorem12.27: degree/norm and quadratic orders; [Lecture13](https://math.mit.edu/classes/18.783/2022/LectureNotes13.pdf), Theorems13.6/13.8: ordinary algebra and conductor divisibility. Downloaded Lecture16's complex-lattice Corollary16.5 was not used as a finite-characteristic proof.
