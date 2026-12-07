# Bounded Miller-cover geometry control — source frozen, execution pending

[pcc:unverified] This is an executable proposal on a public synthetic degree3/p43 geometry fixture. It does not establish a new conductor crossing, large-degree scaling or a performance result. The existing explicitly evaluated Weierstrass-quotient criterion, actual44-bit probe and original80-bit minimum remain unchanged. No numerical execution or Rust build is allowed to overlap the live probe. This PARI geometry check precedes any Rust port of the proposed alternative evaluator.

| Requirement | Current evidence |
|---|---|
| Conventional large-prime quotient and images | Existing44-bit forward report, separate implementation; probe/dual pending |
| At least80-bit completed crossing and endpoint measurements | Open |
| Proposed compact cover evaluator | `control3.gp` source, not yet parsed or executed |
| Independent geometry comparison | Frozen PARI Vélu comparison, not yet executed |
| Large-degree model or runtime advantage | Unknown; no extrapolation from degree3 |

## Frozen finite scope

Use p=43,d=2,j=-884736. Choose the CM-19 twist T with45 rational points and E=T^(2) with43 rational points. Enumerate all four cyclic lines in T[3] from a complete independent torsion basis, and all42 nonzero E points. The proposed numbers are fail-closed assertions to be checked by fresh point enumeration and PARI counts. E has order p, so this is an **anomalous geometry control**, with no security or ECDLP-performance inference.

For each line K=(xK,yK), let lambda=(3xK²+aT)/(2yK), beta=yK-lambda*xK, and s²=d in Fp². The normalized Miller function is f3,K=lambda*X+beta-Y. Proposed descended plane cubic:

    A³ + 3dAB² + lambda*A²*U - lambda*dB²*U - yK*U³ = 0.

The proposed origin is [A:B:U]=[0:1:0], with tangent3A-lambda*U. `control3.gp` explicitly transforms it to a Weierstrass model with a2=-lambda²/(3d), a4=-2lambda*c/(9d), a6=-c²/(27d), c=(27yK-4lambda³)/(27d). It checks nonsingularity, all points at infinity and all p² affine coordinate pairs. These are proposed equations; execution, geometric interpretation and large-degree generalization remain distinct obligations.

`lift3` accepts only public curve/point coordinates. For R=[3]P on E, set X=xR/d,C=yR/d², a=lambda*X+beta-C*s, n=-(X-xK), e=3^-1 mod(p+1), k=(3e-1)/(p+1), and Z=a^e/n^k=A+sB. It checks Z³=a, Norm(Z)=n and the cubic; the candidate dual projection is (dX,d²C)=[3]P. The implementation asserts all168 nonzero images, all7396 ordered group laws including the origins, exact same-kernel PARI Vélu coordinates after one explicitly checked target scaling, and168 malformed norm-component rejections. Any failed assertion, stderr, missing output or timeout invalidates the run. Retain all partial files; no unchanged retry.

## Costs and open obligations

No timings are collected by this geometry control. Construction, source multiplication, Fp² exponentiation, membership, projection, exceptional charts, memory, failed attempts and verification would all require separate accounting in a future Rust prototype. The target model is a proposed compact cover presentation; the conventional large-degree target Weierstrass coefficients remain uncomputed. The geometric degree/normalization/duality argument at general odd degree, nonanomalous degree19 control, arithmetic-circuit denominator charts and exact Rust implementation are open. A cheap dual projection must receive equal baseline attention in any later endpoint comparison, with rescaled-generator controls. No fast-ECDLP claim is implied.

## Execution and custody

After all existing numerical jobs finish, run `bash .../run-control.sh /workspace/recovery-tools/miller-cover-runs/control3-a` from a clean, exact-published repository root. The wrapper pins source and PARI bytes, records command/revision/environment/UTC, caps60s and2GiB address space with512MB PARI stack, and preserves stdout/stderr/exit/all coordinate rows. The source preparation report is `protocol.pdf`; it is not an execution receipt. Archive the whole resulting directory and publish it before correcting any implementation defect. All scientific arithmetic here is PARI; Python is only document/hash administration. Full-root release gate remains unestablished.

## Sources checked

KB unavailable: `scripts/research-kb status` exits127, no executable; scoped existing conductor/Miller notes and these primary sources were used. No novelty claim.

- [MIT18.783 Lecture23 (2022), pp19–20](https://math.mit.edu/classes/18.783/2022/LectureSlides23.pdf): normalized Miller functions and binary evaluation; fixes sign/normalization, not a theorem about this proposed cover evaluator.
- [Schaefer–Stoll, How to do a p-descent](https://mathe2.uni-bayreuth.de/stoll/papers/p-descent-long.pdf): descent-function background; number-field hypotheses do not establish finite-field runtime claims.
- [Miller–Stoll, Explicit isogeny descent, §2](https://arxiv.org/pdf/1010.3334): functions with divisor ell[K]-ell[O] and A(X)+B(X)Y form; local parameter sign must be aligned.
- [Stacks03PK](https://stacks.math.columbia.edu/tag/03PK): Kummer torsors when the degree is invertible; the specific normalization, descent and dual map remain obligations here.
