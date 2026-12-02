# Point splitting: affine S3 singular-locus audit

Date: 2026-11-30. Follow-up to #6204, #6210, #6243, #6267 and #6295 (all confirmed merged). Read main's point-splitting charter and both separate multiplicity and symmetric-rationality notes. Bounded repository searches for point splitting and summation-polynomial singularities found related work, but not this exact classification in the returned PR summaries; this is not an exhaustive novelty search.

## Proven statement (elementary independent derivation)

Let K have characteristic other than 2 or 3, let f(X)=X^3+AX+B be squarefree, and use the ordinary affine third summation polynomial S(u,v,t) from Semaev's Theorem 1. Over the algebraic closure, its affine hypersurface has exactly six singular points: the ordered permutations of the three distinct roots of f. Over K itself there are six K-rational singular points if f splits completely, and zero otherwise. This concerns the affine hypersurface, not a compactification, a specialized system, or a scheme-theoretic multiplicity classification.

Proof. Write S=a*t^2+b*t+c with a=(u-v)^2, b=-2*((u+v)*(uv+A)+2B), c=(uv-A)^2-4B*(u+v). Expansion gives the identity b^2-4ac=16 f(u)f(v).

If u=v then S(u,u,t)=-4 f(u)t+(3u^2+A)^2-8u f(u). When f(u)=0 its value is the nonzero square of f'(u), since f is squarefree. Thus every zero on the diagonal has f(u) nonzero and partial derivative with respect to t equal to -4 f(u), so is smooth.

Off the diagonal a is nonzero. Put D=b^2-4ac and h=2at+b, so 4aS=h^2-D. At a singular point S=0 and S_t=h=0. Differentiation at that point gives 4aS_u=-D_u and 4aS_v=-D_v. Since D=16 f(u)f(v), its vanishing implies at least one root of f, and vanishing of both partial derivatives forces both u and v to be roots (every root is simple). Conversely, when u and v are distinct roots, D and both its partial derivatives vanish, and t=-b/(2a) gives S=0 and the full gradient zero. Vieta's identities give t=-(u+v), the third root. Thus precisely the six permutations occur. The rational statement follows because a rational ordered triple requires all three roots rational.

**Negative result:** a repeated auxiliary root is not sufficient for an ambient singularity. In fact, off the diagonal a repeated root with exactly one of f(u), f(v) zero is smooth. This strengthens the previous single counterexample (#6267) without making any assertion about solving degree, relation yield, or cryptographic security.

## Executed synthetic validation

Exact Python integer arithmetic enumerated every nonsingular short Weierstrass coefficient pair and every affine triple over F5 and F7. Rust was not installed in this runtime. The following reproduces the exhaustive check; no curve group computations, discrete logs, or deployed parameters are used.

```python
from itertools import product
for p in [5, 7]:
    counts = [0, 0, 0, 0]
    curves = pts = 0
    for a, b in product(range(p), repeat=2):
        if (4*a**3+27*b*b) % p == 0:
            continue
        curves += 1
        roots = [x for x in range(p) if (x**3+a*x+b)%p == 0]
        counts[len(roots)] += 1
        for x,y,z in product(range(p), repeat=3):
            val = ((x-y)**2*z*z-2*((x+y)*(x*y+a)+2*b)*z
                   +(x*y-a)**2-4*b*(x+y))%p
            grad = [
                (2*(x-y)*z*z-2*((x*y+a)+(x+y)*y)*z
                 +2*(x*y-a)*y-4*b)%p,
                (-2*(x-y)*z*z-2*((x*y+a)+(x+y)*x)*z
                 +2*(x*y-a)*x-4*b)%p,
                (2*(x-y)**2*z-2*((x+y)*(x*y+a)+2*b))%p]
            actual = val == 0 and not any(grad)
            expected = len({x,y,z}) == 3 and all(w in roots for w in (x,y,z))
            assert actual == expected
            pts += actual
    print(p, curves, curves*p**3, counts, pts)
```

Observed exact outputs:

| p | Nonsingular models | Triples checked | Models with 0,1,2,3 rational roots respectively | Rational singular points (total across models) |
|---|---:|---:|---|---:|
| 5 | 20 | 2500 | 8,10,0,2 | 12 |
| 7 | 42 | 14406 | 16,21,0,5 | 30 |

All 16,906 classification assertions passed. In a separate executed SymPy check, expansion verified the discriminant identity, corrected diagonal identity above, and invariance under swapping u and t. All three symbolic assertions passed. Models are counted by coefficients, not by isomorphism class. These small exact censuses are not prevalence estimates for other fields or for sampled polynomial systems.

## Original literature and limitations

- Igor Semaev, *Summation polynomials and the discrete logarithm problem on elliptic curves* (2004), https://eprint.iacr.org/2004/031 ; author-posted full text https://www.researchgate.net/publication/2869464_Summation_Polynomials_and_the_Discrete_Logarithm_Problem_on_Elliptic_Curves (Section 2 and Theorem 1 checked, including the S3 formula and algebraic-closure convention).
- Koray Karabina, *Point Decomposition Problem in Binary Elliptic Curves* (2015), https://arxiv.org/abs/1504.02347 (original abstract checked; the binary extension-field auxiliary-variable setting is distinct from this odd-characteristic audit).

The singular-locus proof is an elementary derivation from the published formula, not a claim of priority or novelty. No conjectures or untested algorithmic ideas are advanced. Higher arity, characteristic two, boundary singularities, specialized multiequation systems and solver complexity are untested. No repository CI or performance benchmarking was run; no deployed curves or real keys were used.
