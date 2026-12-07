# Point splitting: exact projective S3 point-count consistency check

Date: 2026-12-01. Charter: [point-splitting.md](point-splitting.md). PRs #6204, #6210, #6243, #6267, #6295, #6320, #6339 and #6354 confirmed merged. Reviewed the current charter and all four separate notes, including the projective-boundary extension of [ordinary double points](point-splitting-ordinary-double-points.md). Bounded PR searches for S3/point count and open S3/boundary did not identify this exact census in the returned titles; no exhaustive novelty claim.

## Proven statement: point-count identity

Let q be a finite field cardinality of characteristic other than 2 or 3, let f(X)=X^3+AX+B be squarefree, and let E:y^2=f(x) with its rational identity. Put tau=q+1-#E(F_q). Let X denote the (2,2,2) multihomogeneous hypersurface of the standard S3 polynomial from Semaev's Theorem 1. Then

    #X(F_q) = (q+1)^2 + tau^2.
    #X_aff(F_q) = q^2 - q + tau^2.
    #X_boundary(F_q) = 3q + 1.

Here these are counts of distinct rational points of a hypersurface, not intersection multiplicities, rational group-law certificates, or counts of solutions of a restricted polynomial system.

Proof: write S3(u,v,t)=a*t^2+b*t+c, with a=(u-v)^2, b=-2*((u+v)*(uv+A)+2B), c=(uv-A)^2-4B*(u+v). Use the previously verified discriminant b^2-4ac=16 f(u)f(v). For finite u != v the projective t-fiber has 1+chi(f(u)f(v)) distinct rational points, where chi is the quadratic character extended by chi(0)=0. For finite u=v, the homogeneous quadratic is V*(-4 f(u)*U+c*V) in projective t=[U:V]. If f(u) != 0 it has two distinct rational points; if f(u)=0 then c=f'(u)^2 != 0, so it has exactly one. Thus the same character-count formula holds on the diagonal. Summing over all finite pairs gives q^2+(sum_u chi(f(u)))^2=q^2+tau^2, by the ordinary curve point-count identity. For exactly one of u,v infinite the only projective t is the other coordinate; for both infinite it is infinity. This contributes 2q+1 further points, by the previous boundary analysis. Exactly one infinite coordinate anywhere contributes 3q points, exactly two contributes none, and all three infinite contributes one. Subtraction yields the affine count.

**Negative result:** the affine and projective point counts are not interchangeable; their difference is exactly 3q+1 regardless of the curve trace. Moreover these counts depend only on the square of the trace and so cannot determine its sign. This is a representation-level consistency check and does not measure rational point-decomposition probability, subgroup coverage, independence, or solver costs. In particular, the prior rational-lift caveat still applies. No algorithmic consequence is claimed.

## Executed synthetic validation

Python 3.13.5 exact integer arithmetic (rustc not on PATH). No new production executable. The following executed snippet enumerates every projective triple directly from the homogeneous polynomial and independently counts curve points by enumerating ordinates, without using the character-count formula for either enumeration.

```python
from itertools import product
for p in (5,7,11):
    models=checked=aff=boundary=0
    traces=set()
    for a,b in product(range(p),repeat=2):
        if (4*a**3+27*b*b)%p==0: continue
        models+=1
        n=1+sum((y*y-x**3-a*x-b)%p==0
                for x,y in product(range(p),repeat=2))
        tau=p+1-n; traces.add(tau)
        counts=[0]*4
        # p denotes infinity. Explicit multihomogeneous polynomial.
        for u,v,w in product(range(p+1),repeat=3):
            U,V,W=[1 if x==p else x for x in (u,v,w)]
            L,M,N=[int(x!=p) for x in (u,v,w)]
            val=((U*M-V*L)**2*W**2
                 -2*((U*M+V*L)*(U*V+a*L*M)+2*b*L**2*M**2)*W*N
                 +((U*V-a*L*M)**2-4*b*(U*M+V*L)*L*M)*N**2)
            counts[3-L-M-N]+=val%p==0
            checked+=1
        assert counts==[p*p-p+tau*tau,3*p,0,1],(p,a,b,counts,tau)
        assert sum(counts)==(p+1)**2+tau*tau
        aff+=counts[0]; boundary+=sum(counts[1:])
    print(p,models,checked,aff,boundary,len(traces))
```

Observed exit-zero output (p, nonsingular coefficient models, candidate triples, affine zeros, boundary zeros, distinct traces):

```text
5 20 4320 496 320 9
7 42 21504 2052 924 11
11 110 190080 13300 3740 13
```

All 172 model-level stratum-vector checks and 172 total-count checks passed. 215,904 projective candidate triples were evaluated. The models are counted by coefficients, not by isomorphism class. These are exact finite observations on toy fields, not extrapolations. The derivation is independent of a Kummer quotient identification, and the experiment does not test that identification.

## Literature and limitations

- Igor Semaev (2004), *Summation polynomials and the discrete logarithm problem on elliptic curves*, https://eprint.iacr.org/2004/031 ; author-posted HTML https://www.researchgate.net/publication/2869464_Summation_Polynomials_and_the_Discrete_Logarithm_Problem_on_Elliptic_Curves (Section 2 and Theorem 1 checked for normalization, algebraic-closure convention, symmetry and recursive resultants).
- Igor V. Dolgachev (2024), *K3 surfaces of Kummer type in characteristic two*, https://doi.org/10.1112/blms.13033 (publisher HTML introduction checked for the classical odd-characteristic quotient and product-surface geometry; not a source for the specific S3 count proof above).
- Koray Karabina (2015), *Point Decomposition Problem in Binary Elliptic Curves*, https://arxiv.org/abs/1504.02347 (original abstract and introduction checked; auxiliary-variable motivation in a different characteristic and setting).

The identity is an elementary consequence of established mathematics, with no priority claim. No conjectures advanced. Characteristic two or three, higher arity, restricted systems, extension-field enumeration and independent external replay are untested here. No CI run, solver benchmark, deployed curve, real key or new attack is involved.
