# Prime-field smoothness: residue-degree distortion under the x-map

Run 3, follow-up to merged #6207, #6225 and #6254. Elementary mathematical audit; no novel algorithm or complexity claim.

## Prior evidence and scope

Read [charter](prime-field-smoothness.md), [representation audit](prime-field-smoothness-invariance.md), and [linear fiber audit](prime-field-smoothness-fiber-support.md) on main. The latter treats degree-one base places only. This iteration extends it to arbitrary closed-point degree and establishes a sharp factor-of-two bound on support-degree distortion. Bounded searches of PRs for smoothness, closed point, residue degree and degree inflation found no matching follow-up; not a comprehensive code search.

## Proven: degree distortion

Let p>3, E: y^2=f(x)=x^3+Ax+B nonsingular, with identity O. Let h be a monic irreducible polynomial of degree d>=1 over F_p, and K=F_p[x]/(h). The fiber algebra of the x-map above the closed point defined by h is K[y]/(y^2-r), where r=f mod h.

* If r is a nonzero square in K, the algebra is K times K: two closed points of degree d, each multiplicity one.
* If r=0, the algebra is K[y]/(y^2): one closed point of degree d and multiplicity two.
* Otherwise the algebra is a quadratic extension of K: a single closed point of degree 2d and multiplicity one.

These follow by factoring the quadratic over K, using odd characteristic, and multiplying residue extension degrees in the tower. Smoothness of E makes the local rings at the closed points discrete valuation rings, so the fiber lengths give divisor multiplicities.

For any nonconstant H in F_p[x], let m be the largest degree of its irreducible factors and M the largest closed-point degree in its zero divisor on E. Applying the preceding analysis factor by factor proves m <= M <= 2m. Multiplicities do not affect either maximum. Thus polynomial B-smoothness guarantees only 2B-smoothness of the pulled-back divisor, not B-smoothness; the reverse implication at the same threshold does hold for these entire pullback divisors. Both endpoints are attained by the quadratic examples below.

The pole of H(x) at O has order 2 deg H and no other poles; hence its zero divisor minus (2 deg H)O is principal. The class is zero irrespective of degree distortion. This is a statement about entire pullbacks, not arbitrary functions, selected support, or valid reduced divisor representations.

## Executed small synthetic validation

E: y^2=x^3+2x over F_5 is nonsingular since 4*2^3=2 mod 5. Exhaust all 25 monic quadratic polynomials x^2+a*x+b; ten are irreducible. For each of these ten, enumerate all 25 possible square roots in its residue field. Independent SymPy polynomial remainder and irreducibility checks agreed with direct coefficient arithmetic for every candidate.

| (a,b) | r (constant, linear) | number of roots |
|---|---|---:|
| (0,2) | (0,0) | 1 |
| (0,3) | (0,4) | 0 |
| (1,1) | (1,2) | 0 |
| (1,2) | (2,1) | 2 |
| (2,3) | (1,3) | 0 |
| (2,4) | (3,2) | 0 |
| (3,3) | (4,3) | 0 |
| (3,4) | (2,2) | 0 |
| (4,1) | (4,2) | 0 |
| (4,2) | (3,1) | 2 |

Exact census: 2 split, 1 ramified, 7 inert. All ten are 2-smooth base polynomials; three have 2-smooth pulled-back support, seven have a degree-four closed point. For example x^2+x+2 attains M=d=2 and x^2+3 attains M=2d=4. The full pullback divisor in every case has degree four. Counts are not extrapolated beyond this single toy curve.

Reproduction (Python 3 plus SymPy; executed):
```python
from collections import Counter
import sympy as s
p=5; x=s.symbols('x'); f=s.Poly(x**3+2*x,x,modulus=p)
rows=[]
for a in range(p):
    for b in range(p):
        h=s.Poly(x*x+a*x+b,x,modulus=p)
        if any((t*t+a*t+b)%p==0 for t in range(p)):
            assert not h.is_irreducible
            continue
        assert h.is_irreducible
        r=(a*b%p,(a*a-b+2)%p)
        assert f.rem(h)==s.Poly(r[0]+r[1]*x,x,modulus=p)
        roots=[(i,j) for i in range(p) for j in range(p)
               if ((i*i-b*j*j)%p,(2*i*j-a*j*j)%p)==r]
        independent=[(i,j) for i in range(p) for j in range(p)
                     if (s.Poly((i+j*x)**2,x,modulus=p)-f).rem(h).is_zero]
        assert roots==independent
        rows.append((a,b,r,roots))
assert (4*2**3)%p!=0
assert len(rows)==10
assert Counter(len(z) for _,_,_,z in rows)=={0:7,1:1,2:2}
print(*rows,sep='\n')
```

An initial exploratory assertion guessed the wrong aggregate counts and failed; the corrected counts above were independently verified using polynomial remainders. No statistical hypothesis is inferred from them.

## Literature and classification

* P. Gaudry, An Algorithm for Solving the Discrete Log Problem on Hyperelliptic Curves, EUROCRYPT 2000, https://doi.org/10.1007/3-540-45539-6_2 . Section 2.2, Proposition 3 and Definition 4, inspected through https://scispace.com/papers/an-algorithm-for-solving-the-discrete-log-problem-on-3dof9vd72e , define smoothness by degrees of places in a divisor. This audit concerns arbitrary base polynomials, not Gaudry's valid reduced divisor inputs.
* D. G. Cantor, Computing in the Jacobian of a hyperelliptic curve (1987), https://doi.org/10.1090/S0025-5718-1987-0866101-0 . Bibliographic record and abstract inspected via https://cir.nii.ac.jp/crid/1361418520127624320 . This is the foundational distinction between polynomial arithmetic for represented divisor classes and mere polynomial labels; no detailed theorem from the paper is asserted here.
* M. J. Jacobson et al., Analysis of the Xedni Calculus Attack (2000), https://doi.org/10.1023/A%3A1008312401197 . Publisher abstract inspected; the negative asymptotic conclusion is specific to the lifting construction analyzed, not a theorem excluding all integer smoothness notions.
* A. Enge, P. Gaudry and E. Thomé, An L(1/3) Discrete Logarithm Algorithm for Low Degree Curves, https://arxiv.org/abs/0905.2177 . Author abstract confirms a restricted growing-genus setting and heuristic complexity assumptions, not an unconditional fixed genus-one result.

Proof: residue-degree bound and principal class identity. Exact empirical observation: toy census; the support conclusions follow by proof. Negative result: a same-threshold implication from base polynomial smoothness to full pullback support fails even at degree two. No new conjectures or untested algorithm proposed. No Rust compiler available in local runtime; validation was Python/SymPy. No CI, benchmarks, real keys or deployed curves. Literature verification is limited to abstracts and indexed excerpts rather than complete proof reviews.
