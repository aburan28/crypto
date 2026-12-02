# Higher-genus index calculus: exact degree-two reduced-support census (run 4)

## Scope and prior work
Read main charter research/hourly/higher-genus.md and all three prior notes (regime-audit, rational-support, nonbranch-support). PRs #6206, #6221, #6252 and #6277 are confirmed merged. Bounded searches of higher-genus PR titles and degree-two/divisor PRs found related work but no duplicate of this specific counting check. This note turns the prior existence counterexamples into an exact finite enumeration of reduced degree-two support on the same four teaching models. It is a representation audit only, not a relation-generation or DLP experiment.

## Published context
- Diem (2006), https://arxiv.org/abs/math/0606607 : expected soft-O(q^(2-2/g)) for fixed genus g>=2, bounded-degree plane model and cyclic degree-zero class group. For g=2,3,4,5 the exponents are 1, 4/3, 3/2, 8/5. These are conditional-on-model upper bounds, not lower bounds.
- Diem (2012), https://doi.org/10.5802/jtnb.815 : expected soft-O(q) for nonhyperelliptic genus-three plane quartics; the more general fixed plane-degree result requires a completely split distinct rational line section. No transfer to the hyperelliptic examples below is implied.
- Falcone and Filippone (2024), https://doi.org/10.1007/s12095-024-00713-2 : Section 1 gives the reduced Mumford representation for odd-degree hyperelliptic curves with a rational Weierstrass point at infinity. This is the representation theorem used here.
- Recent adjacent result: Chen, Im, Miller and Pradhan, 13 August 2026, https://arxiv.org/abs/2608.13623 , concerns Mordell-Weil ranks over Q(T), not classical finite-field index calculus. A bounded arXiv/ePrint search did not establish a new applicable fixed-genus complexity theorem. Not an exhaustive literature claim. Source inspection: Diem abstracts, Falcone–Filippone section 1 and Chen et al. abstract.

## Proof: exact census at reduced degree two
Let C/F_q be smooth with y^2=f(x), f squarefree of degree 2g+1, odd q and g>=2, with rational point O at infinity. Write N_j=#C(F_(q^j)), A=N_1-1, and s,r,i for the numbers of split, ramified and inert finite rational x-fibers. Thus A=2s+r and s+r+i=q.

All rational effective affine divisors of degree two consist of either an unordered pair (repetition allowed) of rational affine points or a single degree-two closed point. Their counts are A(A+1)/2 and (N_2-N_1)/2, respectively, by Frobenius orbit counting.

A degree-two affine effective divisor fails to be reduced exactly when it is a full vertical fiber, since degree two is at most g. A rational such fiber is over a rational x. The split and ramified fibers exclude s+r members of the first category, while the inert fibers exclude i members of the second category. In particular a repeated nonbranch point is allowed, whereas twice a branch point is not. Uniqueness of reduced representatives means no further identification of the remaining divisors is necessary when counting their classes D-2O.

Consequently the exact split count is A(A+1)/2-s-r, the exact nonsplit count is (N_2-N_1)/2-i, and the sum is A(A+1)/2+(N_2-N_1)/2-q. These are counts conditional on reduced degree exactly two, not the full Jacobian for g>2, not the distribution of a sampler, and not subgroup statistics.

## Executed synthetic validation
F3 only. Reuse the four squarefree teaching polynomials from run 3. Independent routes: point enumeration over F3/F9 and direct enumeration of all monic degree-two u and linear-or-constant v. Test the congruence and reducedness; compare counts by irreducibility of u.

| g | f | N1 | N2 | s | r | i | split | nonsplit | total |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
|2|x^5-x+1|7|15|3|0|0|18|4|22|
|3|x^7+x+1|4|10|1|1|1|4|2|6|
|4|x^9-x+1|7|19|3|0|0|18|6|24|
|5|x^11+x^2+x-1|3|15|1|0|2|2|4|6|

All assertions passed: 324 candidate Mumford pairs and 324 affine extension-field coordinate pairs in total. The genus-five degree-two stratum has four nonsplit versus two split representatives; this is a finite observation, not evidence of generic genus-five behavior. No sampling or timing inference.

Reproduction (executed Python with SymPy 1.14.0; rustc not found):
```python
from itertools import product
from sympy import Poly, symbols, gcd
x = symbols('x')
P = lambda f: Poly(f, x, modulus=3)
F9 = list(product(range(3), repeat=2))
def mul(a,b):
    return ((a[0]*b[0]-a[1]*b[1])%3,(a[0]*b[1]+a[1]*b[0])%3)
def eval9(f,a):
    b=(0,0)
    for c in f.all_coeffs():
        t=mul(b,a); b=((t[0]+int(c))%3,t[1])
    return b
fs=[x**5-x+1,x**7+x+1,x**9-x+1,x**11+x*x+x-1]
for g,expr in enumerate(fs,2):
    f=P(expr); assert f.degree()==2*g+1 and gcd(f,f.diff())==P(1)
    vals=[int(f.eval(a))%3 for a in range(3)]
    s=vals.count(1); r=vals.count(0); i=vals.count(2)
    A=2*s+r; N1=A+1
    N2=1+sum(mul(b,b)==eval9(f,a) for a,b in product(F9,repeat=2))
    assert (N2-N1)%2==0
    split=A*(A+1)//2-s-r; nonsplit=(N2-N1)//2-i
    counts=[0,0]
    for a,b,c,d in product(range(3),repeat=4):
        u=P(x*x+a*x+b); v=P(c*x+d)
        if (f-v*v).rem(u).is_zero:
            assert gcd(gcd(u,u.diff()),v)==P(1)
            counts[int(u.is_irreducible)]+=1
    assert counts==[split,nonsplit]
    assert sum(counts)==A*(A+1)//2+(N2-N1)//2-3
    print(g,N1,N2,s,r,i,split,nonsplit,sum(counts))
```

## Evidence labels and limitations
- Proven: exact degree-two counting identity for the specified smooth odd-degree hyperelliptic model.
- Exact observation: the four toy census rows agree by both enumerations.
- Negative result: even the degree-two stratum is not universally split, nor does counting all effective divisors count only reduced representatives.
- Untested: higher reduced degrees, exact class orders and subgroup membership, other model types, distribution under any relation sampler, concrete running time.
- No conjecture, new complexity bound, deployed curve, real key, solver or repository CI. This is elementary mathematics and reproducibility, not a novelty or performance claim.
