# Higher-genus representation audit: arithmetic exclusions of abstract lift ambiguities (run 20)

## Scope and prior work
Read the main charter, 19 preceding track PR summaries, full run 18 and 19 notes, and run 9 ramification-profile note. Initial #6206 and preceding #6458 are confirmed merged. Bounded PR search for higher-genus point-count work found prior representation counts but no matching application to the five run-17 ambiguity pairs. Only tiny teaching models over F3 and F9; no key, DLP computation, solver, or deployed curve.

## Proven: arithmetic necessary condition
Let C/F_q be a smooth hyperelliptic curve of genus >=2 over an odd finite field, with its separable double cover of P^1. Let lambda be the partition of 2g+2 describing Frobenius cycles on geometric branch points. For every r>=1 put B_r=sum of d over parts d of lambda dividing r (with multiplicities), Q=q^r and N_r=#C(F_Q). A rational branch point has one rational preimage, a nonbranch rational base point has either zero or two, and a rational curve point always maps to a rational base point. Thus
  N_r=B_r+2S_r, 0<=S_r<=Q+1-B_r.
In particular B_r<=N_r<=2(Q+1)-B_r and N_r=B_r mod 2. This holds for any model, including branch at infinity. Consequently any candidate branch type with B_r>Q+1 or with B_r>min(N_r,2(Q+1)-N_r) or incorrect parity is impossible for that zeta function. This is a necessary condition only. For odd q, N_r is recovered from the integral Frobenius characteristic polynomial by the usual trace formula; no need to assume that the mod-2 conjugacy class uniquely determines it.

Run 19 proved equality of unrestricted abstract congruence lift fibers for five pairs. That theorem remains valid; actual hyperelliptic realization imposes extra conditions not contained in the unrestricted lift model. We show for every one of these five pairs that a genuine small curve of the second branch type has a zeta function impossible for the first type. This is an existence result, not universal separation or classification of zeta intersections. The elementary double-cover bound itself is standard (cf. Bergstrom et al., Remark 4.4); no priority claim.

For the five pairs, the second member has zero rational branch points, while the first has two or four. Any second-member curve with eight rational points over F3 rules out the first member, whose maximum is six or four respectively. Moreover for the last pair (1,1,2,8) versus (4,8), B_2 is 4 versus 0. A second-member example with N_1=6 and N_2=20 passes the base-field test for the first member but violates its extension-field bound N_2<=16. Hence a base-field trace check is not sufficient even for this limited arithmetic exclusion. A separate control passes both necessary tests; this does not assert realization by the alternative type.

## Executed exact validation
Python 3.13.5 with SymPy (Rust compiler absent on PATH). Deterministic factor search provided candidate polynomials; the following separate fixed-fixture verifier was executed. It verifies monicity, degree, squarefreeness, factor irreducibility and branch partition; enumerates every affine pair over F3 and F9=F3[i], i^2=-1; includes the two rational points at infinity for each monic even-degree model; checks the branch-root count against the factor partition and verifies both actual and alternative bounds. No Jacobian group arithmetic.

```python
from itertools import product
from sympy import Poly, symbols, gcd
x=symbols('x'); q=3
rows=[
 ((1,1,4,4),(2,4,4),x**10-x**8+x**6-x**4+1,1),
 ((1,1,8),(2,8),x**10-x**9+x**5+x**4+x**2+1,1),
 ((1,1,1,1,4,4),(2,2,4,4),x**12-x**11+x**10+x**8-x**6+x**5-x**4+x**3-x**2-x+1,1),
 ((1,1,1,1,8),(2,2,8),x**12-x**11-x**10+x**9-x**8-x**7-x**6+x**5-x**4+1,1),
 ((1,1,2,8),(4,8),x**12+x**11-x**10-x**9+x**7+x**6+x**5+x**4+x**3+x**2+1,1),
 ((1,1,2,8),(4,8),x**12-x**11+x**10-x**9+x**7-x**5-x**4+x**3+x**2+1,2),
 ((1,1,4,4),(2,4,4),x**10+x**9+x**5+x+1,None),
]
F=list(product(range(3),repeat=2))
def mul(a,b):return ((a[0]*b[0]-a[1]*b[1])%3,(a[0]*b[1]+a[1]*b[0])%3)
def ev(f,t):
 a=(0,0)
 for c in f.all_coeffs():
  u,v=mul(a,t);a=((u+int(c))%3,v)
 return a
def bound(t,r):
 b=sum(d for d in t if r%d==0)
 return b,2*(3**r+1)-b
def fits(n,t,r):
 lo,hi=bound(t,r)
 return lo<=n<=hi and (n-lo)%2==0
for a,b,expr,first in rows:
 f=Poly(expr,x,modulus=q)
 assert f.is_monic and f.degree()==sum(b)==sum(a) and gcd(f,f.diff()).degree()==0
 fac=f.factor_list()[1]
 assert all(e==1 and h.is_irreducible for h,e in fac)
 assert tuple(sorted(h.degree() for h,e in fac))==b
 ns=[]
 for r,K in [(1,[(i,0) for i in range(3)]),(2,F)]:
  n=2+sum(mul(y,y)==ev(f,t) for t in K for y in K)
  assert fits(n,b,r)
  assert sum(ev(f,t)==(0,0) for t in K)==bound(b,r)[0]
  ns.append(n)
 rejected=[r for r,n in enumerate(ns,1) if not fits(n,a,r)]
 assert (min(rejected) if rejected else None)==first
 print(b,ns,rejected)
print('7 fixtures; 14 extension counts; 630 affine pair evaluations')
```

Observed output:
```
(2, 4, 4) [8, 18] [1]
(2, 8) [8, 14] [1]
(2, 2, 4, 4) [8, 12] [1]
(2, 2, 8) [8, 12] [1]
(4, 8) [8, 16] [1]
(4, 8) [6, 20] [2]
(2, 4, 4) [4, 18] []
7 fixtures; 14 extension counts; 630 affine pair evaluations
```
All assertions passed. Counts are exact, not timing or random-curve statistics. The first two counts alone prove exclusion of matching full zeta functions for the six specific examples; no full Weil polynomial or higher extension counts computed.

## Literature reviewed December 1, 2026
- Bergstrom, Howe, Lorenzo Garcia, Ritzenthaler, published online September 28, 2023: https://www.cambridge.org/core/journals/mathematical-proceedings-of-the-cambridge-philosophical-society/article/lower-bounds-on-the-maximal-number-of-rational-points-on-curves-over-finite-fields/F9CC36230910B12384D95C90CB8DFF4D . Original HTML Section 4, Remark 4.2 and 4.4 inspected; double-cover rational-point restrictions and extreme counts. The use here is the explicit branch-partition exclusion for the previous five pairs, not a new general point-count bound.
- Diem 2006, https://arxiv.org/abs/math/0606607 : original abstract, fixed genus >=2, bounded-degree plane model, cyclic degree-zero class group, expected soft-O(q^(2-2/g)).
- Diem 2011, https://doi.org/10.1090/S0025-5718-2010-02281-1 : general fixed-genus expected soft-O(q^(2-2/g)); author abstract reproduced in indexed results (publisher DOI access failed this run, full proof not reread). Genus 2,3,4,5 exponents 1,4/3,3/2,8/5.
- Diem 2012, https://numdam.org/articles/10.5802/jtnb.815/ : original abstract, nonhyperelliptic genus-three quartic expected soft-O(q); separate fixed plane-degree theorem assumes distinct completely split rational line section. These are algorithmic upper bounds with hypotheses, not hardness lower bounds, practical costs or claims about arbitrary concrete subgroups.
- Barbulescu, Barcau, Pasol, Turcas, January 23, 2026, https://arxiv.org/abs/2601.17142 : author abstract concerns Mordell-Weil rank of genus-two Jacobians over Q and quantum implications, not a new classical finite-field fixed-genus index-calculus theorem.
- Bounded fresh searches for fixed-genus Jacobian index calculus did not identify a new applicable classical complexity result. Not an exhaustive novelty claim.

## Evidence labels and limitations
- Proven: necessary double-cover arithmetic bounds and exclusion of alternative branch type at the observed point counts.
- Exact empirical observations: seven fixed synthetic smooth models, fourteen counts, 630 affine pair evaluations, five base-field exclusions, one extension-only exclusion, one non-excluding control.
- Negative result: abstract conjugate lift fibers do not guarantee that a particular realized Weil polynomial is compatible with both branch types. This does not disprove the preceding abstract fiber theorem or establish that all realized Weil polynomials separate them.
- Untested: equality of full zeta functions between actual curves for these five pairs, distribution over larger fields, exhaustive curve census, external replication and repository CI. No conjecture, new DLP complexity bound, key or automatic merge.
