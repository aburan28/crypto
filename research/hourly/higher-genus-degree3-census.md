# Higher-genus index calculus: degree-three representation census (run 5)

## Scope
Read the main charter and four previous notes (regime-audit, rational-support, nonbranch-support, degree2-census). PRs #6206, #6221, #6252, #6277 and #6300 are confirmed merged. Bounded PR searches for higher-genus, reduced/zeta, and degree-three/reduced/census found related work but no duplicate of this specific representation census. This extends run 4 to degree three and tests the genus-two boundary. No deployed parameters, keys, group arithmetic, solver or benchmark.

## Published context
- Diem (2006), https://arxiv.org/abs/math/0606607 : expected soft-O(q^(2-2/g)) for fixed g>=2, bounded-degree plane model, cyclic degree-zero class group. Exponents for g=2,3,4,5 are 1,4/3,3/2,8/5 respectively. Upper bounds under hypotheses, not lower bounds or finite-size estimates.
- Diem (2012), https://doi.org/10.5802/jtnb.815 : expected soft-O(q) for nonhyperelliptic genus-three plane quartics; the more general fixed plane-degree theorem has a completely split distinct rational line-section hypothesis. Not applicable merely because the genus equals three.
- Falcone and Filippone (2024), https://doi.org/10.1007/s12095-024-00713-2 : Section 1, Remark 1, gives the unique reduced representation with rational Weierstrass point at infinity. Filippone's subsequent erratum https://doi.org/10.1007/s12095-024-00748-5 corrects Corollary 3, not the representation fact used here.
- Recent literature check: Pizarro-Madariaga and Riquelme (2026-09-02), https://arxiv.org/abs/2609.03171 concerns Frobenius orbits of torsion in genus three and point counting; it does not establish an index-calculus complexity improvement. Bounded recent arXiv/ePrint search did not identify a new applicable bound. Source inspection: original abstracts, publisher Section 1, erratum abstract; not a full proof audit.

## Proof: degree-three counts and the genus boundary
Let C/F_q be smooth with y^2=f(x), squarefree f of degree 2g+1, odd characteristic, g>=2, unique rational point O at infinity. Let N_j=#C(F_(q^j)), A=N_1-1, B_2=(N_2-N_1)/2, B_3=(N_3-N_1)/3. These are the numbers of affine closed points of degrees 1,2,3 by orbit counting. Let s,r,i count the split, ramified and inert rational finite x-fibers, so s+r+i=q.

All rational affine effective divisors of degree three have closed-point degree partitions 1+1+1, 1+2, or 3, with counts binom(A+2,3), A B_2, B_3. A divisor is semireduced if it contains no full vertical fiber (including twice a ramification point). At degree three at most one full geometric fiber can be contained, since two distinct fibers have total degree four; a full fiber contained in a rational divisor must therefore be rational. Subtracting it leaves one rational affine point. Conversely adding a rational full fiber to any such point gives a unique excluded divisor. A split or ramified fiber contributes an exclusion in the first partition, and an inert fiber in the second. No degree-three closed point can be a full vertical fiber.

Consequently the exact semireduced counts by partition are
- 1+1+1: binom(A+2,3) - A(s+r).
- 1+2: A(B_2-i).
- 3: B_3.
Their sum is binom(A+2,3)+A B_2+B_3-q A.

For g>=3 these are also counts of unique reduced representatives of classes D-3O. For g=2 the same semireduced counts hold but none is a degree-three reduced representative: the canonical degree is at most two. This distinction is independent of any relation sampling model. The degree-three formula is an elementary counting argument, not a novelty claim.

## Executed validation
Python 3 and SymPy 1.14.0, rustc unavailable. Two routes: exact field point counts in F3/F9/F27 and direct enumeration of degree-three Mumford congruences. Same four squarefree teaching polynomials as runs 3/4.

| g | N1 | N2 | N3 | 1+1+1 | 1+2 | 3 | Total | Interpretation |
|---|---:|---:|---:|---:|---:|---:|---:|---|
|2|7|15|19|38|24|4|66|semireduced only|
|3|4|10|46|4|6|14|24|reduced|
|4|7|19|28|38|36|7|81|reduced|
|5|3|15|24|2|8|7|17|reduced|

All assertions passed across 2,916 candidate polynomial pairs (729 per curve). The field-count implementation uses a square-value histogram over each extension, not a relation sampler. The genus-two row is a negative control for confusing semireduced and reduced degree. Do not sum its 66 with lower-degree classes to count a Jacobian.

Executed reproduction:
```python
from itertools import product
from math import comb
from sympy import Poly, symbols, gcd
x=symbols('x'); P=lambda a:Poly(a,x,modulus=3)
def count(f,h):
    F=list(product(range(3),repeat=h.degree()))
    def pol(a): return P(sum(c*x**j for j,c in enumerate(a)))
    elems=[pol(a) for a in F]
    sq={}
    for a in elems:
        k=(a*a).rem(h).as_expr(); sq[k]=sq.get(k,0)+1
    return 1+sum(sq.get(f.compose(a).rem(h).as_expr(),0) for a in elems)
fs=[x**5-x+1,x**7+x+1,x**9-x+1,x**11+x*x+x-1]
for g,expr in enumerate(fs,2):
    f=P(expr); assert gcd(f,f.diff())==P(1)
    hs=[P(x),P(x*x+1),P(x**3-x-1)]
    assert all(h.is_irreducible for h in hs)
    n1,n2,n3=[count(f,h) for h in hs]; A=n1-1
    vals=[int(f.eval(a))%3 for a in range(3)]
    s,r,i=[vals.count(k) for k in (1,0,2)]
    assert (n2-n1)%2==0 and (n3-n1)%3==0
    B2=(n2-n1)//2; B3=(n3-n1)//3
    expected=[comb(A+2,3)-A*(s+r), A*(B2-i), B3]
    got=[0,0,0]
    for c in product(range(3),repeat=3):
        u=P(x**3+sum(a*x**j for j,a in enumerate(c)))
        ds=sorted(d.degree() for d,e in u.factor_list()[1] for _ in range(e))
        k={(1,1,1):0,(1,2):1,(3,):2}[tuple(ds)]
        for a in product(range(3),repeat=3):
            v=P(sum(b*x**j for j,b in enumerate(a)))
            if (f-v*v).rem(u).is_zero:
                assert gcd(gcd(u,u.diff()),v)==P(1)
                got[k]+=1
    assert got==expected
    print(g,n1,n2,n3,got,sum(got), 'reduced' if g>=3 else 'semireduced only')
```

## Evidence and limitations
- Proven: degree-three partition identities; applicability to unique reduced classes requires g>=3.
- Exact observation: the two counting routes agree in all four synthetic cases.
- Negative result: a valid semireduced Mumford congruence of degree three does not guarantee a reduced degree-three class in genus two.
- Untested: higher degrees, non-odd-degree models, characteristic two, subgroup membership, distributions of sampled classes and running time. No conjecture, performance improvement or new index-calculus complexity bound. No repository CI executed.
