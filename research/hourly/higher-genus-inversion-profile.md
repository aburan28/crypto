# Higher-genus representation audit: inversion orbit ambiguity (run 11)

## Scope and provenance
Read main charter and reviewed the ten previous notes through squarefree-profile (#6390). Initial #6206 and #6390 confirmed merged. Bounded PR title searches for higher-genus and inversion found no duplicate of this particular witness. This note concerns representation consistency on F3 teaching models only; no deployed targets, real keys, group arithmetic, solver or performance study.

## Literature
- Diem (2006), https://arxiv.org/abs/math/0606607 : expected soft-O(q^(2-2/g)) for fixed genus g>=2, bounded-degree plane model and cyclic degree-zero class group. Exponents at g=2,3,4,5 are 1,4/3,3/2,8/5. These are upper bounds under hypotheses, not lower bounds or concrete costs.
- Diem (2012), https://doi.org/10.5802/jtnb.815 : expected soft-O(q) for nonhyperelliptic genus-three plane quartics; the separate plane-degree result requires a distinct completely split rational line section.
- Falcone and Filippone (2024), https://doi.org/10.1007/s12095-024-00713-2 : Section 1, Remark 1, gives reduced representation and uniqueness for the model used here.
- 2-Selmer parity for hyperelliptic curves in quadratic extensions, https://doi.org/10.1112/plms.12565 : Section 5, Lemma 5.3, states rational 2-torsion dimension in terms of branch factors (with infinity included in their convention).
- On the L-polynomials of curves over finite fields, https://doi.org/10.1017/prm.2025.7 : Lemmas 5.2–5.3 give the standard branch-point description and characteristic polynomial of Frobenius on 2-torsion. A cycle of length four and two cycles of length two have the same characteristic polynomial in characteristic two, but different fixed-space dimensions.
- Bounded recent search: Pizarro-Madariaga and Riquelme, https://doi.org/10.69763/polyjmath.4.10 , published 28 September 2026, concerns torsion fields and point counting rather than a new classical DLP complexity result. No new applicable general bound established by this search. Source inspection at author abstracts and the cited representation/torsion sections, not a complete independent proof audit.

## Proof: inversion fixed-point histogram
Let C/F_q be smooth, y^2=f(x), odd q, squarefree f of degree 2g+1, and rational Weierstrass infinity O. Retain H and S (ordinary and squarefree reduced support-partition counts) of runs 9 and 10. Inversion on J(F_q) sends a canonical Mumford pair (u,v) to (u,-v): the hyperelliptic conjugate divisor added to the original is a sum of principal vertical divisors. By uniqueness of reduced representation and odd characteristic, the class is fixed exactly when v=0. Then u divides f, and squarefreeness of f implies squarefreeness of u. Conversely any monic divisor u of f of degree <=g gives such a reduced class.

Let r_j count degree-j irreducible factors of f. The fixed-point partition histogram T is given through weight g by
    T(z) = product_j (1+z_j)^r_j,
where weight(z_j)=j and higher weight terms are discarded. In particular T((j))=r_j for j<=g. Each subset of irreducible factors has a unique complement; because total degree 2g+1 is odd, exactly one member of each complementary pair has degree <=g. Thus |J(F_q)[2]|=2^(r-1), where r=sum r_j. This recovers the classical torsion count without claiming it is new. For each partition lambda, inversion preserves the partition and the squarefree flag, so the numbers of inversion orbits are (H(lambda)+T(lambda))/2 and (S(lambda)+T(lambda))/2, respectively. In particular H(lambda) and S(lambda) each have the parity of T(lambda).

## Negative result: even both histograms together lose inversion information
The following smooth synthetic genus-two models over F3 share the entire ordinary zeta function and BOTH canonical support histograms but have different inversion fixed-point counts:
    A: f=x^5-x^4+x^3+x, factor degrees (1,4)
    B: f=x^5+x^4+x^2-x, factor degrees (1,2,2).
Both have N1=2 and N2=10. By Newton identities the first two Frobenius power sums are 2 and 0, hence the numerator P(t)=1-2t+2t^2-6t^3+9t^4, using the reciprocal symmetry in genus two. P(1)=4. Both have r1=1 and identical H and S, consistent with runs 9–10. But A has two inversion fixed classes and B has four. Their rational Jacobian groups of order four therefore have different structures (cyclic versus elementary abelian). In particular neither identical zeta nor identical H and S guarantees equality of rational group structure or inversion orbit histograms. This concerns exact toy representation statistics, not a computational advantage.

| partition | H(A)=H(B) | S(A)=S(B) | T(A) | T(B) |
|---|---:|---:|---:|---:|
| empty |1|1|1|1|
|1|1|1|1|1|
|1+1|0|0|0|0|
|2|2|2|0|2|

## Executed validation
All 243 monic quintics over F3 examined; 162 squarefree coefficient models retained, 35 distinct (N1,N2,r1) buckets. Direct F3 and F9 point counts and polynomial factorization yielded the first collision above (not an isomorphism-class census). Exhaustive 182 candidate Mumford pairs, including both empty representatives, verified equal H and S and distinct T for the two witnesses. Separately 538 monic u candidates with v=0 checked the T formula across the four earlier run-10 models (g=2,3,4,5): 13,40,121,364 candidates; fixed counts 4,4,4,8, respectively. All assertions passed in Python 3.13.5/SymPy 1.14.0. Rust was not on PATH. The four latter fixtures test only the fixed-point slice, not all Mumford pairs.

Reproduction (executed; standalone Python):

```python
from itertools import product
from collections import defaultdict, Counter
from sympy import Poly, symbols
x=symbols('x'); p=3
F=list(product(range(3),repeat=2))
def add(a,b):return ((a[0]+b[0])%3,(a[1]+b[1])%3)
def mul(a,b):return ((a[0]*b[0]-a[1]*b[1])%3,(a[0]*b[1]+a[1]*b[0])%3)
def ev(c,a):
    z=(0,0)
    for b in reversed(c):z=add(mul(z,a),(b,0))
    return z
sq={a:sum(mul(b,b)==a for b in F) for a in F}
seen=defaultdict(dict); models=0; collisions=0; witness=None
for c in product(range(3),repeat=5):
    c=c+(1,); f=Poly(sum(b*x**j for j,b in enumerate(c)),x,modulus=3)
    if f.gcd(f.diff()).degree()!=0:continue
    models+=1
    ds=tuple(sorted(h.degree() for h,e in f.factor_list()[1]))
    n1=1+sum(sum(y*y%3==ev(c,(a,0))[0] for y in range(3)) for a in range(3))
    n2=1+sum(sq[ev(c,a)] for a in F)
    key=(n1,n2,ds.count(1)); bucket=seen[key]
    for other_d,other in bucket.items():
        if len(other_d)!=len(ds):
            collisions+=1
            if witness is None:witness=(key,other,(c,ds))
    bucket.setdefault(ds,(c,ds))
print('models',models,'buckets',len(seen),'different factor count pairs encountered',collisions,'witness',witness)
def census(f,g,all_v):
    H,S,T=Counter(),Counter(),Counter(); tries=0
    for d in range(g+1):
        for a in product(range(3),repeat=d):
            u=Poly(x**d+sum(b*x**j for j,b in enumerate(a)),x,modulus=3)
            factors=u.factor_list()[1]
            part=tuple(sorted(h.degree() for h,e in factors for _ in range(e)))
            for b in (product(range(3),repeat=d) if all_v else [(0,)*d]):
                v=Poly(sum(k*x**j for j,k in enumerate(b)),x,modulus=3); tries+=1
                if not (f-v*v).rem(u).is_zero:continue
                H[part]+=1
                if all(e==1 for h,e in factors):S[part]+=1
                if v.is_zero:T[part]+=1
    ds=[h.degree() for h,e in f.factor_list()[1]]
    pred=Counter(tuple(sorted(ds[i] for i,b in enumerate(mask) if b)) for mask in product((0,1),repeat=len(ds)) if sum(ds[i] for i,b in enumerate(mask) if b)<=g)
    assert T==pred and sum(T.values())==2**(len(ds)-1)
    return H,S,T,tries
w=[]
for c,ds in witness[1:]:
    f=Poly(sum(b*x**j for j,b in enumerate(c)),x,modulus=3)
    H,S,T,k=census(f,2,True); w.append((H,S,T))
    print('witness',f.as_expr(),ds,'H',dict(H),'S',dict(S),'fixed',dict(T),'tries',k)
assert w[0][:2]==w[1][:2] and w[0][2]!=w[1][2]
for g,h in enumerate([x**3+x+1,x**5+1,x**7+1,x**9+x],2):
    f=Poly((x*x+1)*h,x,modulus=3)
    assert f.gcd(f.diff()).degree()==0
    _,_,T,k=census(f,g,False)
    print('g',g,'degrees',sorted(h.degree() for h,e in f.factor_list()[1]),'fixed',sum(T.values()),'tries',k)
```

## Evidence and limitations
Proven: inversion fixed-point and orbit histogram formulas under the specified representation hypotheses, and exact counterexample to sufficiency of ordinary zeta plus both support histograms. Empirical observations: exhaustive bounded coefficient and congruence checks above, not asymptotics. Untested: independent replication, even-degree and characteristic-two models, analogous collisions in genera 3–5, repository CI, subgroup distributions, relation independence and computational costs. No new complexity bound, conjecture or cryptanalytic improvement claimed. No automatic merge requested.
