# Higher-genus representation audit: squarefree support profiles (run 10)

## Scope
Read the main charter and reviewed the preceding research notes through #6385, confirmed merged. A bounded search for higher-genus squarefree profiles found related work but no duplicate of this counting argument. This is a representation consistency note only, not a relation sampler, solver, or performance study.

## Literature
- Diem (2006), https://arxiv.org/abs/math/0606607 : expected soft-O(q^(2-2/g)) for fixed g>=2, bounded-degree plane model and cyclic degree-zero class group. For g=2,3,4,5 the exponents are 1,4/3,3/2,8/5. These are upper bounds under hypotheses, not lower bounds.
- Diem (2012), https://doi.org/10.5802/jtnb.815 : expected soft-O(q) for nonhyperelliptic genus-three plane quartics; the separate plane-degree theorem requires a distinct completely split rational line section. Neither theorem's group/model hypotheses are established by the experiments below.
- Falcone and Filippone (2024), https://doi.org/10.1007/s12095-024-00713-2 : Section 1 gives reduced Mumford representations for the odd-degree model. Used only for representation uniqueness and the cutoff.
- Recent publication update: Pizarro-Madariaga and Riquelme, published 28 September 2026, https://doi.org/10.69763/polyjmath.4.10 (preprint https://arxiv.org/abs/2609.03171). The paper concerns fields of definition of torsion and point counting, not a new classical index calculus complexity theorem. Author and publisher abstracts inspected; bounded recent search, not an exhaustive survey or full proof audit.

## Proof: squarefree support refinement
Use the hypotheses and notation of run 9: smooth odd-degree hyperelliptic model y^2=f(x), odd q, rational Weierstrass infinity. Write s_j,r_j,i_j for the split, ramified, inert finite degree-j base places; L_j=2s_j+r_j. Let H be the ordinary semireduced partition series of run 9 and S its restriction to divisors whose geometric support has no multiplicities. The degree of z_j is j.

At a split place a squarefree semireduced divisor chooses neither side or one of two sides once. At a ramified place it chooses zero or one copy. At an inert place Frobenius forces a full fiber, so no selection is possible. Consequently

S(z) = product_j (1+2z_j)^s_j (1+z_j)^r_j.

Through weight g these count canonical reduced representatives with squarefree u. They are not counts of arbitrary effective squarefree divisors on the curve: the no-full-fiber condition still applies.

The constant and linear coefficients at each j are 1 and L_j. As in run 9, the ordinary zeta function and r_j for j<=floor(g/2) determine all L_j through g: recover affine closed-point counts c_j by orbit inversion, then L_j=c_j-[j even]i_(j/2), s_j=(L_j-r_j)/2, i_j=b_j-s_j-r_j, where b_j counts base places. For j>floor(g/2) only the linear term is needed. Thus the same information suffices for the squarefree histogram.

Write S(j,j) for the coefficient of z_j^2. Counting two selections from distinct base places gives S(j,j)= (L_j^2-4s_j-r_j)/2 = (L_j^2-2L_j+r_j)/2. Hence

r_j = 2 S(j,j)-S(j)^2+2 S(j),  for 2j<=g.
H(j,j)-S(j,j)=2s_j=L_j-r_j.

The latter difference consists exactly of double copies of either nonbranch closed point over a split base place. This recovers the low-degree ramification counts independently using squarefree profiles alone. In particular dropping repeated support changes the counts unless the relevant split-place count vanishes. No computational hardness inference follows. This is an elementary counting consequence, not a literature-wide novelty claim.

## Executed synthetic validation
Reused the four teaching polynomials from run 2, f=(x^2+1)h over F3. Fresh extension-field point counts and direct enumeration of monic u and deg v<deg u were performed; no earlier point counts reused. Each candidate satisfying u|(f-v^2) was classified by factor degrees of u, with a separate squarefree count. All four squarefree histograms matched the formula, and all six low-degree recovery checks and six difference checks passed. This closes the nonzero quadratic ramification fixture gap for genera 4 and 5 in the squarefree refinement and verifies the corresponding ordinary degree-(2,2) difference.

|g|h|N_1,...,N_g|low r|all reduced|squarefree reduced|H(2,2)|S(2,2)|candidate pairs|
|---|---|---|---|---:|---:|---:|---:|---:|
|2|x^3+x+1|6,10|1|20|16|n/a|n/a|90|
|3|x^5+1|6,12,42|1|68|48|n/a|n/a|819|
|4|x^7+1|6,12,42,96|1,1|216|154|4|2|7380|
|5|x^9+x|4,16,28,72,244|1,1|336|260|12|8|66429|

Total candidate pairs: 74718. Counts include the empty divisor. Local Python 3.13.5, SymPy 1.14.0; rustc not on PATH.

Reproduction (executed):
```python
from itertools import product
from collections import Counter
from math import comb
from sympy import Poly, symbols, gcd
x=symbols('x'); q=3
P=lambda a:Poly(a,x,modulus=q)
def rem(a,u):
    a=list(a); d=len(u)-1
    for j in range(len(a)-1,d-1,-1):
        c=a[j]%q
        for i in range(d): a[j-d+i]-=c*u[i]
    return tuple(z%q for z in a[:d])+(0,)*max(0,d-len(a))
def mul(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,v in enumerate(a):
        for j,w in enumerate(b): c[i+j]+=v*w
    return c
def pointcount(f,d):
    es=list(product(range(q),repeat=d))
    h=next(c+(1,) for c in es if P(sum(a*x**j for j,a in enumerate(c))+x**d).is_irreducible)
    sq=Counter(rem(mul(a,a),h) for a in es)
    def ev(a):
        b=(0,)*d
        for c in reversed(f):
            z=mul(b,a); z[0]+=c; b=rem(z,h)
        return b
    return 1+sum(sq[ev(a)] for a in es)
def direct(f,g):
    H=Counter({():1}); S=Counter({():1}); n=0
    for d in range(1,g+1):
        es=list(product(range(q),repeat=d)); sq=[mul(v,v) for v in es]
        for c in es:
            u=c+(1,); target=rem(f,u)
            hits=sum(rem(a,u)==target for a in sq); n+=len(es)
            if not hits: continue
            factors=P(sum(a*x**j for j,a in enumerate(u))).factor_list()[1]
            part=tuple(sorted(h.degree() for h,e in factors for _ in range(e)))
            H[part]+=hits
            if all(e==1 for _,e in factors): S[part]+=hits
    return H,S,n
def predict(ns,r,g):
    b=[0]*(g+1); c=b.copy(); L=b.copy(); s=b.copy(); i=b.copy()
    H=Counter({():1})
    for j in range(1,g+1):
        b[j]=(q**j-sum(k*b[k] for k in range(1,j) if j%k==0))//j
        c[j]=(ns[j-1]-1-sum(k*c[k] for k in range(1,j) if j%k==0))//j
        L[j]=c[j]-(i[j//2] if j%2==0 else 0)
        if 2*j<=g:
            assert (L[j]-r[j])%2==0
            s[j]=(L[j]-r[j])//2; i[j]=b[j]-s[j]-r[j]
            assert min(s[j],i[j])>=0
        nxt=Counter()
        for part,v in H.items():
            for k in range((g-sum(part))//j+1):
                if 2*j>g: a=1 if k==0 else L[j]
                else: a=sum(comb(s[j],l)*2**l*comb(r[j],k-l) for l in range(k+1) if l<=s[j] and k-l<=r[j])
                if a: nxt[part+(j,)*k]+=v*a
        H=nxt
    return H,L
for g,h in enumerate([x**3+x+1,x**5+1,x**7+1,x**9+x],2):
    F=P((x*x+1)*h); assert F.degree()==2*g+1 and gcd(F,F.diff())==P(1)
    f=tuple(reversed([int(a)%q for a in F.all_coeffs()])); ns=[pointcount(f,j) for j in range(1,g+1)]
    r=[0]*(g+1)
    for a,e in F.factor_list()[1]:
        assert e==1
        if 2*a.degree()<=g:r[a.degree()]+=1
    H,S,n=direct(f,g); pred,L=predict(ns,r,g); assert S==pred
    for j in range(1,g//2+1):
        assert 2*S[(j,j)]-L[j]**2+2*L[j]==r[j]
        assert H[(j,j)]-S[(j,j)]==L[j]-r[j]
    print(g,ns,r[1:g//2+1],sum(H.values()),sum(S.values()),H[(2,2)],S[(2,2)],n)
```

## Evidence and limits
- Proven: squarefree generating series, zeta plus low-degree ramification sufficiency, recovery and two-part difference.
- Exact observations: four synthetic models and 14 fresh extension-field point counts, six recovery and six difference checks; all passed. Nonzero quadratic ramification in both genus-four and genus-five fixtures.
- Negative result: squarefree and multiplicity-inclusive histograms cannot in general be substituted for one another.
- Untested: characteristic two, even-degree models, independent replay, CI, subgroup distributions, relation independence and computational costs. No conjecture, speedup, deployed curve, real key, or group arithmetic.
