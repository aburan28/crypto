# Higher-genus representation audit: ramification sufficiency (run 9)

## Scope and provenance
Read the main charter and eight previous results (regime-audit, rational-support, nonbranch-support, degree2-census, degree3-census, generating-series, profile-reciprocity, zeta-support-ambiguity). Initial #6206 and preceding #6382 are confirmed merged. Bounded PR searches for higher-genus and ramification found related benchmarks but no duplicate of this specific note. This is a representation consistency result for synthetic curves only.

## Published context
- Diem (2006), https://arxiv.org/abs/math/0606607 : fixed genus g>=2, bounded-degree plane model, cyclic degree-zero class group, expected soft-O(q^(2-2/g)). Exponents for genera 2,3,4,5 are 1,4/3,3/2,8/5. These are upper bounds under hypotheses, not concrete estimates or lower bounds.
- Diem (2012), https://jtnb.centre-mersenne.org/articles/10.5802/jtnb.815/ : expected soft-O(q) for nonhyperelliptic genus-three plane quartics; separate plane-degree theorem has a distinct completely split rational line-section hypothesis.
- Falcone and Filippone (2024), https://doi.org/10.1007/s12095-024-00713-2 : Section 1, Remark 1 establishes the unique reduced representation and polynomial congruence in the odd-degree model.
- Bounded recent arXiv/ePrint search for finite-field Jacobian index calculus returned older specialized papers, not a verified new general complexity bound. The Diem author abstracts and representation section were inspected directly; no full proof audit or exhaustive novelty claim.

## Proof: exact extra information required for support-degree partitions
Let C/F_q be smooth with odd q, y^2=f(x), f squarefree of degree 2g+1 and rational Weierstrass infinity. Let H(partition) count rational semireduced affine divisors of the given closed-point degree partition, with multiplicities counted as repeated parts. Through total degree g these are canonical reduced representatives, by uniqueness. Distinguish the closed-point partition from a partition into distinct geometric points.

For each j>=1 let b_j be the number of finite degree-j closed points of the x-line, c_j the number of affine degree-j closed points of C, and s_j,r_j,i_j the numbers of split, ramified and inert degree-j base places. The ordinary zeta function determines c_j; b_j is determined by q. Explicitly q^n=sum_(j|n) j*b_j and N_n-1=sum_(j|n) j*c_j. The r_j are counts of irreducible factors of f of degree j.

Over a split base place there are two closed points of degree j, over a ramified place one of degree j, and over an inert place one of degree 2j. Therefore
  b_j=s_j+r_j+i_j,
  L_j=c_j-[j even] i_(j/2)=2s_j+r_j.
With r_j given, these determine s_j=(L_j-r_j)/2 and i_j=b_j-s_j-r_j recursively.

A semireduced divisor contains no full vertical geometric fiber. At a split place one can choose neither or one side with any positive multiplicity; at a ramified place at most one copy; at an inert place no copies (Frobenius forces both geometric sides). The multivariate generating series is consequently
  H(z)=product_(j>=1) (1+z_j)^(s_j+r_j)/(1-z_j)^s_j,
where z_j has weight j. The coefficient of product z_j^m_j counts precisely the partition with m_j parts j. Equivalently the local coefficient for multiplicity k is sum_(l=0)^min(k,s_j+r_j) binom(s_j+r_j,l) binom(s_j+k-l-1,k-l), interpreting the second factor as [k=l] if s_j=0. This is a formal weighted series; each degree involves finitely many terms.

**Sufficiency through the reduced cutoff:** only r_1,...,r_floor(g/2) are required in addition to the ordinary zeta function to determine the entire support-degree partition histogram through weight g. For j<=floor(g/2), reconstruct s_j,i_j recursively as above. For larger j, the local factor contributes only its constant and linear terms, 1+L_j*z_j; L_j uses i_(j/2) only if j is even, already reconstructed at a lower index. No larger ramification counts are needed.

**Necessity / recovery:** write H(j) for the count in the one-part partition (j) and H(j,j) for the two-part partition (j,j). Then H(j)=L_j and
  H(j,j)=binom(L_j+1,2)-(s_j+r_j)=(L_j^2-r_j)/2.
Hence r_j=H(j)^2-2*H(j,j) for 2j<=g. In particular, among models with the same ordinary zeta function, equality of the entire reduced support-degree partition histogram is equivalent to equality of those low-degree ramification counts. This does not assert that all possible ramification vectors occur for each zeta function, or that these counts are independent invariants.

For genera 2 and 3 only rational finite branch counts are needed; for genera 4 and 5, also quadratic branch-place counts are needed. This explains the exact information missing from the preceding genus-two counterexample and generalizes the earlier rational-support-only generating series. The unrestricted all-degree partition series requires the whole ramification profile. This proof is elementary; no literature-wide novelty or computational improvement claimed.

## Executed synthetic validation
Six squarefree models over F3 (four earlier teaching curves, plus both members of the preceding genus-two counterexample). Reused earlier exact extension-field point counts as inputs; extracted only the low-degree factor counts of f. Independently enumerated all monic u and all v with deg v<deg u for degrees 1..g, checked the congruence by coefficient reduction, and classified successful pairs by the factor-degree partition of u. Squarefreeness excludes repeated branch support. No group arithmetic or key computation.

| g | f | low r | total reduced classes | H(1,1) | H(2,2), if within cutoff |
|---|---|---|---:|---:|---:|
|2|x^5-x+1|0|29|18|n/a|
|3|x^7+x+1|1|34|4|n/a|
|4|x^9-x+1|0,0|364|18|18|
|5|x^11+x^2+x-1|0,0|220|2|8|
|2|x^5-x^4+x^2+x|1|8|4|n/a|
|2|x^5-x^4+x^3+x^2+x|3|8|3|n/a|

All six complete partition-histogram comparisons and eight low-degree ramification recovery checks passed; 74,898 candidate Mumford pairs. The reused point counts were not freshly enumerated this iteration. Executed Python with SymPy 1.14.0; rustc was not on PATH.

Reproduction (executed, using the truncated ramification input):
```python
from itertools import product
from collections import Counter
from math import comb
from sympy import Poly, symbols, gcd
x=symbols('x'); q=3
P=lambda a:Poly(a,x,modulus=q)
models=[(x**5-x+1,[7,15]),(x**7+x+1,[4,10,46]),
        (x**9-x+1,[7,19,28,91]),
        (x**11+x*x+x-1,[3,15,24,91,203]),
        (x**5-x**4+x*x+x,[4,6]),(x**5-x**4+x**3+x*x+x,[4,6])]
def rem(a,u):
    a=list(a); d=len(u)-1
    for j in range(len(a)-1,d-1,-1):
        c=a[j]%q
        for i in range(d): a[j-d+i]-=c*u[i]
    return tuple(z%q for z in a[:d])+(0,)*max(0,d-len(a))
def direct(f,d):
    cs=list(product(range(q),repeat=d)); squares=[]
    for v in cs:
        a=[0]*(2*d-1)
        for i,b in enumerate(v):
            for j,c in enumerate(v): a[i+j]+=b*c
        squares.append(a)
    counts=Counter()
    for c in cs:
        u=c+(1,); target=rem(f,u)
        n=sum(rem(a,u)==target for a in squares)
        if n:
            part=tuple(sorted(h.degree() for h,e in P(sum(a*x**j for j,a in enumerate(u))).factor_list()[1] for _ in range(e)))
            counts[part]+=n
    return counts
def predicted(ns,r,g):
    b=[0]*(g+1); c=b.copy(); s=b.copy(); i=b.copy(); L=b.copy()
    for j in range(1,g+1):
        b[j]=(q**j-sum(k*b[k] for k in range(1,j) if j%k==0))//j
        c[j]=(ns[j-1]-1-sum(k*c[k] for k in range(1,j) if j%k==0))//j
        L[j]=c[j]-(i[j//2] if j%2==0 else 0)
        if 2*j<=g:
            assert (L[j]-r[j])%2==0
            s[j]=(L[j]-r[j])//2; i[j]=b[j]-s[j]-r[j]
            assert min(s[j],i[j])>=0
    h=Counter({():1})
    for j in range(1,g+1):
        nxt=Counter()
        for part,v in h.items():
            for k in range((g-sum(part))//j+1):
                if 2*j>g: a=1 if k==0 else L[j]
                else: a=sum(comb(s[j]+r[j],l)*(comb(s[j]+k-l-1,k-l) if s[j] else int(k==l)) for l in range(min(k,s[j]+r[j])+1))
                if a: nxt[part+(j,)*k]+=v*a
        h=nxt
    return h,L
checks=0; candidates=0
for expr,ns in models:
    f=P(expr); g=len(ns); assert f.degree()==2*g+1 and gcd(f,f.diff())==P(1)
    r=[0]*(g+1)
    for h,e in f.factor_list()[1]:
        assert e==1
        if 2*h.degree()<=g:r[h.degree()]+=1
    pred,L=predicted(ns,r,g); actual=Counter({():1})
    for d in range(1,g+1):
        actual.update(direct(list(reversed([int(c)%q for c in f.all_coeffs()])),d)); candidates+=q**(2*d)
    assert pred==actual
    for j in range(1,g//2+1):
        assert actual[(j,)]**2-2*actual[(j,j)]==r[j]; checks+=1
    print(g,str(expr), 'low r=',r[1:g//2+1], 'partition histogram=',sorted(actual.items()),'total=',sum(actual.values()))
print('models',len(models),'recovery checks',checks,'candidate pairs',candidates)
```

## Evidence labels and limitations
- Proven: the multivariate counting identity and equivalence at fixed zeta function under the stated odd-degree hypotheses.
- Exact observation: all six synthetic model comparisons and eight recovery checks passed. All low-degree quadratic ramification counts in these fixtures are zero; nonzero quadratic ramification is covered by the proof but not independently tested here.
- Negative result: ramification counts above floor(g/2) cannot add information to these canonical partition histograms once the zeta function and low-degree counts are fixed.
- Untested: even-degree models, characteristic two, nonzero low-degree quadratic ramification fixtures, within-class or subgroup distributions, relation independence, timings, independent replay and repository CI. No conjecture, new complexity bound, deployed curve, real key, or solver.
