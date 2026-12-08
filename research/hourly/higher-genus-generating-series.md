# Higher-genus index calculus: all-degree representation generating series (run 6)

## Scope and prior work
Read main charter and the diffs of #6206, #6221, #6252, #6277, #6300 and #6328; all six are confirmed merged. Bounded PR searches for higher-genus, semireduced generating, divisor zeta census and higher-genus degree-four found no duplicate of this specific note; related census/transfer work exists. Extend the degree-two and degree-three counts to arbitrary semireduced degree, with a separate rational-support series. This is a defensive representation audit on teaching curves only, not a solver or relation-generation experiment.

## Published context
- Diem (2006), https://arxiv.org/abs/math/0606607 : expected soft-O(q^(2-2/g)) for fixed genus g>=2, a bounded-degree plane model and cyclic degree-zero class group. Exponents at g=2,3,4,5 are 1,4/3,3/2,8/5. These are upper bounds with hypotheses, not lower bounds or concrete costs.
- Diem (2012), https://jtnb.centre-mersenne.org/articles/10.5802/jtnb.815/ : expected soft-O(q) for nonhyperelliptic genus-three plane quartics. The separate fixed-plane-degree theorem requires a distinct completely split rational line section. The hyperelliptic models here do not establish those hypotheses.
- Falcone and Filippone (2024), https://doi.org/10.1007/s12095-024-00713-2 : reduced Mumford representation in the odd-degree model with rational Weierstrass infinity; used for the uniqueness and degree cutoff. The present counting argument does not depend on their Riemann–Roch basis formulas.
- Cornelissen (2013), https://doi.org/10.1073/pnas.1217710110 : ordinary zeta functions do not in general distinguish nonisomorphic curves; point counts and geometric structure are different information. This provides context, not the generating-series proof below.
- Recent adjacent work: Pizarro-Madariaga and Riquelme (2 September 2026), https://arxiv.org/abs/2609.03171 , concerns torsion fields and point counting, not a classical index-calculus complexity bound. A bounded recent search found no new applicable complexity theorem. Source inspection: author abstracts and publisher article, not full independent proof audits.

## Proof: all-degree counting identity
Let C/F_q be the smooth projective model of y^2=f(x), f squarefree of degree 2g+1, odd characteristic, with rational infinity O. Let E_d count all rational effective affine divisors of degree d and R_d count those containing no full geometric vertical fiber (semireduced). Set E_0=R_0=1 and negative indices to zero.

Every rational effective affine divisor decomposes uniquely as D = D_0 + pi^*B, where D_0 is semireduced and B is effective on A^1 over F_q. Indeed, at an unramified geometric fiber subtract the minimum of its two multiplicities, and at a ramified fiber subtract floor(m/2) copies of the doubled point. The multiplicities extracted are Frobenius invariant, so B is rational, and uniqueness is local. Since pi has degree two, deg(pi^*B)=2 deg B. Effective divisors of degree j on A^1 correspond bijectively to monic degree-j polynomials, of which there are q^j.

Writing E(t)=sum E_d t^d and R(t)=sum R_d t^d in formal power series, we have
E(t)=R(t)/(1-q t^2), hence R_d=E_d-q E_(d-2) for every d.
With N_j=#C(F_(q^j)), orbit counting gives E(t)=exp(sum_(j>=1) (N_j-1)t^j/j)=(1-t)Z_C(t).
Therefore
R(t)=(1-q t^2)(1-t)Z_C(t).
The coefficient recurrence d E_d=sum_(j=1)^d (N_j-1)E_(d-j) follows by formal differentiation.
For d<=g, R_d counts canonical reduced representatives by uniqueness; for d>g, it counts semireduced representatives only. In particular sum_(d=0)^g R_d=#J(F_q). The infinite series itself is not the generating polynomial of unique Jacobian classes.

## Proof: rational-support subseries
Write s,r,i for split, ramified and inert rational finite x-fibers. A semireduced divisor supported on rational affine points can choose no point or a positive multiplicity of one of the two points at a split fiber, no point or one point at a ramified fiber, and no points at an inert fiber. Thus its series is
S(t)=[(1+t)/(1-t)]^s (1+t)^r.
This counts support with multiplicities, not just distinct points. The coefficients of R(t)-S(t) count semireduced divisors with at least one nonrational closed point. The earlier degree-two and degree-three identities are special cases. Neither series describes sampling in an arbitrary subgroup or restricted factor base.

## Executed synthetic validation
Use the same four squarefree F3 curves as runs 3–5. Route A: extension-field point enumeration with a square-value histogram, then the coefficient recurrence. Route B: exhaustive monic u, deg v<deg u, exact congruence u | (f-v^2), using independent coefficient reduction; factor u to classify fully split support. For squarefree f the congruence excludes repeated ramified points (if a square factor h^2 of u divides f-v^2 and h divides v, then h^2 divides f, impossible). These pairs represent the semireduced affine divisors. Compare both counts for every degree 1..max(4,g).

| g | N1..Nm | R0..Rm | S0..Sm | sum R0..Rg | candidates |
|---|---|---|---|---:|---:|
|2|7,15,19,83|1,6,22,66,186|1,6,18,38,66|29|7380|
|3|4,10,46,82|1,3,6,24,72|1,3,4,4,4|34|7380|
|4|7,19,28,91|1,6,24,81,252|1,6,18,38,66|364|7380|
|5|3,15,24,91,203|1,2,6,17,50,144|1,2,2,2,2,2|220|66429|

All 17 paired count assertions passed; 88,569 candidate Mumford pairs in total. Degree four in genera two and three is deliberately retained as a semireduced-only negative control. The genus-five degree-five stratum has 2 fully split representatives among 144, not a universal genus-five estimate. Canonical class totals in the table follow from uniqueness; no independent group-order algorithm was run.

Executed reproduction (Python, SymPy 1.14.0; rustc not found on PATH):

```python
from itertools import product
from math import comb
from sympy import Poly, symbols, gcd
x=symbols('x'); P=lambda f:Poly(f,x,modulus=3)
fs=[x**5-x+1,x**7+x+1,x**9-x+1,x**11+x*x+x-1]
def pointcount(f,d):
    h=next(h for c in product(range(3),repeat=d)
           if (h:=P(x**d+sum(a*x**j for j,a in enumerate(c)))).is_irreducible)
    es=[P(sum(a*x**j for j,a in enumerate(c))) for c in product(range(3),repeat=d)]
    sq={}
    for a in es:
        k=(a*a).rem(h).as_expr(); sq[k]=sq.get(k,0)+1
    return 1+sum(sq.get(f.compose(a).rem(h).as_expr(),0) for a in es)
def rem(a,u):
    a=list(a); d=len(u)-1
    for j in range(len(a)-1,d-1,-1):
        c=a[j]%3
        for i in range(d): a[j-d+i]-=c*u[i]
    return tuple(z%3 for z in a[:d])+ (0,)*max(0,d-len(a))
def direct(f,d):
    cs=list(product(range(3),repeat=d)); sq=[]
    for v in cs:
        a=[0]*(2*d-1)
        for i,b in enumerate(v):
            for j,c in enumerate(v): a[i+j]+=b*c
        sq.append(a)
    total=split=0
    for c in cs:
        u=c+(1,); target=rem(f,u)
        n=sum(rem(a,u)==target for a in sq)
        total+=n
        if n and all(h.degree()==1 for h,e in P(x**d+sum(a*x**j for j,a in enumerate(c))).factor_list()[1]): split+=n
    return total,split
for g,expr in enumerate(fs,2):
    f=P(expr); assert gcd(f,f.diff())==P(1)
    m=max(4,g); ns=[pointcount(f,d) for d in range(1,m+1)]
    e=[1]
    for d in range(1,m+1):
        n=sum((ns[j-1]-1)*e[d-j] for j in range(1,d+1)); assert n%d==0; e.append(n//d)
    r=[e[d]-(3*e[d-2] if d>=2 else 0) for d in range(m+1)]
    vals=[int(f.eval(a))%3 for a in range(3)]; s=vals.count(1); b=vals.count(0)
    def split_count(d):
        return sum(comb(s+b,j)*(comb(s+d-j-1,d-j) if s else int(d==j)) for j in range(min(d,s+b)+1))
    for d in range(1,m+1):
        got=direct(list(reversed([int(c)%3 for c in f.all_coeffs()])),d)
        assert got==(r[d],split_count(d)),(g,d,got,r[d],split_count(d))
    print(g,ns,r,[split_count(d) for d in range(m+1)],sum(r[:g+1]),sum(3**(2*d) for d in range(1,m+1)))
```

## Evidence labels and limitations
- Proven: formal series identities and canonical degree cutoff in the stated model. Elementary counting, no novelty claim.
- Exact observation: all 17 comparisons agree on four teaching curves.
- Negative result: extending semireduced counts past g does not count additional canonical Jacobian representatives.
- Untested: even-degree models, characteristic two, subgroup distributions, relation independence, timings, larger fields; no conjecture or new complexity bound.
- No deployed curves, real keys, group-operation benchmark, or repository CI executed. No attack, solver or performance claim. Independent external validation pending.
