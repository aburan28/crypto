# Higher-genus index calculus: reduced-degree profile reciprocity (run 7)

## Scope and prior work
Read the main charter and all six previous notes: regime-audit, rational-support, nonbranch-support, degree2-census, degree3-census and generating-series. Initial PR #6206 and most recent #6348 are confirmed merged. Bounded PR searches for higher-genus zeta, reciprocity and histogram titles returned no matches; this is not an exhaustive repository or novelty search. This note extends the generating-series result to an exact reciprocal consistency check for synthetic representation censuses. No deployed targets, keys, solver or performance claims.

## Published context
- Diem (2006), https://arxiv.org/abs/math/0606607 : expected soft-O(q^(2-2/g)) for fixed genus g>=2, bounded-degree plane model and cyclic degree-zero class group. Exponents for g=2,3,4,5 are 1,4/3,3/2,8/5, respectively. These are upper bounds under hypotheses, not concrete cost estimates.
- Diem (2012), https://jtnb.centre-mersenne.org/articles/10.5802/jtnb.815/ : expected soft-O(q) for nonhyperelliptic genus-three plane quartics; the general plane-degree theorem requires a completely split distinct rational line section. Genus alone is insufficient.
- Tuitman (2017), Counting points on curves using a map to P1, II, https://doi.org/10.1016/j.ffa.2016.12.008 : introduction states the zeta numerator degree and reciprocal Frobenius eigenvalue pairing. We use this standard Weil theory, not the paper's point-counting algorithm.
- https://doi.org/10.1016/j.ffa.2020.101757 (2020/2021), Counting points on hyperelliptic curves of type y^2=x^(2g+1)+ax^(g+1)+bx: background section explicitly gives reciprocal numerator coefficients and #J(F_q)=P(1).
- Kedlaya (2001), https://arxiv.org/abs/math/0105031 : point counting by p-adic cohomology, not a discrete-log complexity theorem.
- Recent arXiv/ePrint search (bounded): Pizarro-Madariaga and Riquelme, 2026-09-02, https://arxiv.org/abs/2609.03171 , concerns genus-three torsion fields and point counting; no new applicable classical fixed-genus DLP bound established by this search. Sources inspected at abstract or publisher-background level, not independently verified in full.

## Proof: reciprocal profile consistency
Let C/F_q be smooth, y^2=f(x) with f squarefree of degree 2g+1, odd q and rational Weierstrass infinity. Let R_d be the number of rational semireduced affine effective divisors of degree d, so the counts for 0<=d<=g are exactly the canonical reduced-degree histogram by the representation theorem used in runs 2–6. Write R(t)=sum R_d t^d and Z_C(t)=P(t)/((1-t)(1-qt)), with P(t)=sum c_d t^d of degree 2g. Set negative-index coefficients to zero.

The run-6 identity implies (1-qt)R(t)=(1-qt^2)P(t). Comparing coefficients gives
c_d=R_d-qR_(d-1)+q c_(d-2).
Thus the histogram through degree g determines c_0 through c_g. The Weil functional equation gives c_(2g-d)=q^(g-d)c_d for 0<=d<=g. Therefore the entire zeta numerator, and hence all extension-field point counts, are determined by the exact reduced-degree histogram. This is a standard algebraic consequence, not a novelty or efficient point-counting claim.

In particular c_(g+1)=q c_(g-1). Substitution yields the exact boundary identity R_(g+1)=q R_g. The left side counts semireduced divisors only, not additional unique reduced classes. Also P(1)=#J(F_q)=sum_(d=0)^g R_d. These provide consistency checks with independent arithmetic; they are necessary conditions, not sufficient tests of enumeration correctness or validity of an arbitrary proposed zeta numerator.

For independent extension-field checks, put b_j=N_j-1-q^j where N_j=#C(F_(q^j)). Formal logarithmic differentiation gives P'/P=sum_(j>=1) b_j t^(j-1). Hence for 1<=j<=2g, b_j=j c_j-sum_(k=1)^(j-1)c_k b_(j-k).

## Executed synthetic validation
Input reduced-degree histograms are the previously enumerated run-6 counts, not newly enumerated in this iteration. For each of the same four teaching curves over F3, reconstructed the numerator, predicted N_1 through N_(g+1), then independently enumerated extension-field points via square-value histograms. Tested the boundary identity via the effective-divisor recurrence from these fresh point counts. Retained four deliberately corrupted histograms (increment R_g by one); each failed the point-count comparison.

| g | c_0,...,c_(2g) | independently counted N_1,...,N_(g+1) | P(1) | R_(g+1) |
|---|---|---|---:|---:|
|2|1,3,7,9,9|7,15,19|29|66|
|3|1,0,0,6,0,0,27|4,10,46,82|34|72|
|4|1,3,9,18,36,54,81,81,81|7,19,28,91,217|364|756|
|5|1,-1,3,-4,8,-18,24,-36,81,-81,243|3,15,24,91,203,732|220|432|

18 extension-field point-count comparisons, four boundary checks, four order consistency checks and four corrupted-input rejection checks passed. The genus-four F_(3^5) and genus-five F_(3^6) point counts and corresponding semireduced boundary counts extend the previous census. No independent Jacobian group-order algorithm was used.

Executed reproduction (Python 3.13.5 with SymPy; rustc not found on PATH):
```python
from itertools import product
from sympy import Poly, symbols, gcd
x=symbols('x'); q=3
P=lambda a:Poly(a,x,modulus=q)
models=[(x**5-x+1,[1,6,22]),(x**7+x+1,[1,3,6,24]),(x**9-x+1,[1,6,24,81,252]),(x**11+x*x+x-1,[1,2,6,17,50,144])]
def from_profile(r):
    g=len(r)-1; c=[1]
    for d in range(1,g+1):
        c.append(r[d]-q*r[d-1]+(q*c[d-2] if d>=2 else 0))
    c += [q**(d-g)*c[2*g-d] for d in range(g+1,2*g+1)]
    return c
def predict(c,m):
    # P'/P=sum (N_j-1-q^j)t^(j-1)
    b=[0]
    for j in range(1,m+1):
        b.append(j*c[j]-sum(c[k]*b[j-k] for k in range(1,j)))
    return [1+q**j+b[j] for j in range(1,m+1)]
def count(f,d):
    h=next(h for cs in product(range(q),repeat=d) if (h:=P(x**d+sum(a*x**j for j,a in enumerate(cs)))).is_irreducible)
    es=[P(sum(a*x**j for j,a in enumerate(cs))) for cs in product(range(q),repeat=d)]
    squares={}
    for a in es:
        k=(a*a).rem(h).as_expr(); squares[k]=squares.get(k,0)+1
    return 1+sum(squares.get(f.compose(a).rem(h).as_expr(),0) for a in es)
for g,(expr,r) in enumerate(models,2):
    f=P(expr); assert gcd(f,f.diff())==P(1) and f.degree()==2*g+1
    c=from_profile(r); ns=predict(c,g+1); actual=[count(f,d) for d in range(1,g+2)]
    assert ns==actual and sum(c)==sum(r)
    e=[1]
    for d in range(1,g+2):
        z=sum((actual[j-1]-1)*e[d-j] for j in range(1,d+1)); assert z%d==0; e.append(z//d)
    next_r=e[g+1]-q*e[g-1]; assert next_r==q*r[-1]
    bad=r.copy(); bad[-1]+=1; assert predict(from_profile(bad),g+1)!=actual
    print(g,c,actual, sum(c),next_r)
```

## Evidence labels and limitations
- Proven: exact histogram-to-zeta correspondence and semireduced boundary identity under stated assumptions.
- Exact observation: four small-model censuses agree with freshly enumerated point counts; four altered-input controls rejected.
- Negative inference: the extra semireduced degree does not add canonical classes; neither the histogram nor a cardinality consistency check establishes subgroup structure, sampling distributions or relation independence.
- Untested: characteristic two, even-degree models, general error-detection coverage, large fields, independent external replay, repository CI. No conjecture, algorithmic improvement, performance or new complexity claim.
