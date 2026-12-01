# Prime-field smoothness: bidirectional relative entropy recovery

2026-12-01, Run 20. Follow-up to merged #6207 and #6459 (verified), with current main charter and #6448, #6436, #6412, #6408 prior results inspected. Bounded PR searches for smoothness/relative entropy, birthday/KL, smoothness/Kullback returned no matches. Not a comprehensive priority audit.

## Proven: finite projection loss in both directions

Consider only abstract allocations. Let O be d independent uniform draws from s labels with order forgotten, M uniform size-d multisets, 2<=d<=s, B=binom(s+d-1,d), A=d! B/s^d, K occupied support size, Z=product_i m_i!, R=O/M=A/Z. Write r(K)=E_M[R|K], h(K)=A/2^(d-K). For every positive m, m!>=2^(m-1); hence 0<R<=h and 0<r<=h. Equality R=h holds outside T={some m_i>=3}. On T, h<=A/4.

Let D be relative entropy with natural logs. Define forward and reverse projection losses LF=D(O||M)-D(O_K||M_K), LR=D(M||O)-D(M_K||O_K). The chain rule, or conditional Jensen, gives nonnegativity. For forward loss, define the nonnegative scalar Bregman remainder b(x,y)=x log(x/y)-x+y. Then LF=E_M[b(R,r)]. Conditional expectation minimizes E_M[b(R,y(K))] over positive functions y(K), since the difference is E_M[b(r,y)]. Taking y=h and using R<=h gives b(R,h)<=h-R, which vanishes outside T. Thus

    0<=LF<=A/4 M(T).

For reverse loss the chain rule gives LR=E_M[log(r/R)]. Since r<=h, LR<=E_M[log(h/R)]. Put g(m)=log(m!)-max(m-1,0) log 2. For m=0,1,2 this is zero, and for m>=3 it is the sum of log(j/2), j=3..m. Each term is at most binom(j-1,2) (use log x<=x-1), so g(m)<=binom(m,3). Therefore

    0<=LR<=E_M[sum_i g(m_i)]<=E_M[sum_i binom(m_i,3)]
       =d(d-1)(d-2)/((s+1)(s+2)) = U.

The last equality follows by coefficient extraction: sum_m binom(m,3)x^m=x^3/(1-x)^4, and the other s-1 multiplicities contribute (1-x)^(-(s-1)). Divide by B and multiply by s. Under O the corresponding expectation is binom(d,3)/s^2, by counting triples of independent draws. Since M(T)<=min(1,U), LF<=A min(1,U)/4. Both bounds are finite, and do not assume independence of multiset occupancies.

## Proven: birthday-window limits

Suppose s tends to infinity and d^2/(2s) tends to lambda in (0,infinity). As in Run 19, A tends to exp(lambda). Both losses are O_lambda(d^3/s^2) and vanish. To evaluate the full divergences, use log Z=(d-K)log 2+sum_i g(m_i). The preceding factorial-moment bounds show the last term has expectation tending to zero under both laws. By a single-label occupancy count,

    E_O[d-K]=d-s(1-(1-1/s)^d) -> lambda,
    E_M[d-K]=d(d-1)/(s+d-1) -> 2 lambda.

The first limit follows by binomial expansion with remainder O(d^3/s^2), the second directly. Consequently

    D(O||M), D(O_K||M_K) -> lambda(1-log 2),
    D(M||O), D(M_K||O_K) -> lambda(2 log 2-1).

This is a two-sided relative entropy recovery result, extending the forward Pearson result in #6459. It does not require convergence of the unbounded reciprocal likelihood ratio in L2. Reverse Pearson divergence remains untested.

Negative result: exact finite support-size sufficiency still fails for d>=4 by the triple versus two-double multiplicity profiles in #6448. Vanishing asymptotic projection loss neither implies exact sufficiency nor equality of the two allocation laws.

## Executed synthetic validation

Python 3.13.5 standard library, rustc not on PATH. Exhaustively checked 22 small cases (70,640 ordered tuples, 2,847 multisets) against an independent marginal and support-count recurrence, plus five larger recurrence cases. All assertions passed. Probabilities, counts and factorial moments use exact rational arithmetic; logarithms and entropy sums use floating point (1e-10 tolerance), not exact rational entropy.

| s | d | forward KL | reverse KL | forward loss | reverse loss |
|---:|---:|---:|---:|---:|---:|
|32|8|.222521530|.283195611|.003544737|.013559839|
|128|16|.261655113|.333323045|.002727458|.011526262|
|512|32|.283384075|.359454730|.001648822|.007262844|
|2048|64|.294884451|.372785283|.000902224|.004052654|
|8192|128|.300807881|.379517336|.000471438|.002137985|

For lambda=1 the proven forward and reverse limits are .306852819440 and .386294361120 respectively. Finite values are observations, not proof of convergence.

Reproduce (executed):

~~~python
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, log, fsum


def kl(p,q):
    return fsum(float(p[k])*log(float(p[k]/q[k])) for k in p)


def values(s,d):
    B=comb(s+d-1,d); A=F(factorial(d)*B,s**d)
    o=[F(comb(d,m)*(s-1)**(d-m),s**d) for m in range(d+1)]
    u=[F(comb(s+d-m-2,d-m),B) for m in range(d+1)]
    assert sum(o)==sum(u)==1
    assert s*sum(comb(m,3)*u[m] for m in range(d+1)) == F(d*(d-1)*(d-2),(s+1)*(s+2))
    assert s*sum(comb(m,3)*o[m] for m in range(d+1)) == F(comb(d,3),s*s)
    lf=log(float(A))-s*fsum(float(o[m])*log(factorial(m)) for m in range(d+1))
    lr=s*fsum(float(u[m])*log(factorial(m)) for m in range(d+1))-log(float(A))
    a=[1]+[0]*d
    for _ in range(d):
        a=[0]+[k*a[k]+(s-k+1)*a[k-1] for k in range(1,d+1)]
    P={k:F(a[k],s**d) for k in range(1,d+1)}
    Q={k:F(comb(s,k)*comb(d-1,k-1),B) for k in range(1,d+1)}
    assert sum(P.values())==sum(Q.values())==1
    pf,pr=kl(P,Q),kl(Q,P)
    boundR=F(d*(d-1)*(d-2),(s+1)*(s+2))
    boundF=A*min(1,boundR)/4
    assert -1e-10 <= lf-pf <= float(boundF)+1e-10
    assert -1e-10 <= lr-pr <= float(boundR)+1e-10
    return lf,lr,pf,pr

cases=tuples=atoms=0
for s in range(2,9):
    for d in range(2,min(s,5)+1):
        counts=Counter(tuple(sorted(t)) for t in product(range(s),repeat=d))
        p={t:F(c,s**d) for t,c in counts.items()}
        q={t:F(1,len(counts)) for t in counts}
        P=defaultdict(F); Q=defaultdict(F)
        for t in counts:
            k=len(set(t)); P[k]+=p[t]; Q[k]+=q[t]
        direct=(kl(p,q),kl(q,p),kl(P,Q),kl(Q,P))
        got=values(s,d)
        assert max(abs(x-y) for x,y in zip(direct,got))<1e-10
        assert (got[0]-got[2]>1e-10)==(d>=4)
        assert (got[1]-got[3]>1e-10)==(d>=4)
        cases+=1; tuples+=s**d; atoms+=len(counts)
print('direct',cases,tuples,atoms)
for d in (8,16,32,64,128):
    s=d*d//2
    f,r,pf,pr=values(s,d)
    print(s,d,*(f'{x:.9f}' for x in (f,r,f-pf,r-pr)))
print('limits',1-log(2),2*log(2)-1)
~~~

## Literature and barriers

* S. Janson (2012), [Simply generated trees, conditioned Galton-Watson trees, random allocations and condensation](https://arxiv.org/abs/1112.0510). Author abstract inspected this run; prior notes inspected the allocation examples. The two occupancy laws are classical.
* F. Liese and I. Vajda (2006), [On divergences and informations in statistics and information theory](https://doi.org/10.1109/TIT.2006.881731). Author abstract inspected via ResearchGate. The general f-divergence and sufficiency framework is established; the finite bounds here are elementary specializations.
* M. J. Jacobson et al. (2000), [Analysis of the Xedni Calculus Attack](https://doi.org/10.1023/A%3A1008312401197). Publisher abstract rechecked; coefficient bounds establish a negative result for the studied rational lifting procedure, not a universal impossibility theorem.
* A. Enge, P. Gaudry and E. Thome (2009 preprint, 2011 journal), [An L(1/3) Discrete Logarithm Algorithm for Low Degree Curves](https://arxiv.org/abs/0905.2177). Author abstract and introduction inspected; the heuristic bound requires growing-genus families with restricted model degrees and field growth. No general genus-one prime-field conclusion.
* Bounded recent literature searches did not identify a new applicable classical prime-field smoothness theorem. Not comprehensive.

Integer smoothness restricts integer prime factors, polynomial smoothness restricts irreducible factor degrees over a specified field, and divisor smoothness restricts closed-point residue degrees. They are not interchangeable. The abstract allocations have not been shown to model actual geometric divisors or relation distributions.

Evidence labels: proved finite bounds and limiting statements; proven negative result (finite insufficiency); executed synthetic observations. No conjecture or priority claim. Untested: reverse Pearson divergence, nonuniform laws, geometric applicability, independent external replication and repository CI. No deployed curves, real keys, solver changes, complexity improvement or automatic merge.
