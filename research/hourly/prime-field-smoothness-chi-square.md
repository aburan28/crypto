# Prime-field smoothness: support-size information loss beyond total variation

2026-12-01. Follow-up to merged #6207, #6424 and #6436 (verified). Read current main charter, the complete #6424 and #6436 diffs and relevant result sections of #6404, #6408 and #6412. Bounded searches for occupancy, squarefree, support-size, factorial product and Hellinger found no duplicate hourly continuation. No priority claim.

## Proven: strict convex divergences detect loss earlier than TV

Consider only the two abstract allocation laws of the previous notes, on size-d multisets of s labels, 2<=d<=s. O is independent uniform ordered sampling with order forgotten; M is uniform multiset sampling. Put B=binom(s+d-1,d), A=d! B/s^d, K=number of occupied labels, and Z=product_i(m_i!) for positive multiplicities. The likelihood ratio R=O/M=A/Z is positive everywhere.

For a convex function f on the positive reals with f(1)=0, define D_f(O||M)=E_M[f(R)]. For any deterministic statistic T, the projected likelihood ratio is E_M[R|T], by summing atom masses within each fiber. Conditional Jensen therefore gives D_f(O_T||M_T)<=D_f(O||M). If f is strictly convex, equality holds exactly when R is constant in each fiber. In particular, Z preserves every f-divergence, and every statistic preserving even one strictly convex f-divergence must determine Z on its fibers. This is a specialization of classical statistical sufficiency, not a new general information-theory theorem.

For T=K and d<=3, each feasible support size determines the multiplicity profile and Z. For d>=4, the fiber k=d-2>=2 contains both one triple and two doubles (remaining parts singletons), with Z=6 and Z=4. Both have positive M mass. Thus K preserves every strictly convex f-divergence iff d<=3; for every d>=4 it strictly loses Pearson chi-square, both directions of relative entropy and squared Hellinger. Unlike these divergences, TV is not strictly convex. Run 17 established TV preservation for all d<=4; the new negative result is that this does not imply statistical sufficiency even in that range.

## Proven: exact Pearson chi-square loss and explicit bound

Write chi2(O||M)=E_M[(R-1)^2]. The law of total variance gives

    chi2(O||M)-chi2(O_K||M_K) = E_M[Var_M(R|K)].

This nonnegative quantity is zero precisely when K determines Z. At k=d-2, the conditional M probabilities of the triple and two-double profiles are 2/(k+1) and (k-1)/(k+1), respectively, by counting positive compositions on a fixed support. Their ratios are A/6 and A/4. The variance contribution from this fiber alone yields

    loss >= M(K=k)*A^2*2(k-1)/(144(k+1)^2)
    M(K=k)=binom(s,k)*binom(d-1,k-1)/B.

For d=4 this is the only nonconstant fiber, so the bound is exact:

    loss = binom(s,2)*A^2/(216 B) > 0.

This is an elementary proof, not an asymptotic complexity claim. The divergences have different units/scales; chi-square loss is not a percentage-point TV loss.

## Executed exact synthetic validation

Python 3.13.5 standard library (rustc not on PATH). Exhaustively enumerated 22 cases, 70,640 ordered tuples and 2,847 multisets. All assertions passed. Nine cases had strict chi-square loss; eight of those preserved TV exactly. The conditional variance identity, factorial statistic preservation, iff criterion and lower bound were verified by exact rational arithmetic. Four representative results:

| s | d | full chi2 | support chi2 | chi2 loss | TV loss |
|---:|---:|---:|---:|---:|---:|
| 4 | 4 | 7381/16384 | 7241/16384 | 35/4096 | 0 |
| 5 | 4 | 6453/15625 | 3827/9375 | 224/46875 | 0 |
| 5 | 5 | 1270081/1953125 | 1225981/1953125 | 1764/78125 | 121/2625 |
| 8 | 5 | 8267/16384 | 16705591/33554432 | 225225/33554432 | 0 |

Reproduce (executed):

~~~python
from collections import Counter, defaultdict
from itertools import product, combinations_with_replacement
from fractions import Fraction as F
from math import comb, factorial, prod

def chisq(p, q):
    return sum((p[k]-q[k])**2/q[k] for k in q)

cases=tuples=atoms=strict=tv_equal_but_loss=0
for s in range(2,9):
    for d in range(2,min(s,5)+1):
        counts=Counter(tuple(sorted(t)) for t in product(range(s),repeat=d))
        B=comb(s+d-1,d); A=F(factorial(d)*B,s**d)
        p={t:F(c,s**d) for t,c in counts.items()}
        q={t:F(1,B) for t in combinations_with_replacement(range(s),d)}
        assert p.keys()==q.keys() and sum(p.values())==sum(q.values())==1
        P=defaultdict(F); Q=defaultdict(F); PF=defaultdict(F); QF=defaultdict(F)
        for t in q:
            mult=Counter(t); k=len(mult); z=prod(factorial(j) for j in mult.values())
            assert p[t]/q[t]==A/z
            P[k]+=p[t]; Q[k]+=q[t]; PF[z]+=p[t]; QF[z]+=q[t]
        full=chisq(p,q); support=chisq(P,Q); loss=full-support
        assert chisq(PF,QF)==full
        conditional=sum(q[t]*(p[t]/q[t]-P[len(set(t))]/Q[len(set(t))])**2 for t in q)
        assert loss==conditional and (loss>0)==(d>=4)
        if d>=4:
            k=d-2
            bound=Q[k]*A*A*F(2*(k-1),144*(k+1)**2)
            assert loss>=bound
        if d==4:
            assert loss==F(comb(s,2),216*B)*A*A
        tv=sum(abs(p[t]-q[t]) for t in q)/2
        tvK=sum(abs(P[k]-Q[k]) for k in Q)/2
        if tv==tvK and loss>0: tv_equal_but_loss+=1
        if (s,d) in [(4,4),(5,4),(5,5),(8,5)]:
            print(s,d,'chi2',full,support,'loss',loss,'TV loss',tv-tvK)
        cases+=1; tuples+=s**d; atoms+=B; strict+=loss>0
print('cases,tuples,atoms,strict,TV_equal_but_chi2_loss',cases,tuples,atoms,strict,tv_equal_but_loss)
~~~

## Literature, scope and barriers

* S. Janson (2012), [Simply generated trees, conditioned Galton–Watson trees, random allocations and condensation](https://arxiv.org/abs/1112.0510), original author text available; classical allocation laws, Examples 12.1 and 12.2, use weights 1/j! and 1. These are established models.
* F. Liese and I. Vajda (2006), [On divergences and informations in statistics and information theory](https://doi.org/10.1109/TIT.2006.881731), author abstract accessible via ResearchGate; publisher DOI access failed. The paper treats f-divergences and statistical sufficiency. The present finite Jensen/variance calculation is self-contained and does not rely on an unverified theorem number.
* M. J. Jacobson et al. (2000), [Analysis of the Xedni Calculus Attack](https://doi.org/10.1023/A%3A1008312401197), original publisher abstract verified. The negative result concerns the studied rational-lifting method and its coefficient bounds, not a universal impossibility theorem.
* A. Enge, P. Gaudry, E. Thome (2009 preprint, 2011 journal), [An L(1/3) Discrete Logarithm Algorithm for Low Degree Curves](https://arxiv.org/abs/0905.2177), original author abstract verified. Heuristic bound for specified growing-genus plane curve families with constraints on model degrees and field growth, not a general prime-field genus-one result.
* Bounded fresh search on prime-field smoothness and index calculus did not establish a new applicable classical theorem; not comprehensive.

Integer smoothness restricts prime factors of an integer; polynomial smoothness restricts irreducible factor degrees over a specified field; divisor smoothness restricts residue degrees of geometric closed points. The allocation diagnostic here is not a theorem about any actual geometric smoothness distribution, and does not transfer one of these predicates to another.

Evidence labels: elementary proofs, proven negative result, executed exact synthetic validation. No conjecture, priority claim or new cryptanalytic technique. Untested: nonuniform geometric allocation laws, independent replication, repository CI and computational implications. No deployed curves, keys, solver modification or automatic merge.
