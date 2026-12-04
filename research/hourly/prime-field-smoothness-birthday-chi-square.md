# Prime-field smoothness: birthday-window chi-square recovery

Run 19, 2026-12-01. Follow-up to merged #6207 and #6448 (verified), and #6412, #6424, #6436. Read the main charter and complete five preceding notes (squarefree-threshold, occupancy-window, support-separation, support-tv-criterion, chi-square); bounded PR searches for chi-square/birthday, smoothness/divergence and smoothness/support found no duplicate hourly continuation. No priority claim.

## Proven: finite projection-loss bound

Only abstract allocations are considered. On size-d multisets of s labels, 2<=d<=s, let O be independent uniform draws with order forgotten, M uniform multisets, B=binom(s+d-1,d), A=d! B/s^d, K the number of occupied labels, and Z the product of multiplicity factorials. The ratio R=O/M=A/Z. Let T be the event that a multiplicity is at least three.

Run 18 proved that the Pearson chi-square loss L=chi2(O||M)-chi2(O_K||M_K) is E_M[Var(R|K)]. Conditional expectation minimizes mean squared error among functions of K. Use the candidate h(K)=A/2^(d-K). Every positive integer m satisfies m!>=2^(m-1), with equality iff m<=2. Consequently 0<R<=h(K); outside T equality holds, while on T, d-K>=2 and h(K)<=A/4. Therefore

    0 <= L <= E_M[(R-h(K))^2] <= (A^2/16) M(T)
           <= (A^2/16) min(1, s*binom(s+d-4,d-3)/B).

The last inequality is a union bound by subtracting three copies of a specified label from the multiset; use zero for d<3. No independence assumption is made for T. This is a finite upper bound complementary to Run 18's lower bound.

## Proven: asymptotic recovery at the birthday scale

Suppose s tends to infinity with d^2/(2s) tending to lambda in (0,infinity). Then A=product_(j=0)^(d-1)(1+j/s) tends to exp(lambda), and the union bound M(T)=O(d^3/s^2) tends to zero. Thus L tends to zero (indeed L=O_lambda(d^3/s^2)). The strict finite loss for d>=4 does not contradict asymptotic recovery.

Moreover chi2(O||M)+1=E_M[R^2]=E_O[R]. Under O, T has probability at most binom(d,3)/s^2; on its complement R=A*2^(-J), where J is the number of doubletons. The no-triple doubleton mass sequence tends in l1 to Poisson(lambda), as proved in Run 15. Since 0<R<=A and A stays bounded, the contribution of T vanishes, and the Poisson probability generating function at 1/2 yields

    chi2(O||M) -> exp(lambda/2)-1,
    chi2(O_K||M_K) -> exp(lambda/2)-1.

This proves the limit, not merely convergence of a bounded diagnostic. It does not transfer to reverse chi-square (the reciprocal ratio may be unbounded), or arbitrary divergence functions. No statement about actual smoothness probabilities follows.

## Proven: first nonzero fixed-degree loss coefficient

For fixed d>=4 as s tends to infinity, the fibers K=d and K=d-1 each have a single multiplicity profile and zero variance. At k=d-2 there are just the triple and double-double profiles, whose M-conditional probabilities are 2/(k+1) and (k-1)/(k+1), with ratios A/6 and A/4. Hence their variance is A^2*(k-1)/(72*(k+1)^2). The probability M(K=k)=binom(s,k)*binom(d-1,k-1)/B. The remaining fibers K<=d-3 have total mass O_d(s^-3) and bounded squared ratios. Since A=1+O_d(1/s), expanding gives

    L = d*(d-2)*(d-3)/(144*s^2) + O_d(s^-3).

For d=2,3, L=0 exactly. This includes the d=4 coefficient 1/18 from Run 18. The expansion is only for fixed d, not a uniform birthday-window expansion.

## Executed exact synthetic validation

Python 3.13.5 standard library; rustc not on PATH. All assertions passed. 22 direct cases (70,640 ordered tuples and 2,847 multisets) checked full and projected divergence against an independent integer generating-function recurrence. Five larger birthday cases and eight fixed-degree cases used exact integer/rational recurrences, not atom enumeration. Numbers rounded after exact evaluation.

| s | d | full chi2 | support chi2 | loss | finite upper bound |
|---:|---:|---:|---:|---:|---:|
| 32 | 8 | .445493956 | .442832721 | .002661235 | .062380135 |
| 128 | 16 | .536324150 | .534308204 | .002015946 | .056999817 |
| 512 | 32 | .589339369 | .588130722 | .001208647 | .039947330 |
| 2048 | 64 | .618160538 | .617502012 | .000658526 | .023910564 |
| 8192 | 128 | .633213216 | .632869871 | .000343346 | .013120912 |

For lambda=1 the common proven limit is .6487212707. For fixed d=4,5,6,8 at s=1000 the scaled losses s^2 L were .055833611, .209898224, .505262076, 1.696804004 versus coefficients .055555556, .208333333, .500000000, 1.666666667. Finite values are observations, not proofs of limits.

Reproduce (executed):

~~~python
from collections import Counter
from itertools import product
from fractions import Fraction as F
from math import comb, factorial, exp

def squared_counts(s,d):
    # coefficient of (sum x^j/(j!)^2)^s, scaled by (d!)^2
    def mul(a,b):
        return [sum(comb(j,k)**2*a[k]*b[j-k] for k in range(j+1)) for j in range(d+1)]
    a=[1]+[0]*d; b=[1]*(d+1)
    while s:
        if s&1: a=mul(a,b)
        s//=2
        if s: b=mul(b,b)
    return a[d]

def values(s,d):
    B=comb(s+d-1,d); A=F(factorial(d)*B,s**d)
    full=F(B*squared_counts(s,d),s**(2*d))-1
    a=[1]+[0]*d
    for _ in range(d):
        a=[0]+[k*a[k]+(s-k+1)*a[k-1] for k in range(1,d+1)]
    b=[0]+[comb(s,k)*comb(d-1,k-1) for k in range(1,d+1)]
    assert sum(a)==s**d and sum(b)==B
    projected=sum(F(B*a[k]**2,b[k]*s**(2*d)) for k in range(1,d+1))-1
    loss=full-projected
    tail=F(s*comb(s+d-4,d-3),B) if d>=3 else F(0)
    bound=A*A*min(1,tail)/16
    assert 0<=loss<=bound
    return full,projected,loss,bound

cases=tuples=atoms=0
for s in range(2,9):
    for d in range(2,min(s,5)+1):
        counts=Counter(tuple(sorted(t)) for t in product(range(s),repeat=d))
        B=comb(s+d-1,d)
        assert len(counts)==B
        direct=F(B*sum(c*c for c in counts.values()),s**(2*d))-1
        a=Counter(); b=Counter()
        for t,c in counts.items():
            a[len(set(t))]+=c; b[len(set(t))]+=1
        proj=sum(F(B*a[k]**2,b[k]*s**(2*d)) for k in a)-1
        full,projected,loss,bound=values(s,d)
        assert (direct,proj)==(full,projected)
        assert (loss>0)==(d>=4)
        cases+=1; tuples+=s**d; atoms+=B
print('direct',cases,tuples,atoms)
for d in (8,16,32,64,128):
    s=d*d//2
    print(s,d,*(f'{float(x):.9f}' for x in values(s,d)))
print('birthday limit',exp(0.5)-1)
for d in (4,5,6,8):
    for s in (100,1000):
        print('fixed',s,d,f'{float(s*s*values(s,d)[2]):.9f}',f'{d*(d-2)*(d-3)/144:.9f}')
~~~

## Literature and barriers

* S. Janson (2012), [Simply generated trees, conditioned Galton–Watson trees, random allocations and condensation](https://arxiv.org/abs/1112.0510). Original author text, preprint Example 11.1 and allocation model inspected. The classical multinomial and uniform allocation laws are established prior art.
* N. Henze (1998), [A Poisson limit law for a generalized birthday problem](https://doi.org/10.1016/S0167-7152(98)00076-5). Original abstract in KIT repository checked; independent occupancy threshold limit, not the particular divergence comparison proved here.
* F. Liese and I. Vajda (2006), [On divergences and informations in statistics and information theory](https://doi.org/10.1109/TIT.2006.881731). Indexed author article abstract checked; statistical sufficiency and f-divergence framework is prior art.
* M. J. Jacobson et al. (2000), [Analysis of the Xedni Calculus Attack](https://doi.org/10.1023/A%3A1008312401197). Original publisher abstract verified; negative result for the studied rational lifting construction from a coefficient bound, not universal impossibility.
* A. Enge, P. Gaudry, E. Thome (2009 preprint; 2011 journal), [An L(1/3) Discrete Logarithm Algorithm for Low Degree Curves](https://arxiv.org/abs/0905.2177). Original introduction and inertia-degree discussion inspected. The heuristic complexity assumes specified growing-genus families and controlled field growth. The norm/divisor smoothness equivalence stated in the paper requires inertia-degree-one support. Neither is a general prime-field genus-one bound.
* Bounded fresh searches for classical prime-field smoothness/index calculus did not identify a new applicable theorem; not comprehensive.

Integer smoothness bounds prime factors of an integer; polynomial smoothness bounds irreducible factor degrees over a specified field; divisor smoothness bounds residue degrees of geometric closed points. These are distinct notions. The mathematical allocation models here are not demonstrated to describe any actual geometric sample. A rational genus-one class admits a degree-one representative, which does not imply restricted-support decomposability.

Evidence labels: elementary proofs; negative result (finite support-size insufficiency from Run 18, not an obstruction to asymptotic Pearson recovery); executed exact synthetic validation. No conjecture or priority claim. Untested: reverse divergence, nonuniform geometric sampling, external replication, repository CI, computational implications. No deployed curves, keys, solver modifications, runtime claim or automatic merge.
