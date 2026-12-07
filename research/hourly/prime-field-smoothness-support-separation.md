# Prime-field smoothness: support-size separation beyond the birthday window

Run 16, 2026-12-01. Follow-up to merged #6207 and #6412 (verified). Reviewed the main charter, result headings/evidence summaries of the twelve earlier notes (invariance, fiber-support, residue-degree, twist-parity, class-fibers, degree3, uniformity, zeta-limit, squarefree, affine-multisets, discrepancy, ordered-law), and full Runs 14 and 15. Bounded searches for open smoothness PRs and titles containing occupancy, birthday, super-birthday or support-size did not identify a duplicate continuation. Not a comprehensive novelty audit.

## Proven: asymptotically complete separation using only support size

Use the same abstract sampling laws as Run 15: O = d independent uniform draws from s labels, forgetting order; M = uniform size-d multisets. Let K be the number of distinct labels and R=d-K. Assume 2<=d<=s. Write mu_O, mu_M for the means of R and v_O, v_M for its variances.

    mu_O = d-s+s(1-1/s)^d
    mu_M = d(d-1)/(s+d-1)
    v_O <= d(d-1)/(2s)
    v_M <= mu_M.

Proof: under O, the expected support size follows by summing occupancy indicators. For the variance, let K_i denote the number occupied after i draws. Given K_(i-1)=k, the increment is Bernoulli with parameter 1-k/s. Thus by total variance,

    Var(K_i) = (1-1/s)^2 Var(K_(i-1))
               + E[(K_(i-1)/s)(1-K_(i-1)/s)]
             <= Var(K_(i-1))+(i-1)/s.

Iterate from zero. Under M, choosing the k occupied labels and composing d into k positive parts gives P(K=k)=binom(s,k)binom(d-1,k-1)/binom(s+d-1,d). This is exactly the hypergeometric distribution of successes in a size-d sample from s successes and d-1 failures. Consequently R counts failures; its mean is as stated and its variance is at most its mean, by the standard hypergeometric variance formula.

For Delta=mu_M-mu_O>0, use the event R>(mu_M+mu_O)/2. Chebyshev on each side and data processing for total variation give the finite bound

    TV(O,M) >= TV(law_O(R),law_M(R))
            >= max(0,1-4(v_O+v_M)/Delta^2).

Now assume s tends to infinity, d/s tends to zero and d^2/s tends to infinity. Binomial expansion (or inclusion-exclusion with the third term as a remainder bound) gives mu_O=d(d-1)/(2s)+O(d^3/s^2), while mu_M=d(d-1)/s*(1+O(d/s)). Thus Delta is asymptotic to d^2/(2s), and v_O+v_M=O(d^2/s). The finite bound tends to one:

    TV(law_O(R),law_M(R)) -> 1,
    TV(O,M) -> 1.

This concerns abstract sampling-law consistency, not cryptanalytic runtime. No priority claim.

## Proven negative result: squarefree discrepancy can vanish while TV tends to one

In the same regime O(R=0)=product_(j=0)^(d-1)(1-j/s) <= exp(-d(d-1)/(2s)) -> 0. M(R=0)=product_(j=0)^(d-1)((s-j)/(s+j)) <= O(R=0), hence it too tends to zero. The difference of squarefree probabilities therefore vanishes while the full TV tends to one. This is the opposite of diagnostic sufficiency in Run 14's fixed-degree regime, and extends Run 15 beyond a finite positive birthday parameter. No conclusion about geometric relation distributions follows.

## Executed synthetic validation

Python 3.13.5 standard library (rustc not on PATH). Exact integer/rational arithmetic. Twenty-two small cases independently enumerated 70,640 ordered tuples and 2,847 multisets, checked both support distributions against independent counting recurrences, and verified the mean/variance inequalities and finite TV bound. All assertions passed. Four larger abstract cases used exact support-distribution recurrences, not exhaustive enumeration of individual tuples. Numbers rounded after exact calculation.

| s | d | support TV (lower bound on full TV) | squarefree gap | Chebyshev lower bound |
|---:|---:|---:|---:|---:|
| 64 | 16 | .39536469 | .10635949 | .00000000 |
| 512 | 64 | .56445381 | .01601572 | .00000000 |
| 4096 | 256 | .74177934 | .00029157 | .00000000 |
| 32768 | 1024 | .89846194 | .00000010 | .23068975 |

The Chebyshev bound is deliberately conservative. Support TV is not asserted to equal full multiset TV at finite sizes. The asymptotic theorem, rather than the four cells alone, establishes the limit.

Reproduce (executed):

~~~python
from collections import Counter
from itertools import product, combinations_with_replacement
from fractions import Fraction as F
from math import comb

def laws(s,d):
    # counts of ordered tuples by occupied-label count
    a=[1]+[0]*d
    for i in range(1,d+1):
        a=[0]+[k*a[k]+(s-k+1)*a[k-1] for k in range(1,d+1)]
    b=[0]+[comb(s,k)*comb(d-1,k-1) for k in range(1,d+1)]
    assert sum(a)==s**d and sum(b)==comb(s+d-1,d)
    return a,b

def moments(weights,d):
    n=sum(weights)
    mean=F(sum((d-k)*v for k,v in enumerate(weights)),n)
    var=F(sum((d-k)**2*v for k,v in enumerate(weights)),n)-mean**2
    return mean,var

def verify(s,d,a,b):
    o,vo=moments(a,d); m,vm=moments(b,d)
    assert o==d-s+s*F(s-1,s)**d
    assert m==F(d*(d-1),s+d-1)
    assert vo<=F(d*(d-1),2*s) and vm<=m
    tv=sum(abs(F(x,s**d)-F(y,sum(b))) for x,y in zip(a,b))/2
    gap=m-o
    bound=max(F(0),1-4*(vo+vm)/gap**2) if gap>0 else F(0)
    squarefree=F(a[d],s**d)-F(b[d],sum(b))
    assert 0<=squarefree<=tv and bound<=tv<=1
    return tv,squarefree,bound

cases=tuples=multisets=0
for s in range(2,9):
    for d in range(2,min(s,5)+1):
        a,b=laws(s,d)
        aa=Counter(len(set(t)) for t in product(range(s),repeat=d))
        bb=Counter(len(set(t)) for t in combinations_with_replacement(range(s),d))
        assert a==[aa[k] for k in range(d+1)] and b==[bb[k] for k in range(d+1)]
        verify(s,d,a,b)
        cases+=1; tuples+=s**d; multisets+=sum(b)
print('direct',cases,tuples,multisets)
for m in (4,8,16,32):
    s,d=m**3,m**2
    a,b=laws(s,d)
    print(s,d,*(f'{float(x):.8f}' for x in verify(s,d,a,b)))
~~~

## Original literature and limitations

* B. O'Neill (2021), [The Classical Occupancy Distribution: Computation and Approximation](https://doi.org/10.1080/00031305.2019.1699445), original publisher abstract checked; covers occupancy mass functions and moments for independent uniform allocation. The proof here compares two different sampling laws and derives a simple variance bound directly.
* M. J. Jacobson et al. (2000), [Analysis of the Xedni Calculus Attack](https://doi.org/10.1023/A%3A1008312401197), original publisher abstract checked: asymptotic failure of the studied rational lifting construction due to a bound on relation coefficients, not impossibility of every index calculus.
* A. Enge, P. Gaudry, E. Thome (2009 preprint; 2011 journal), [An L(1/3) Discrete Logarithm Algorithm for Low Degree Curves](https://arxiv.org/abs/0905.2177), original author abstract checked: heuristic complexity for specified growing-genus families with controlled base-field growth, not a general prime-field genus-one theorem.
* A bounded search for recent (past year) relevant publications did not identify a new applicable classical smoothness result; not an exhaustive literature review.

Integer smoothness concerns prime divisors of integer representatives; polynomial smoothness concerns irreducible factor degrees over the specified field; divisor smoothness concerns residue degrees of actual geometric closed points. These abstract occupancy laws are not automatically the sampling laws of any of those objects. In genus one a rational class has a degree-one representative, which does not resolve the separate restricted-support decomposition question.

Evidence labels: elementary proofs (finite moment bounds, asymptotic separation); proven negative result (vanishing squarefree diagnostic); executed exact synthetic observations. No conjecture, independent external replication, geometric divisor sampling, runtime, CI, priority claim, deployed curve, real key, solver modifications or automatic merge.