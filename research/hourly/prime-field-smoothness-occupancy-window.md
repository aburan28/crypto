# Prime-field smoothness: birthday-window sampling discrepancy

Run 15, 2026-12-01. Follow-up to merged #6207 and #6408 (states verified). Read the current main charter, headings/result summaries of all fourteen supplementary notes and the full squarefree-threshold note. Bounded PR searches for smoothness with Poisson or occupancy found no duplicate hourly continuation; this is not comprehensive novelty clearance.

## Proven: limiting total variation in the birthday window

Use Run 14's abstract labels (no curve or keys). O is the law of the multiset of d independent uniform draws from s labels; M is uniform on all size-d multisets. Assume s tends to infinity and d^2/(2s) tends to a finite positive lambda. Let T be the event that some label has multiplicity at least three and let j count doubletons on its complement.

For fixed j, the number of multiplicity vectors outside T with j doubletons is N_j=binom(s,j) binom(s-j,d-2j) (zero for impossible j). The unnormalized masses of these disjoint events are
    a_j=N_j d!/(2^j s^d),  b_j=N_j/binom(s+d-1,d).
The likelihood ratio is constant within each event. Thus
    L = (1/2) sum_j |a_j-b_j| <= TV(O,M)
      <= L + (O(T)+M(T))/2.
This gives finite, rigorous bounds without assuming a Poisson approximation. The union bound gives O(T)<=binom(d,3)/s^2 by considering triples of draws. For M, subtracting three copies of a specified label is a bijection with size-(d-3) multisets, so M(T)<=s binom(s+d-4,d-3)/binom(s+d-1,d) for d>=3 (zero otherwise). Both bounds vanish as O(d^3/s^2).

By the product expressions for the squarefree probabilities, a_0 tends to exp(-lambda), b_0 to exp(-2lambda). For each fixed j, N_j/N_0 = (d)_{2j}/[j! (s-d+1)...(s-d+j)], where (d)_k is the falling factorial. Therefore a_j/a_0 tends to lambda^j/j! and b_j/b_0 to (2lambda)^j/j!. The two limiting mass sequences each sum to one; pointwise convergence of nonnegative masses with total mass tending to one implies l1 convergence (truncate to a fixed finite set carrying arbitrarily close to full limiting mass). The tail bound above then proves

    TV(O,M) -> TV(Poisson(lambda), Poisson(2lambda)).

The limiting likelihood ratio is exp(lambda)/2^j. This is a mathematical limit for two abstract sampling laws, not a runtime threshold. It complements Run 14's fixed-degree asymptotic and finite squarefree sufficiency theorem. No priority claim.

## Proven negative result: nonvanishing loss of a squarefree-only diagnostic

In the same window the squarefree frequency difference tends to exp(-lambda)-exp(-2lambda). When lambda>log(2), the j=1 contribution is also strictly positive, so the squarefree-only diagnostic loses a nonzero amount even asymptotically. When lambda<=log(2), no strictly positive contributions are omitted in the limiting law.

For lambda=1 the positive Poisson mass differences occur at j=0 and j=1. The limiting TV is 2/e-3/e^2 = 0.329753..., compared with the squarefree-only limit 1/e-1/e^2 = 0.232544.... The gap is 0.097209... (absolute probability, not runtime). A fixed-degree approximation cannot be extrapolated to the birthday window without changing assumptions.

## Executed synthetic validation

Python 3.13.5 standard library; rustc not on PATH. Exact rational arithmetic, direct tuple and multiset enumeration independently checked both no-triple mass vectors and TV bounds for 22 small cases. All assertions passed. Five larger abstract cases used exact finite formulas for the bounds, not exhaustive enumeration or statistical estimates. Rounded output:

| s | d | lower TV bound | upper TV bound | squarefree frequency difference |
|---:|---:|---:|---:|---:|
| 32 | 8 | .192059 | .312150 | .214752 |
| 128 | 16 | .242313 | .330112 | .223483 |
| 512 | 32 | .277509 | .332682 | .227967 |
| 2048 | 64 | .300538 | .331989 | .230244 |
| 8192 | 128 | .314187 | .331077 | .231391 |

The lower bound deliberately excludes all triple-containing atoms, so it can be weaker than the squarefree diagnostic for small s. The upper bound is rigorous before rounding. These finite observations are consistent with the proved limit.

Reproduce (executed):
~~~python
from fractions import Fraction as F
from math import comb, factorial, exp
from itertools import product, combinations_with_replacement
from collections import Counter

def counts(s,d):
    B=comb(s+d-1,d)
    a=[]; b=[]
    for j in range(d//2+1):
        n=comb(s,j)*comb(s-j,d-2*j)
        a.append(F(n*factorial(d),2**j*s**d))
        b.append(F(n,B))
    lo=sum(abs(x-y) for x,y in zip(a,b))/2
    tail=(2-sum(a)-sum(b))/2
    return a,b,lo,lo+tail

cases=0
for s in range(2,9):
    for d in range(2,min(s,5)+1):
        a,b,lo,hi=counts(s,d)
        c=Counter(tuple(sorted(t)) for t in product(range(s),repeat=d))
        aa=[F(0)]*len(a); bb=aa.copy(); tv=F(0)
        B=comb(s+d-1,d)
        for t in combinations_with_replacement(range(s),d):
            x,y=F(c[t],s**d),F(1,B)
            tv+=abs(x-y)/2
            k=Counter(t).values()
            if max(k)<=2:
                j=sum(v==2 for v in k); aa[j]+=x; bb[j]+=y
        assert a==aa and b==bb and lo<=tv<=hi
        cases+=1
print('direct cases',cases)
for m in (4,8,16,32,64):
    s,d=2*m*m,2*m
    a,b,lo,hi=counts(s,d)
    print(s,d,*(f'{float(x):.6f}' for x in (lo,hi,a[0]-b[0])))
print('limits',2*exp(-1)-3*exp(-2),exp(-1)-exp(-2))
~~~

## Literature and barriers

* N. Henze (1998), [A Poisson limit law for a generalized birthday problem](https://doi.org/10.1016/S0167-7152(98)00076-5), original abstract in KIT institutional repository: Poisson limit for cells with at least c balls under independent allocation. This supports the classical O side, not the comparison with M.
* B. O'Neill (2021), [The Classical Occupancy Distribution: Computation and Approximation](https://doi.org/10.1080/00031305.2019.1699445), original publisher abstract: classical occupancy mass functions and moments. Not evidence for the specific TV limit above.
* M. J. Jacobson et al. (2000), [Analysis of the Xedni Calculus Attack](https://doi.org/10.1023/A%3A1008312401197), original publisher abstract: asymptotic failure of the studied lifting construction due to a relation coefficient bound. Not an impossibility theorem for all index calculus.
* A. Enge, P. Gaudry, E. Thome (2009 preprint, 2011 journal), [An L(1/3) Discrete Logarithm Algorithm for Low Degree Curves](https://arxiv.org/abs/0905.2177), author abstract: low-degree plane curve families with field growth controlled relative to genus and heuristic runtime bounds. Not a general prime-field elliptic result.

Integer smoothness concerns prime factors of integer representatives; polynomial smoothness concerns irreducible degrees over a specified field; divisor smoothness concerns actual closed-point residue degrees. The sampling experiment is abstract and does not establish any relationship among these three notions or a relation-finding probability. A genus-one rational class already has a degree-one representative; restricted geometric support is a different condition.

Evidence labels: proved finite bounds and limiting comparison; proved negative result for the squarefree summary; executed exact finite validation; no conjecture or performance claim. Untested: external replication, geometric divisor distributions, other asymptotic regimes, and repository CI. No deployed curves, real keys, cryptanalytic solver or automatic merge.
