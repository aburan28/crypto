# Prime-field smoothness: when squarefree frequency captures all sampling discrepancy

Run 14, 2026-12-01. Follow-up to merged charter #6207 and merged #6404 (both states verified). Read the main charter, prior-result sections of twelve preceding notes (invariance, fiber-support, residue-degree, twist-parity, class-fibers, degree3, uniformity, zeta-limit, squarefree, affine-multisets, discrepancy, ordered-law), and the full sample-space note. Bounded PR searches for smoothness/squarefree, occupancy, collision and sampling/multiplicity did not identify a duplicate hourly continuation; not comprehensive novelty clearance.

## Proven: exact threshold for a sufficient binary diagnostic

Use the abstract sampling space from Run 13: s labels, 2<=d<=s, O = independent uniform ordered draws with order forgotten, M = uniform size-d multisets. Let A be the squarefree event (no repeated label), B=binom(s+d-1,d), and R=d! B/s^d=product_{j=0}^{d-1}(1+j/s). For a multiset with multiplicities k_i, its likelihood ratio O/M is R/product_i(k_i!). On A the ratio is R>1. Outside A the largest ratio is R/2, attained by the profile with exactly one double and all other occupied labels singletons (feasible since d<=s).

Therefore the difference in squarefree frequencies is a lower bound on the total variation, and it captures the entire discrepancy **if and only if R<=2**:

    TV(O,M) >= O(A)-M(A)
             = (s)_d/s^d - binom(s,d)/B,
    equality iff product_{j=0}^{d-1}(1+j/s) <= 2.

Proof: TV is the sum of all positive atomwise differences. All squarefree atoms have positive differences; every other atom has a nonpositive difference iff R<=2. For R>2, the single-double atoms have strictly positive differences, proving strict inequality. This is a sharper statement than the upper bound in Run 13. Equivalently the deterministic binary summary 1_A preserves TV exactly in the specified regime, but otherwise loses information. It need not preserve class-conditioned distributions, or any other divergence.

## Proven: asymptotic threshold and fixed-degree discrepancy

For each d>=2, define s_*(d) as the least integer s>=d with R<=2. The product is strictly decreasing in positive s and tends to 1, so this threshold is well-defined. As d grows,

    s_*(d)/d^2 -> 1/(2 log 2).

Proof: for fixed c>0 and s=floor(c d^2), the sum of log(1+j/s) equals d(d-1)/(2s)+O(d^3/s^2) -> 1/(2c). For any c below 1/(2 log 2), the product eventually exceeds 2; for any c above it, the product eventually falls below 2. Monotonicity squeezes the threshold. Here log is natural. This is about abstract sample-space diagnostics, not ECDLP runtime or any algorithmic threshold.

For fixed d>=2 and s tending to infinity, the equality condition eventually holds. Expanding the finite products gives O(A)=1-d(d-1)/(2s)+O_d(s^-2), M(A)=product_{j=0}^{d-1}(s-j)/(s+j)=1-d(d-1)/s+O_d(s^-2). Thus

    TV(O,M)=d(d-1)/(2s)+O_d(s^-2).

These are elementary derived statements, not claims of priority or a new cryptanalytic method.

## Negative result

The squarefree fraction alone is not always a sufficient diagnostic. On s=5,d=4, Run 13's exact TV is 67/250 whereas the squarefree frequency difference is 211/1750. Thus a binary summary loses strictly positive information even before any group-class projection. Conversely for s=8,d=4 the frequency difference equals the entire TV, 1673/8448. This does not mean squarefree frequencies identify arbitrary probability laws: the equivalence is specific to O and M.

## Executed validation

Python 3.13.5 standard library (rustc not on PATH); exact rational arithmetic, abstract labels only. Direct exhaustive enumeration of ordered tuples and uniform multisets verified the iff criterion independently of likelihood-ratio comparisons. All assertions passed: 38 cases, 696,744 tuples, 18,362 multisets, equality in 25 cases and strict inequality in 13. Integer threshold calculation through d=10 is also recorded. These are finite synthetic observations, not estimated frequencies.

Reproduce (executed script):

~~~python
from collections import Counter
from itertools import product, combinations_with_replacement
from math import comb, factorial, prod
from fractions import Fraction as F
cases=tuples=multisets=eq=0
for s in range(2,13):
    for d in range(2,min(s,5)+1):
        O=Counter(tuple(sorted(x)) for x in product(range(s),repeat=d))
        B=comb(s+d-1,d)
        tv=sum(abs(F(O[x],s**d)-F(1,B))
               for x in combinations_with_replacement(range(s),d))/2
        gap=F(comb(s,d)*factorial(d),s**d)-F(comb(s,d),B)
        cond=factorial(d)*B<=2*s**d
        assert tv>=gap and (tv==gap)==cond
        eq+=cond; cases+=1; tuples+=s**d; multisets+=B
print(cases,tuples,multisets,eq)
for d in range(2,11):
    s=d
    while prod(s+j for j in range(d))>2*s**d:
        s+=1
    print(d,s)
~~~

Output:

~~~
38 696744 18362 25
2 2
3 4
4 8
5 13
6 20
7 29
8 38
9 50
10 62
~~~

## Literature and limitations

* A. J. Stam (1978), [Distance between sampling with and without replacement](https://doi.org/10.1111/j.1467-9574.1978.tb01387.x), original publisher abstract checked. Classical composition-distance bounds; our comparison is independent draws versus uniform multisets, not the same pair of laws.
* L. Holst (1995), [The general birthday problem](https://doi.org/10.1002/rsa.3240060207), original publisher abstract checked. Related occupancy and repeated-label probabilities; no assertion that this paper proves the specific TV threshold above.
* M. J. Jacobson et al. (2000), [Analysis of the Xedni Calculus Attack](https://doi.org/10.1023/A%3A1008312401197), publisher abstract verified. The negative asymptotic conclusion is specific to the studied rational lifting construction, not a general impossibility theorem.
* P. Gaudry (2000), [An Algorithm for Solving the Discrete Log Problem on Hyperelliptic Curves](https://doi.org/10.1007/3-540-45539-6_2), indexed publication abstract reviewed; not a new full-text audit. Its Jacobian setting does not imply a genus-one result.
* A. Enge, P. Gaudry and E. Thome (2009), [An L(1/3) Discrete Logarithm Algorithm for Low Degree Curves](https://arxiv.org/abs/0905.2177), original author abstract checked. The family and field-size versus genus restrictions and heuristic runtime assumptions preclude interpreting that bound as a general prime-field genus-one theorem.

The charter's distinction is unchanged: integer smoothness concerns prime factors of integer labels, polynomial smoothness concerns irreducible factor degrees over a specified field, divisor smoothness concerns residue degrees of actual closed-point support. The latter requires geometric validity; a rational elliptic class already admits a degree-one representative. No general complexity improvement follows from these counts.

Evidence labels: proven elementary threshold, proven asymptotic statements, proven counterexample, executed exact finite synthetic validation. No conjecture advanced. Untested: independent replication, other sampling laws, geometric divisor samples, repository CI and computational complexity implications. No deployed curves, real keys, solver or automatic merge.
