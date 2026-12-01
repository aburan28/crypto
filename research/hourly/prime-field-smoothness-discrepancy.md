# Prime-field smoothness: exact class-distribution discrepancy

Run 11, 2026-12-01. Follow-up to charter #6207 and #6391, both confirmed merged. Read the main charter and prior-result sections of all ten previous notes (invariance, fiber-support, residue-degree, twist-parity, class-fibers, degree3, uniformity, zeta-limit, squarefree, affine-multisets). Bounded PR searches for open affine multiset work, smoothness/Parseval and smoothness/chi-square returned no matches. Not comprehensive novelty clearance.

## Proven: a common quantitative consistency check

Let G be a finite abelian group of order N>1, and choose one of four uniform sampling laws: subsets or multisets of size d, on all of G or on G without its identity. For comparison use 1<=d<=N-1. Let S(t) count samples with sum t, C be the number of samples, and P(t)=S(t)/C. The chi-square divergence from uniform U is D=N sum_t P(t)^2-1 (not the unnormalized Pearson test statistic). It is zero exactly for uniformity. Let a_m count elements of exact order m in G. Then

    D = C^(-2) sum_{m>1} a_m |f_m|^2,

where f_m is the degree-d coefficient in the following character generating functions (character of order m):

| Law | Generating function | C |
|---|---|---|
| Full subset | (1-(-z)^m)^(N/m) | binom(N,d) |
| Full multiset | (1-z^m)^(-N/m) | binom(N+d-1,d) |
| Affine subset | (1-(-z)^m)^(N/m)/(1+z) | binom(N-1,d) |
| Affine multiset | (1-z)/(1-z^m)^(N/m) | binom(N+d-2,d) |

Proof: for the unnormalized Fourier transform S_hat(chi)=sum_t S(t)chi(t), the trivial coefficient is C. Orthogonality yields N sum_t S(t)^2 = sum_chi |S_hat(chi)|^2. Each nontrivial character of order m has all m-th roots equally often as values on G; its contribution is the displayed coefficient, by the published subset and multisubset generating functions. The dual group is isomorphic to G, so precisely a_m characters have order m. Subtract C^2 and divide by C^2. No independence assumption. In particular, TV(P,U)<=sqrt(D)/2 by Cauchy-Schwarz. This is a counting identity, not a computational advantage.

## Negative result

Equal group order and equal sample count do not determine discrepancy. For degree two, C8 and C2 x C4 each have 28 full subsets but divergences 1/49 and 3/49 respectively; their 36 full multisets have divergences 1/81 and 1/27. This is consistent with the earlier torsion-based TV counterexamples. Also the affine subset and multiset laws cannot be compared solely by whether they are exactly uniform: nonuniform cases can differ in magnitude. These are abstract groups; no curve realization or subgroup-based sampler is assumed.

## Executed exact synthetic validation

Python 3.13.5 standard library; rustc was absent from PATH. Exhaustive enumeration in eight abstract groups for d=1..min(6,N-1), all four laws. The left side was computed by direct class counts, independently of the right side's character-order histogram. 152 sampler cases, 1,240 class counts and 62,863 samples; every assertion passed. Reproduction:

~~~python
from collections import Counter
from itertools import product, combinations, combinations_with_replacement
from math import comb, gcd, lcm
from fractions import Fraction

groups = [(2,), (5,), (8,), (9,), (2,2), (2,4), (3,3), (2,6)]
cases = classes = samples = 0
for mod in groups:
    G = list(product(*(range(m) for m in mod)))
    N = len(G)
    orders = Counter(lcm(*(m//gcd(m,x) for m,x in zip(mod,t))) for t in G)
    for d in range(1, min(6,N-1)+1):
        values = []
        for affine in (False, True):
            D = G[1:] if affine else G
            for multi in (False, True):
                enum = combinations_with_replacement if multi else combinations
                S = Counter(tuple(sum(t[i] for t in xs)%m for i,m in enumerate(mod))
                            for xs in enum(D,d))
                C = comb(len(D)+d-1,d) if multi else comb(len(D),d)
                assert sum(S.values()) == C
                def f(m):
                    h,j = divmod(d,m)
                    if multi:
                        if j == 0: return comb(N//m+h-1,h)
                        if affine and j == 1: return -comb(N//m+h-1,h)
                        return 0
                    if affine: return comb(N//m-1,h)
                    return comb(N//m,h) if j == 0 else 0
                predicted = sum(a*f(m)**2 for m,a in orders.items() if m>1)
                actual = N*sum(S[t]**2 for t in G)-C*C
                assert actual == predicted
                values.append(str(Fraction(actual,C*C)))
                cases += 1; classes += N; samples += C
        if d == 2: print(mod, *values)
print('sampler cases, class counts, samples:', cases, classes, samples)
~~~

Output columns: full subset, full multiset, affine subset, affine multiset.

~~~
(5,) 0 0 1/9 0
(8,) 1/49 1/81 5/147 1/49
(9,) 0 0 1/98 0
(2, 2) 1/3 3/25 1/3 1/3
(2, 4) 3/49 1/27 31/441 3/49
(3, 3) 0 0 1/98 0
(2, 6) 3/121 3/169 83/3025 3/121
sampler cases, class counts, samples: 152 1240 62863
~~~

## Original literature and limitations

* M. Kosters, The subset sum problem for finite abelian groups, https://arxiv.org/abs/1112.6294 (2011 preprint, 2013 journal). Original PDF theorem 2.3 and theorem 3.1 inspected, including page 3 image. Subset counts and omission formulas are established prior art.
* A. Muratovic-Ribic and Q. Wang, The multisubset sum problem for finite abelian groups (2015), https://arxiv.org/abs/1305.3259 and https://doi.org/10.26493/1855-3974.566.0da . Original PDF page 3 inspected, including the zero-exclusion generating function. The discrepancy formula is an elementary Parseval consequence, not a new enumeration theorem.
* H. Liu, C. Tang, C. Fan and Z. Zhou, When Do Subset Sums in Finite Abelian Groups Support 2-Designs?, https://arxiv.org/abs/2607.24426 , preprint dated July 27, 2026. Author abstract and introduction inspected. Concerns block designs for fixed-sum subsets, not a classical elliptic index-calculus complexity theorem; peer-reviewed publication not established in this run.
* M. J. Jacobson et al., Analysis of the Xedni Calculus Attack (2000), https://doi.org/10.1023/A%3A1008312401197 . Publisher abstract inspected; negative asymptotic conclusion is specific to the studied lifting construction.
* I. Semaev, Summation polynomials and the discrete logarithm problem on elliptic curves (2004), https://eprint.iacr.org/2004/031 . Indexed author abstract checked; faster-than-Pollard proposal depends on efficient bounded polynomial solving.
* A. Enge, P. Gaudry, E. Thome, An L(1/3) Discrete Logarithm Algorithm for Low Degree Curves, https://arxiv.org/abs/0905.2177 . Original abstract checked; growing-genus and field-growth restrictions and heuristic complexity, not a fixed genus-one result.

Integer smoothness concerns prime factors of integer labels, polynomial smoothness irreducible factor degrees, and divisor smoothness closed-point degrees. None of the combinatorial discrepancy checks equates these predicates. Full rational support or all but the identity is not a reduced-size factor base. A bounded literature search did not establish a new applicable classical prime-field complexity bound.

Evidence labels: proven elementary identity and negative information-loss result; exact executed finite synthetic observations; no new conjecture or proposed algorithm. Untested: independent replication, geometric divisor sampling, general restricted supports, repository CI and computational complexity implications. No deployed curves, real keys, solver or automatic merge.
