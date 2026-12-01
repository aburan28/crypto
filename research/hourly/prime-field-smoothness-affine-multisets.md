# Prime-field smoothness: affine multiset uniformity and multiplicity dependence

Run 10, 2026-12-01. Follow-up to merged charter #6207 and #6386. Read the charter, prior-result sections of #6225, #6254, #6279, #6305, #6329, #6350, #6363, #6381, and the full #6386 note. All nine preceding PRs were verified merged. Bounded PR-title and follow-up searches found no matching affine multiset continuation. This is a counting consistency audit, not a claim of new combinatorial prior art.

## Proven: exact uniformity criterion after removing the identity

Let G be a finite abelian group of order N>1, with identity O. Let A_d(t) count unordered multisets of d elements of G excluding O with sum t. For an elliptic curve with rational origin this counts effective divisors of degree d supported on affine rational points, allowing multiplicity, in class [D-dO]=t. The sampling law is uniform over multisets, not ordered tuples. For d>=1,

    A_d is constant on G iff gcd(N,d(d-1))=1.

Proof: the character transform for a character chi of order m is the coefficient of z^d in

    product_{x!=O} (1-chi(x)z)^(-1) = (1-z)/(1-z^m)^(N/m).

The right hand side is the published generating function of Muratovic-Ribic and Wang, specialized per character. For m>1 its degree-d coefficient is nonzero precisely when m divides d or d-1 (these cases cannot overlap). If m divides d, the coefficient is binom(N/m+d/m-1,d/m); if m divides d-1, it is -binom(N/m+(d-1)/m-1,(d-1)/m). All other coefficients vanish. Character orthogonality gives uniformity iff all nontrivial coefficients vanish. A prime dividing N occurs as a character order, which proves necessity; all character orders divide N, which proves sufficiency.

Alternatively A_d(t)=M_d(t)-M_(d-1)(t), where M denotes multisets including O. The difference identity is exact because removing one copy of O from a multiset that contains it is a bijection onto full-support multisets of size d-1 with the same sum. Unlike a squarefree divisor, a multiset may contain more than one copy of O.

Corollary: if N is even there is no such degree. For odd N, the proportion of residue classes of d modulo rad(N) satisfying the criterion is product_{prime ell|N} (ell-2)/ell, by CRT, since both 0 and 1 are forbidden modulo each prime. This proportion describes degrees, not sampled divisors.

## Proven: prime-order exact deviation

For G cyclic of prime order ell, write C=binom(ell+d-2,d) and c=1 if d=0 mod ell, -1 if d=1 mod ell, and 0 otherwise. Every nontrivial character has order ell and transform c. Fourier inversion gives

    ell*A_d(t) = C+c*(ell*1_{t=O}-1).

Thus the total variation distance between the induced class distribution and uniform is |c|*(ell-1)/(ell*C). This also shows exact nonuniformity can be quantitatively very small; it should not be conflated with a useful distinguishing advantage.

## Negative result: sampling law cannot be omitted

Run 9 established that uniform affine squarefree sampling is never exactly uniform over classes for 1<=d<=N-1. The new criterion shows that allowing multiplicities can restore exact uniformity under the same support restriction. For example on abstract C5 at degree 2, the ten affine multisets have exactly two representatives in every class, while the six affine distinct-element subsets cannot be uniformly allocated to five classes. Neither the geometric support threshold nor the degree alone specifies the distribution. This is a statement about the entire rational support minus one point, not a restricted-size factor base or the cost of finding representations.

## Executed synthetic validation

Ten abstract abelian groups of orders 2 through 10, degrees 1 through 8. Exhaustive enumeration of affine and full-support multisets. Verified cardinality, difference recurrence, exact iff criterion, prime-order class formula and exact TV. Python 3.13.5 standard library used; rustc not on PATH and no Rust implementation was attempted for this small note. No elliptic curve realization assumed.

Reproduce (executed script):

~~~python
from collections import Counter
from itertools import product, combinations_with_replacement
from math import comb, gcd
from fractions import Fraction

cases = classes = total = uniform = prime_checks = 0
for mod in [(2,), (3,), (5,), (7,), (8,), (9,), (2,2), (2,3), (3,3), (2,5)]:
    G = list(product(*(range(m) for m in mod)))
    N = len(G)
    O = G[0]
    def counts(D, d):
        return Counter(tuple(sum(x[i] for x in xs) % m
                             for i, m in enumerate(mod))
                       for xs in combinations_with_replacement(D, d))
    prev = Counter({O: 1})
    u = 0
    for d in range(1, 9):
        A = counts(G[1:], d)
        M = counts(G, d)
        C = comb(N+d-2, d)
        assert sum(A.values()) == C
        assert all(A[t] == M[t]-prev[t] for t in G)
        isUniform = len({A[t] for t in G}) == 1
        assert isUniform == (gcd(N,d*(d-1)) == 1)
        if N in (2,3,5,7):
            c = int(d % N == 0) - int(d % N == 1)
            assert all(N*A[t] == C+c*(N*int(t==O)-1) for t in G)
            tv = sum(abs(Fraction(A[t], C)-Fraction(1,N)) for t in G)/2
            assert tv == Fraction(abs(c)*(N-1), N*C)
            prime_checks += 1
        cases += 1
        classes += N
        total += C
        u += isUniform
        prev = M
    uniform += u
    print(mod, 'uniform degrees in 1..8:', u)
print('cases, class counts, affine multisets, uniform cases, prime checks:',
      cases, classes, total, uniform, prime_checks)
~~~

Output:

~~~
(2,) uniform degrees in 1..8: 0
(3,) uniform degrees in 1..8: 3
(5,) uniform degrees in 1..8: 5
(7,) uniform degrees in 1..8: 5
(8,) uniform degrees in 1..8: 0
(9,) uniform degrees in 1..8: 3
(2, 2) uniform degrees in 1..8: 0
(2, 3) uniform degrees in 1..8: 0
(3, 3) uniform degrees in 1..8: 3
(2, 5) uniform degrees in 1..8: 0
cases, class counts, affine multisets, uniform cases, prime checks: 80 504 61479 19 32
~~~

## Original literature and barriers

* A. Muratovic-Ribic and Q. Wang, The multisubset sum problem for finite abelian groups, Ars Mathematica Contemporanea 8 (2015), 417-423, https://doi.org/10.26493/1855-3974.566.0da . Author preprint https://arxiv.org/pdf/1305.3259 ; inspected Theorem 1 proof text and page 3 image, where the generating function excluding zero and exact counts appear explicitly. The uniformity criterion and prime-order TV are elementary consequences of that prior art, not claims of a new general enumeration theorem.
* M. Kosters, The subset sum problem for finite abelian groups, https://arxiv.org/abs/1112.6294 (2011 preprint; journal 2013). Original abstract checked: counts distinct subsets including the zero-excluded variant. Run 9 gives the squarefree contrast.
* P. Bruin, Computing in Jacobians of projective curves over finite fields, https://arxiv.org/abs/1003.2563 (2010 preprint, 2013 publication). Original abstract checked; uniform divisor and Jacobian point generation are separate operations.
* M. J. Jacobson et al., Analysis of the Xedni Calculus Attack (2000), https://doi.org/10.1023/A%3A1008312401197 . Publisher abstract checked: negative asymptotic conclusion applies to the lifting construction analyzed, not to all integer smoothness ideas.
* I. Semaev, Summation polynomials and the discrete logarithm problem on elliptic curves (2004), https://eprint.iacr.org/2004/031 . Indexed original abstract checked: speedup conditional on efficient bounded modular polynomial solving.
* A. Enge, P. Gaudry and E. Thome, An L(1/3) Discrete Logarithm Algorithm for Low Degree Curves, https://arxiv.org/abs/0905.2177 . Original abstract checked: restricted growing-genus families with controlled field growth and heuristic complexity assumptions, not a prime-field genus-one bound.

Bounded recent searches for classical prime-field elliptic index calculus did not establish a new applicable complexity theorem; not a comprehensive survey. Integer smoothness concerns prime factors of integer labels, polynomial smoothness irreducible-factor degrees over a field, and divisor smoothness closed-point degrees. The three are not equivalent. Even the last notion needs a specified sampling law before class statistics are meaningful. Every rational genus-one class has a degree-one representative after shifting by O, so counting all rational support does not supply a reduced-size factor base.

Evidence: proven elementary consequences of published generating functions, exact executed finite synthetic census, negative result against ignoring multiplicities. Untested: geometric enumeration on curves, independent replay, arbitrary restricted support, runtime and repository CI. No conjecture, attack implementation, deployed curve, real key, speedup or novelty claim. Do not automatically merge.
