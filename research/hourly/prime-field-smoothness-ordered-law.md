# Prime-field smoothness: ordered versus multiset affine sampling

Run 12, 2026-12-01. Follow-up to merged #6207 and #6394 (both states verified). Read the charter and prior-result sections of eleven notes on main: invariance, fiber-support, residue-degree, twist-parity, class-fibers, degree3, uniformity, zeta-limit, squarefree, affine-multisets, discrepancy. The uniformity note already contrasts full-support ordered draws with multisets; this note treats identity-excluded draws and compares quantitative discrepancies. Bounded PR-title searches for ordered/smoothness and class-distribution found no matching continuation. Not comprehensive novelty clearance.

## Proven: exact ordered sampling law

Let G be a finite abelian group of order N>1, with identity O. Choose d>=1 independent uniform elements of G without O, and let A_d(t) count ordered tuples of sum t. Set C=(N-1)^d. Then

    N A_d(t) = C + (-1)^d (N 1_{t=O} - 1).

Proof without Fourier analysis: A_0 is the point mass at O. For d>=0, A_(d+1)(t)=(N-1)^d-A_d(t), since summing A_d(t-x) over x in G gives its total, and the excluded x=O subtracts A_d(t). Induction proves the formula. Dividing by C and summing absolute deviations yields the exact total variation (half L1)

    TV(P_ordered,U)=(N-1)/(N (N-1)^d).

The chi-square divergence N sum_t P_ordered(t)^2 - 1 equals (N-1)/(N-1)^(2d), by substitution. This is the elementary complete-graph walk, not a novel random-walk theorem. For N=2 the distribution is a point mass at every degree and does not converge to uniform. For N>2 the deviation decreases geometrically in d, but is never exactly zero at finite d. All same-order groups have the same discrepancy for this sampler, unlike uniform multisets (Run 11).

## Proven: prime-order comparison and negative result

For prime order N, the earlier affine multiset note gives N M_d(t)=B+c(N 1_{t=O}-1), where B=binom(N+d-2,d) and c=1 if d=0 mod N, -1 if d=1 mod N, and 0 otherwise. Subtract the normalized laws directly to obtain

    TV(P_ordered,P_multiset)=(N-1)/N * |(-1)^d/C-c/B|.

There is no universal dominance ordering of their distances to uniform. In abstract C5 at d=2, the multiset law is exactly uniform, whereas the ordered law has TV 1/20. At d=5 the ordered law has TV 1/1280 and the multiset law has TV 1/70. These are exact counts. Forgetting order from independent draws does not produce a uniform multiset law: a multiset of multiplicities k_x is weighted by d! / product k_x!, rather than one. The same full affine support and degree do not specify the class distribution. The relevant distinctions are sampling weights, multiplicity and identity inclusion, not a new geometric smoothness predicate.

## Executed synthetic validation

Python 3.13.5 standard library (rustc not on PATH). Eight abstract groups of order 2 through 9; degrees 1 through 5. Exhaustive ordered tuple and multiset enumeration: 40 paired cases, 230 class counts per sampler, 87,786 tuples and 3,534 multisets. All assertions passed. No curve realization assumed.

Reproduce with the following executed script:

~~~python
from collections import Counter
from itertools import product, combinations_with_replacement
from fractions import Fraction
from math import comb, gcd
cases=classes=tuples=multisets=0
for mod in [(2,), (3,), (5,), (7,), (8,), (2,2), (2,4), (3,3)]:
    G=list(product(*(range(m) for m in mod)))
    N=len(G); O=G[0]; D=G[1:]
    def total(xs):
        return tuple(sum(x[i] for x in xs)%m for i,m in enumerate(mod))
    def tv(S,C):
        return sum(abs(Fraction(S[t],C)-Fraction(1,N)) for t in G)/2
    for d in range(1,6):
        A=Counter(total(xs) for xs in product(D,repeat=d))
        M=Counter(total(xs) for xs in combinations_with_replacement(D,d))
        C=(N-1)**d; B=comb(N+d-2,d)
        assert sum(A.values())==C and sum(M.values())==B
        assert all(N*A[t]==C+(-1)**d*(N*int(t==O)-1) for t in G)
        assert tv(A,C)==Fraction(N-1,N*C)
        assert (tv(M,B)==0)==(gcd(N,d*(d-1))==1)
        if N in (2,3,5,7):
            c=int(d%N==0)-int(d%N==1)
            assert all(N*M[t]==B+c*(N*int(t==O)-1) for t in G)
            assert sum(abs(Fraction(A[t],C)-Fraction(M[t],B)) for t in G)/2 == Fraction(N-1,N)*abs(Fraction((-1)**d,C)-Fraction(c,B))
        if mod==(5,) and d in (2,5): print('C5',d,tv(A,C),tv(M,B))
        cases+=1; classes+=N; tuples+=C; multisets+=B
print(cases,classes,tuples,multisets)
~~~

Output:

~~~
C5 2 1/20 0
C5 5 1/1280 1/70
40 230 87786 3534
~~~

## Literature and limitations

* Muratovic-Ribic and Wang (2015), [The multisubset sum problem for finite abelian groups](https://doi.org/10.26493/1855-3974.566.0da), original journal abstract and [author preprint abstract](https://arxiv.org/abs/1305.3259) verified. The earlier note derives the prime-order multiset coefficient from their character counting.
* Diaconis and Saloff-Coste (1995), [Random Walks on Finite Groups: A Survey of Analytic Techniques](https://statistics.stanford.edu/technical-reports/random-walks-finite-groups-survey-analytic-techniques), author report metadata verified; general context only. The recurrence proof above is self-contained.
* Muratovic-Ribic (2024), [Applications of the Multisubset Sum Problem Over Finite Abelian Groups](https://doi.org/10.5644/SJM.20.01.09), original journal abstract verified; applications to restricted partitions, not an elliptic curve complexity theorem.
* Jacobson et al. (2000), [Analysis of the Xedni Calculus Attack](https://doi.org/10.1023/A%3A1008312401197), original publisher abstract verified; asymptotic negative result for the studied rational-lifting construction, not an impossibility theorem for all methods.

The charter distinguishes integer smoothness of coordinate labels, polynomial factor-degree smoothness and closed-point divisor support. None is interchangeable. This note isolates a probability-law distinction for the entire affine rational support viewed as an abstract group minus identity. It does not establish restricted-support decomposition probabilities, independence, complexity, or any computational advantage. No deployed curves, real keys, solvers, performance experiments or repository CI were involved. No conjecture or novelty claim is advanced. Independent replication and arbitrary supports are untested. Do not automatically merge.
