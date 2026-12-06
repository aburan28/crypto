# Prime-field smoothness: degree-three effective divisor class bias

Run 6. Follow-up to #6207, #6225, #6254, #6279, #6305 and #6329 (all six verified merged). Read the current [charter](prime-field-smoothness.md) and all five previous notes on main: [representation](prime-field-smoothness-invariance.md), [fibers](prime-field-smoothness-fiber-support.md), [residue degree](prime-field-smoothness-residue-degree.md), [twist parity](prime-field-smoothness-twist-parity.md), [degree-two class fibers](prime-field-smoothness-class-fibers.md). Bounded PR searches for degree-three smoothness, multisubset and class-conditioning did not identify a duplicate hourly note. This is not exhaustive repository or prior-art clearance.

## Proven: exact support partition counts

Let E/F_p be a smooth projective genus-one curve with rational identity O, p>3, G=E(F_p), N=|G|. For each T in G, count rational effective divisors D of degree exactly three with [D-3O]=T. Infinity and multiplicities are included. The support partitions are 1+1+1, 1+2, and 3. Riemann-Roch gives dim L(T+2O)=3, hence each class has p^2+p+1 effective representatives (nonzero rational sections modulo nonzero scalar).

Write F_3(T)=#{P in G: 3P=T}, k=|G[3]| and B_2=(#E(F_{p^2})-N)/2. Then the three counts respectively are

    S(T) = (N^2+3N+2 F_3(T))/6,
    M(T) = B_2,
    U(T) = p^2+p+1-S(T)-B_2.

Proof of S: apply Burnside's lemma to permutations of ordered triples with sum T. The identity fixes N^2 triples (choose two entries freely); each of three transpositions fixes N triples (choose the repeated entry and determine the third); each of two 3-cycles fixes F_3(T) triples. Orbits are precisely unordered triples allowing multiplicities. Proof of M: for every degree-two closed point Q there is exactly one rational point P with [P-O]=T-[Q-2O]. Their supports cannot coincide since Q has residue degree two. The count B_2 follows by grouping nonrational F_{p^2} points into Frobenius orbits of size two. U is the complement. No random-root or independence assumption is made.

Since F_3(T)=k for T in 3G and zero otherwise, the fully rational support probability gap is k/(3(p^2+p+1)) when k>1, and zero when k=1 (there is no outside class in the latter case). Support of type 1+2 alone has exactly class-independent counts. The smoothness gap for support degree at most two is identical to the degree-one gap.

## Proven: exact total variation for fully rational support conditioning

Before filtering, uniform effective degree-three divisors yield uniform classes. After conditioning on support degrees all equal to one, their distribution is pi(T)=S(T)/binom(N+2,3). The mean of S(T) is (N+1)(N+2)/6, since the sum over T of F_3(T) is N. Thus S(T) minus its mean equals (F_3(T)-1)/3. There are N/k classes with F_3(T)=k. In the convention TV(pi,uniform)=1/2 sum_T |pi(T)-1/N|, this proves

    TV = 2(k-1)/(k(N+1)(N+2)).

In particular degree-three smoothness conditioning is exactly uniform if and only if multiplication by 3 is bijective on G. Nontrivial 2-torsion by itself does not imply bias at degree three. For fixed degree three and growing N the TV is O(N^-2), irrespective of k. This is a distributional statement for the full rational support set, not a computational complexity statement.

## Executed bounded synthetic validation

Python 3.13.5 standard library, rustc not on PATH. Exhausted unordered triples in five abstract finite abelian groups, not an elliptic-curve arithmetic experiment. Compared the direct multiset count with the Burnside formula for every class and verified TV using exact fractions. These groups serve as abstract group fixtures (no curve realization is asserted).

| Group | N | k | Triples | Distribution of S (count:classes) | TV |
|---|---:|---:|---:|---|---|
| C8 | 8 | 1 | 120 | 15:8 | 0 |
| C9 | 9 | 3 | 165 | 18:6,19:3 | 2/165 |
| C3 x C3 | 9 | 9 | 165 | 18:8,21:1 | 8/495 |
| C2 x C2 | 4 | 1 | 20 | 5:4 | 0 |
| C2 x C6 | 12 | 3 | 364 | 30:8,31:4 | 2/273 |

All 834 unordered triples and 42 classes accounted for, all assertions passed. This does not independently validate the geometric M/U counts, which follow by the proof above. Reproduce:

```python
from itertools import product, combinations_with_replacement
from collections import Counter
from fractions import Fraction
from math import comb
for mod in [(8,), (9,), (3,3), (2,2), (2,6)]:
    G=list(product(*(range(m) for m in mod))); N=len(G)
    def total(*xs): return tuple(sum(v)%m for v,m in zip(zip(*xs),mod))
    S=Counter(total(*t) for t in combinations_with_replacement(G,3))
    F=Counter(total(x,x,x) for x in G)
    k=F[(0,)*len(mod)]
    assert all(6*S[t]==N*N+3*N+2*F[t] for t in G)
    C=comb(N+2,3)
    assert sum(S.values())==C
    tv=sum(abs(Fraction(S[t],C)-Fraction(1,N)) for t in G)/2
    assert tv==Fraction(2*(k-1),k*(N+1)*(N+2))
    print(mod,N,k,C,sorted(Counter(S.values()).items()),tv)
```

## Original literature and barriers

* A. Muratovic-Ribic and Q. Wang, The multisubset sum problem for finite abelian groups, Ars Mathematica Contemporanea 8 (2015), 417–423, https://doi.org/10.26493/1855-3974.566.0da . Author-hosted original PDF https://people.math.carleton.ca/~wang/papers/partitionsovergroupsV8.pdf , Corollary 2 and Lemma 2 inspected (page 3 of author PDF). The unrestricted multiset count there specializes to our S(T): the s=1 term is binom(N+2,3)/N, and the s=3 term, when present, is (F_3(T)-1)/3. This is prior art for the combinatorial formula, not a novelty claim. The geometric support partition and TV are elementary consequences derived here.
* P. Bruin, Computing in Jacobians of projective curves over finite fields, https://arxiv.org/abs/1003.2563 . Author abstract confirms separate uniform generation of divisors and Jacobian points; no complexity result is imported.
* P. Gaudry, An Algorithm for Solving the Discrete Log Problem on Hyperelliptic Curves (2000), https://doi.org/10.1007/3-540-45539-6_2 . Indexed original Proposition 3 and Definition 4 (https://scispace.com/papers/an-algorithm-for-solving-the-discrete-log-problem-on-3dof9vd72e) distinguish divisor support degrees and use reduced representatives. Our counts concern effective representatives, not that sampler.
* M. J. Jacobson et al., Analysis of the Xedni Calculus Attack (2000), https://doi.org/10.1023/A%3A1008312401197 . Publisher abstract checked: negative asymptotic conclusion is restricted to the analyzed rational lifting construction. No universal impossibility theorem for prime-field methods follows.
* A. Enge, P. Gaudry and E. Thome, An L(1/3) Discrete Logarithm Algorithm for Low Degree Curves, https://arxiv.org/abs/0905.2177 . Author abstract checked: heuristic complexity for families with low degrees relative to genus and controlled base-field growth, not a fixed-genus-one theorem.

Integer smoothness concerns prime factors of integer labels; polynomial smoothness concerns degrees of irreducible polynomial factors; divisor smoothness concerns closed-point residue degrees in valid geometric representations. The earlier notes show these predicates cannot be identified indiscriminately. The full rational point set is not a reduced-size factor base, and rational elliptic classes already have degree-one representatives after subtracting O. Neither the exact TV nor the support counts supply a relation-generation cost, relation independence, or an index-calculus advantage. A bounded recent search found no applicable new prime-field complexity theorem; this is not a comprehensive literature census.

Evidence classification: proven elementary counts and TV; exact empirical validation on abstract groups; negative result against automatic class uniformity and against inferring degree-three bias from 2-torsion alone. Untested: geometric enumeration of degree-three closed points, restricted supports, other sampling distributions and computational costs. No new conjecture, novelty, solver, deployed curve, real key, performance, CI or independent verification claim.
