# Prime-field smoothness: exact full-support uniformity criterion

Run 7, continuation of merged #6207, #6225, #6254, #6279, #6305, #6329 and #6350 (all states checked). Read the charter and all six previous notes on main: representation invariance, fiber support, residue degree, twist parity, degree-two class fibers and degree-three class bias. Bounded searches for degree-four smoothness PRs, open prime-field smoothness PRs and the degree-four filename did not identify a duplicate hourly continuation. No comprehensive novelty clearance is claimed.

## Proven (elementary derivation of known combinatorics)

Let G be any finite abelian group of order N and d>=1. S_d(T) counts unordered multisets of d elements of G with sum T, repetitions and zero permitted. Then uniform sampling of these multisets gives a uniform sum if and only if gcd(d,N)=1.

Proof: translation of every entry by a changes the sum by d*a, giving a bijection between fibers separated by d*a. If gcd(d,N)=1, multiplication by d is bijective and all fibers have the same size.

For the converse, apply Burnside to permutations of d entries of ordered tuples with sum T. A permutation with c cycles of lengths l_1,...,l_c fixes tuples identified with solutions of sum l_j*x_j=T. The image of this homomorphism G^c -> G equals mG where m=gcd(l_1,...,l_c), by Bezout. Every nonempty fiber has size N^c/|mG|, independent of T. Thus every fixed-point count is maximal at T=0. If a prime ell divides gcd(d,N), choose T outside ell G, which is proper by Cauchy's theorem and finiteness. The permutation with d/ell cycles of length ell has no fixed tuples for this T, but a positive fixed count at zero. All other contributions at T are at most their contributions at zero. The Burnside average is therefore strictly smaller at T than at zero.

For a smooth projective genus-one curve E/F_p with rational identity O, p>3, set G=E(F_p). Uniform rational effective divisors of degree d have uniform classes [D-dO] before filtering, since Riemann-Roch gives dimension d in each degree-d class, hence (p^d-1)/(p-1) effective representatives per class. Conditioning on support entirely in E(F_p) is exactly uniform multiset sampling, so the same necessary and sufficient criterion applies. This concerns full rational support including infinity, not reduced representatives or restricted factor bases.

In contrast, d independent uniform ordered draws from G always give a uniform sum (condition on the first d-1 entries). Forgetting order after independent draws weights multisets by orbit sizes; it does not sample them uniformly. Thus the two samplers must not be conflated.

## Proven: degree-four specialization

Write F_j(T)=#{x in G:j*x=T}. The five cycle types of S_4, with multiplicities 1,6,3,8,6, have fixed-point counts N^3,N^2,N*F_2(T),N,F_4(T), respectively (cycle types 1+1+1+1,2+1+1,2+2,3+1,4). Burnside gives

    24 S_4(T)=N^3+6N^2+3N F_2(T)+8N+6F_4(T).

In particular degree-four bias depends on the doubling and quadrupling images. There can be three distinct fiber sizes, unlike the two-size degree-three case. The conditional sum law is S_4(T)/binom(N+3,4). This is a special case of existing multiset enumeration theory, not a new literature theorem.

## Executed exact synthetic validation

Seven abstract group fixtures, degrees 1 through 6. Exhaustive multiset enumeration, exact arithmetic. All 42 group-degree cases, 330 class counts and 35,245 multisets accounted for; every uniformity criterion, zero-maximality check and degree-four identity passed. No elliptic-curve realization assumed. Degree-four results (histogram entries count:classes):

| G | N | Multisets | Histogram | TV to uniform |
|---|---:|---:|---|---|
| C5 | 5 | 70 | 14:5 | 0 |
| C8 | 8 | 330 | 40:4,42:2,43:2 | 1/66 |
| C9 | 9 | 495 | 55:9 | 0 |
| C2 x C2 | 4 | 35 | 8:3,11:1 | 9/140 |
| C2 x C4 | 8 | 330 | 40:6,44:1,46:1 | 1/44 |
| C3 x C3 | 9 | 495 | 55:9 | 0 |
| C2 x C6 | 12 | 1365 | 112:9,119:3 | 3/260 |

Reproduce with Python 3.13.5 standard library (executed; rustc not on PATH). TV convention is half the L1 distance.

```python
from itertools import product, combinations_with_replacement
from collections import Counter
from math import gcd, comb
from fractions import Fraction
cases=classes=total=0
for mod in [(5,), (8,), (9,), (2,2), (2,4), (3,3), (2,6)]:
 G=list(product(*(range(m) for m in mod))); N=len(G); zero=(0,)*len(mod)
 def add(*xs): return tuple(sum(v)%m for v,m in zip(zip(*xs),mod))
 F2=Counter(add(x,x) for x in G); F4=Counter(add(x,x,x,x) for x in G)
 for d in range(1,7):
  S=Counter(add(*t) for t in combinations_with_replacement(G,d)); C=comb(N+d-1,d)
  assert sum(S.values())==C
  assert (len({S[t] for t in G})==1)==(gcd(d,N)==1)
  assert S[zero]==max(S.values())
  if d==4:
   assert all(24*S[t]==N**3+6*N*N+3*N*F2[t]+8*N+6*F4[t] for t in G)
   tv=sum(abs(Fraction(S[t],C)-Fraction(1,N)) for t in G)/2
   print(mod,N,C,sorted(Counter(S.values()).items()),tv)
  cases+=1;classes+=N;total+=C
print(cases,classes,total)
```

## Original literature and scope

* A. Muratovic-Ribic and Q. Wang, The multisubset sum problem for finite abelian groups, Ars Mathematica Contemporanea 8 (2015), 417–423, https://doi.org/10.26493/1855-3974.566.0da . Original preprint https://arxiv.org/pdf/1305.3259 , Theorem 1 and Remark 1 (pages 2–3) inspected. General exact formula and coprime uniformity are prior art. The Burnside derivation above gives an elementary necessity proof and degree-four specialization for the audit, without any novelty claim.
* P. Bruin, Computing in Jacobians of projective curves over finite fields, Math. Comp. 82 (2013), 1711–1756, https://arxiv.org/abs/1003.2563 . Author abstract checked: uniform divisor generation and uniform Jacobian point generation are separate operations.
* P. Gaudry, An Algorithm for Solving the Discrete Log Problem on Hyperelliptic Curves (2000), https://doi.org/10.1007/3-540-45539-6_2 . Publisher access failed in this run; author abstract indexed elsewhere and previous notes describe the valid reduced divisor support setting. No new proof review claimed.
* M. J. Jacobson et al., Analysis of the Xedni Calculus Attack (2000), https://doi.org/10.1023/A%3A1008312401197 . Publisher abstract checked: the negative asymptotic conclusion is about the analyzed lifting method, not a universal impossibility theorem.
* I. Semaev, Summation polynomials and the discrete logarithm problem on elliptic curves (2004), https://eprint.iacr.org/2004/031 . Author abstract checked: speedup is conditional on efficient bounded modular polynomial solving.
* A. Enge, P. Gaudry and E. Thome, An L(1/3) Discrete Logarithm Algorithm for Low Degree Curves, https://arxiv.org/abs/0905.2177 . Author abstract checked: restricted growing-genus families and heuristic assumptions, not a prime-field genus-one bound.

Integer smoothness refers to prime factors of integer labels, polynomial smoothness to irreducible factor degrees, and divisor smoothness to closed-point residue degrees. These are distinct predicates, as shown in prior notes. Full rational support is not a reduced-size factor base; every rational elliptic class already admits a degree-one representative after shifting by O. Uniformity does not establish efficient relation sampling, independence or an attack advantage. A bounded recent literature search did not identify an applicable new classical prime-field complexity theorem; this is not an exhaustive survey.

Evidence labels: proofs (all-degree criterion, sampling distinction, degree-four identity); empirical exact synthetic census; negative result (ordering/weighting cannot be ignored); untested (restricted supports, other sampling distributions, geometric degree-four enumeration, runtime and relation independence). No conjecture, deployed curve, real key, solver, speedup, novelty or CI claim. Do not automatically merge.
