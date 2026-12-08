# Prime-field smoothness: effective degree-two divisors and class-conditioning bias

Run 5; follow-up to merged #6207, #6225, #6254, #6279 and #6305 (states checked). Read the charter and all four preceding notes on main: [representation](prime-field-smoothness-invariance.md), [linear fibers](prime-field-smoothness-fiber-support.md), [residue degree](prime-field-smoothness-residue-degree.md), [twist parity](prime-field-smoothness-twist-parity.md). Bounded default-branch searches for degree-two smooth divisor classes, smoothness class bias and the proposed filename, plus open smoothness PR search, found no matching hourly continuation. This is not comprehensive prior-art clearance. The repository contains other subgroup smoothness audits; this note is restricted to the full rational group and effective degree two.

## Proven: class-conditioned support census

Let E/F_p be smooth projective of genus one with rational identity O, p>3, G=E(F_p), N=|G|, and T in G. Identify Pic^2 with G by D -> [D-2O]. Count effective rational divisors of degree exactly two, including infinity and multiplicities (not reduced Mumford representatives). Every class T has exactly p+1 such divisors: choose representative T+O. By Riemann-Roch, its space of sections has dimension two, because the complementary divisor has negative degree. The nonzero rational sections modulo F_p* give the effective representatives bijectively.

Let S(T) count the degree-one-supported representatives, and U(T) count representatives that consist of a single degree-two closed point. These are the only two possibilities. An ordered pair (P,Q) of rational points has class T exactly when Q=T-P. There are N such ordered pairs. The swap involution fixes precisely the F(T)=#{P in G: 2P=T} diagonal pairs. Orbit counting gives

    S(T) = (N+F(T))/2,
    U(T) = p+1-S(T).

Writing k=|G[2]|, F(T)=k for T in 2G and zero otherwise, since a nonempty fiber of doubling is a coset of its kernel. Thus if k>1, conditioning uniformly sampled degree-two effective divisors on degree-one support changes the class distribution; the classwise smoothness probabilities differ by k/(2(p+1)). For k=1 the probability is constant. Before conditioning, the class distribution is exactly uniform. After conditioning, the probability of T is S(T)/binom(N+1,2).

This is a negative result against automatic independence of smoothness and divisor class. It is not a claim about reduced divisors, arbitrary factor bases, or a subgroup-conditioned relation sampler. In particular the full set of rational points is not a reduced-size factor base, and every rational elliptic class already has a degree-one representative after shifting by O. Integer coordinate smoothness and polynomial smoothness remain distinct predicates as established in the earlier notes. A nontrivial bias in this artificial sample does not imply a computational advantage.

## Executed exact synthetic census

Enumerate three nonsingular equations y^2=x^3+Ax+B over F_5, and their points over F_25. Independently enumerate unordered rational pairs (including repeated points and O) and nonfixed Frobenius orbits of size two. Compute class counts by the ordinary group law solely on these toy models. Assert all classes obey the two identities, the degree-two orbit total agrees with the extension point count, and all outputs lie in G.

| A,B | N | #E(F_25) | k | Classes with (S,U) |
|---|---:|---:|---:|---|
| 4,0 | 8 | 32 | 4 | 6 x (4,2); 2 x (6,0) |
| 1,1 | 9 | 27 | 1 | 9 x (5,1) |
| 2,0 | 2 | 20 | 2 | 1 x (1,5); 1 x (2,4) |

All 19 classwise checks passed. Totals: 84 unordered rational pairs (36+45+3) and 30 quadratic closed points (12+9+9), or 114 effective divisors. The odd-order model is a negative control for bias; the first model exhibits exact probabilities 2/3 and 1. These are exhaustive toy counts, not estimates of cryptographic relation distributions.

Reproduce (Python 3.13.5 standard library; executed locally; rustc not on PATH):
```python
from itertools import combinations_with_replacement, product
from collections import Counter
p=5
# F25 represented by a+bt, t^2=2.
K=list(product(range(p),repeat=2)); z=(0,0)
def c(a): return (a%p,0)
def add(a,b): return tuple((x+y)%p for x,y in zip(a,b))
def neg(a): return tuple(-x%p for x in a)
def sub(a,b): return add(a,neg(b))
def mul(a,b): return ((a[0]*b[0]+2*a[1]*b[1])%p,(a[0]*b[1]+a[1]*b[0])%p)
def div(a,b): return mul(a,next(x for x in K if mul(b,x)==c(1)))
def frob(P): return None if P is None else tuple((a,-b%p) for a,b in P)
for A,B in [(4,0),(1,1),(2,0)]:
    assert (4*A**3+27*B**2)%p
    def rhs(x): return add(add(mul(mul(x,x),x),mul(c(A),x)),c(B))
    E=[None]+[(x,y) for x,y in product(K,repeat=2) if mul(y,y)==rhs(x)]
    G=[P for P in E if frob(P)==P]
    def plus(P,Q):
        if P is None:return Q
        if Q is None:return P
        x,y=P; u,v=Q
        if x==u and add(y,v)==z:return None
        m=div(add(mul(c(3),mul(x,x)),c(A)),mul(c(2),y)) if P==Q else div(sub(v,y),sub(u,x))
        w=sub(sub(mul(m,m),x),u)
        return w,sub(mul(m,sub(x,w)),y)
    S=Counter(plus(P,Q) for P,Q in combinations_with_replacement(G,2))
    F=Counter(plus(P,P) for P in G)
    U=Counter(plus(P,frob(P)) for P in E if P not in G and P<frob(P))
    assert set(S)|set(U)<=set(G)
    assert sum(U.values())*2==len(E)-len(G)
    assert all(2*S[T]==len(G)+F[T] and S[T]+U[T]==p+1 for T in G)
    print(A,B,len(G),len(E),F[None],sorted(Counter((S[T],U[T]) for T in G).items()))
```

## Literature and claim boundaries

* P. Gaudry, An Algorithm for Solving the Discrete Log Problem on Hyperelliptic Curves (EUROCRYPT 2000), https://doi.org/10.1007/3-540-45539-6_2 . Definitions 3–4 and Proposition 3 checked in indexed original text at https://scispace.com/papers/an-algorithm-for-solving-the-discrete-log-problem-on-3dof9vd72e . The published definition concerns degrees of prime support; the algorithm uses reduced representatives, unlike this effective-divisor census.
* K. Khuri-Makdisi, Linear algebra algorithms for divisors on an algebraic curve, Math. Comp. 73 (2004), 333–357, https://doi.org/10.1090/S0025-5718-03-01567-9 . Publisher abstract checked. Provides a geometric effective-divisor representation framework; the elementary genus-one count above follows directly from Riemann-Roch, not an asserted new theorem of that paper.
* P. Bruin, Computing in Jacobians of projective curves over finite fields, https://arxiv.org/abs/1003.2563 (2010 preprint). Author abstract checked; distinguishes uniform divisor and Jacobian-point generation in its stated scope. No implementation or algorithmic complexity claim from this paper is imported.
* M. J. Jacobson et al., Analysis of the Xedni Calculus Attack (2000), https://doi.org/10.1023/A%3A1008312401197 . Publisher abstract checked. Negative asymptotic result applies to the studied rational lifting approach, not to every possible integer smoothness predicate.

Proofs: classwise counts and bias criterion. Negative result: uniform effective-divisor sampling does not imply uniform class sampling after smoothness conditioning. Empirical observation: exact toy census with an odd-order control. Untested: restricted supports, reduced representatives in higher genus, subgroup distributions and computational costs. No new conjecture or novelty claim. No CI, real keys, deployed curves, discrete-log recovery or speedup claims. Literature review is limited to original abstracts and indexed original passages; not a comprehensive new-paper survey.
