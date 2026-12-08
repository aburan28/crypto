# Prime-field smoothness: squarefree rational support and the point at infinity

Run 9, 2026-12-01. Follow-up to charter #6207 and #6381, both verified merged. Read the charter and the seven preceding notes plus the degree-three note on main: representation invariance, fiber support, residue degree, twist parity, class fibers, degree three, full-support uniformity, zeta limit (eight notes total). Bounded PR-title searches for squarefree smoothness, squarefree divisor and open prime-field smoothness continuations returned no matching note. No comprehensive novelty clearance.

## Proven: sampling distinct points instead of multisets

Let G be a finite abelian group of order N>1. Let S_d(T) count d-element subsets of G of sum T, with 1<=d<=N. On a smooth projective genus-one curve with rational identity O this is the count of squarefree effective divisors with rational support and class [D-dO]=T. Here squarefree means every point has multiplicity one, not squarefreeness of an arbitrary coordinate polynomial. The uniform subset sum is uniform over G exactly when gcd(N,d)=1.

Proof (an elementary consequence of Kosters' character generating function). For a character chi of order m, the Fourier transform of S_d at chi is the coefficient of z^d in the product over x in G of (1+chi(x)z). The m-th roots of unity occur N/m times each, giving (1-(-z)^m)^(N/m). The coefficient is zero if m does not divide d; otherwise its magnitude is binom(N/m,d/m)>0. Uniformity is equivalent to vanishing of every nontrivial Fourier coefficient by character orthogonality. If gcd(N,d)=1, all such coefficients vanish. Otherwise a prime dividing gcd(N,d) occurs as the order of a character (the dual is a finite abelian group of order N), so the distribution is not uniform. This reproduces a consequence of known subset-sum counting theory rather than a literature-wide novelty claim.

## Proven negative result: dropping infinity destroys exact uniformity

Let A_d(T) count d-element subsets of G excluding the identity, for 1<=d<=N-1. This corresponds to squarefree divisors supported on affine rational points of an odd-characteristic short Weierstrass model. The Fourier generating function is now

    (1-(-z)^m)^(N/m)/(1+z)
    = (1-(-z)^m)^(N/m-1) * sum_{j=0}^{m-1}(-z)^j.

For a character of order m>1 write d=mh+j, 0<=j<m. The coefficient has magnitude binom(N/m-1,h), strictly positive because d<=N-1. In fact every nontrivial character has a nonzero coefficient. Thus no nonempty fixed-size affine-only squarefree sample in this range gives exactly uniform sums, even if gcd(N,d)=1. Equivalently, the omission of a single point can invalidate the full-support uniformity criterion. There is no statement about arbitrary restricted subsets or computation time.

An independent elementary count identity is S_d(T)=A_d(T)+A_(d-1)(T), where A_0 is the point mass at zero: partition according to inclusion of the identity.

## Proven: degree-two bias reversal

With F(T)=#{x:2x=T}, k=|G[2]|, the full squarefree count is S_2(T)=(N-F(T))/2: discard diagonal ordered pairs and divide by two. The previous multiset note instead gives (N+F(T))/2. For k>1 the direction of the bias is reversed. Under uniform squarefree sampling the total variation distance to uniform is (k-1)/(k*(N-1)), since F equals k on N/k classes and zero elsewhere. The corresponding multiset value is (k-1)/(k*(N+1)). For N>=2 these formulas apply; both vanish for odd N. In the toy group C2 x C2, the identity has zero distinct-pair representatives and four multiset representatives; distinct-pair TV is 1/4 versus multiset TV 3/20. Thus even identical degree and residue-degree threshold do not uniquely specify the class distribution: multiplicity and infinity conventions matter.

## Executed bounded validation

Eight abstract groups, orders 2 through 12, all degrees 1 through N-1. Exhaustive subsets with and without identity, checking the full-support criterion, affine nonuniformity, partition recurrence and degree-two formula and TV. No elliptic-curve realization assumed. Python 3.13.5 standard library; rustc unavailable on PATH. All assertions passed; 49 group-degree cases, 422 class counts per sampler, 5,668 full and 2,834 affine subsets.

Reproduce (exact executed script):

~~~python
from collections import Counter
from itertools import product, combinations
from math import comb, gcd
from fractions import Fraction
cases=classes=full=affine=0
for mod in [(2,), (5,), (8,), (9,), (2,2), (2,4), (3,3), (2,6)]:
    G=list(product(*(range(m) for m in mod)))
    N=len(G); O=G[0]
    def add(xs):
        return tuple(sum(x[i] for x in xs)%m for i,m in enumerate(mod))
    prev=Counter({O:1})
    for d in range(1,N):
        S=Counter(add(xs) for xs in combinations(G,d))
        A=Counter(add(xs) for xs in combinations(G[1:],d))
        assert sum(S.values())==comb(N,d)
        assert sum(A.values())==comb(N-1,d)
        assert all(S[t]==A[t]+prev[t] for t in G)
        assert (len({S[t] for t in G})==1)==(gcd(N,d)==1)
        assert len({A[t] for t in G})>1
        if d==2:
            F=Counter(add((x,x)) for x in G); k=F[O]
            assert all(2*S[t]==N-F[t] for t in G)
            tv=sum(abs(Fraction(S[t],comb(N,2))-Fraction(1,N)) for t in G)/2
            assert tv==Fraction(k-1,k*(N-1))
            print(mod,N,k,str(tv))
        prev=A
        cases+=1; classes+=N
        full+=sum(S.values()); affine+=sum(A.values())
print('group-degree cases, classes per sampler, subsets (full, affine):',cases,classes,full,affine)
~~~

Output:
~~~
(5,) 5 1 0
(8,) 8 2 1/14
(9,) 9 1 0
(2, 2) 4 4 1/4
(2, 4) 8 4 3/28
(3, 3) 9 1 0
(2, 6) 12 4 3/44
group-degree cases, classes per sampler, subsets (full, affine): 49 422 5668 2834
~~~

## Literature verification and limits

* J. Li and D. Wan, Counting subset sums of finite abelian groups (2012), https://doi.org/10.1016/j.jcta.2011.07.003 , author-hosted original first page https://www.math.uci.edu/~dwan/liwan4.pdf#page=1 . Abstract and introduction inspected. General exact counts are prior art.
* M. Kosters, The subset sum problem for finite abelian groups (2013), https://doi.org/10.1016/j.jcta.2012.10.006 ; https://arxiv.org/pdf/1112.6294 . All three pages inspected, especially Lemma 2.5, Theorems 2.3 and 3.1. The subset and omission generating functions are established there; the uniformity consequences above are derived explicitly for this audit.
* A. Muratovic-Ribic and Q. Wang, The multisubset sum problem for finite abelian groups (2015), https://doi.org/10.26493/1855-3974.566.0da . Publisher abstract checked; Run 7 derived the multiset criterion.
* P. Bruin, Computing in Jacobians of projective curves over finite fields, https://arxiv.org/abs/1003.2563 . Original abstract distinguishes uniform generation of divisors and Jacobian points.
* M. J. Jacobson et al., Analysis of the Xedni Calculus Attack (2000), https://doi.org/10.1023/A%3A1008312401197 . Indexed publisher abstract checked. The negative conclusion concerns the specific rational lifting construction, not all possible integer methods.
* I. Semaev (2004), https://eprint.iacr.org/2004/031 . Author abstract makes the faster-than-Pollard claim conditional on efficient bounded polynomial solving.
* A. Enge, P. Gaudry and E. Thome (2009), https://arxiv.org/abs/0905.2177 . Author abstract limits the heuristic subexponential bound to restricted growing-genus families.
* J. Hu, Implementation analysis of index calculus method on elliptic curves over prime finite fields (2024), https://eprint.iacr.org/2024/1923 . Indexed author abstract discusses difficulties with existing prime-field formulations. Not treated as a general impossibility theorem.

A bounded recent search returned quantum ECDLP papers and multiplicative finite-field DLP work, neither of which establishes a new applicable classical prime-field elliptic index-calculus bound. Integer smoothness (integer prime factors), polynomial smoothness (irreducible factor degrees), and divisor smoothness (closed-point degrees) remain distinct. These exact counts include the entire rational point set or all but one point; they are not reduced-size factor-base statistics, nor claims about relation generation or rank. Every rational genus-one class already has a degree-one representative after shifting by O.

Evidence: proven elementary consequences of published formulas and degree-two count; executed exhaustive synthetic observation; negative result against inferring exact uniformity from degree alone. Untested: arbitrary supports, geometrically enumerated squarefree divisors, independent external replay, repository CI and computation costs. No conjecture, new attack, deployed curve, real key, solver, speedup or novelty claim. Do not automatically merge.
