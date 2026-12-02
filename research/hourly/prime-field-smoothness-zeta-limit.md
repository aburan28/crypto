# Prime-field smoothness: zeta-function information loss

Run 8; 2026-12-01. Follow-up to merged #6207, #6225, #6254, #6279, #6305, #6329, #6350 and #6363. All eight PR states checked. Read the charter and prior notes on main (representation invariance, fiber support, residue degree, twist parity, degree-two class fibers, degree-three class bias, and full-support uniformity). Bounded PR searches for zeta/smoothness, isogenous/class-conditioning, and the new filename did not identify a duplicate hourly note. No exhaustive novelty clearance.

## Proven: aggregate support statistics are zeta invariants, class-conditioned statistics need not be

Let E/F_p be a smooth projective genus-one curve with rational identity O, p>3. Write N=#E(F_p), a=p+1-N, B_j for the number of closed points of degree j. The standard genus-one zeta formula is

    Z_E(t) = (1-a*t+p*t^2)/((1-t)*(1-p*t)).
    #E(F_{p^m}) = sum_{j|m} j B_j.

The second equality counts Frobenius orbits. By inversion the zeta function determines every B_j. For rational effective divisors (including O and repetitions), let d be their total degree and n_j the total multiplicity of degree-j closed points. For any fixed support-degree partition sum j*n_j=d, the aggregate count is the product of binom(B_j+n_j-1,n_j) over j with n_j>0, interpreted as zero if B_j=0. Indeed one chooses an unordered multiset of n_j of the B_j distinct closed points independently for each j. Thus equality of zeta functions implies equality of every aggregate support-degree partition count, and of every aggregate probability obtained by restricting these degrees under uniform effective-divisor sampling. No independence of individual divisor classes is asserted.

In contrast, the previous degree-two note proves that for G=E(F_p), k=|G[2]|, and T in G, the rational-support count is S(T)=(N+F(T))/2 with F(T)=#{P:2P=T}. The value F(T) is k for N/k classes and zero otherwise. Under uniform full rational support, the probability of T is S(T)/C, C=N(N+1)/2. Since the mean S is (N+1)/2, the total variation distance from uniform is

    TV = (k-1)/(k*(N+1)).

This follows by summing |F(T)-1|/(4C) over classes. It depends on rational 2-torsion, which is not determined by the genus-one zeta numerator. An explicit counterexample is E_A: y^2=x^3+4x and E_B: y^2=x^3+4x+1 over F_5. Both nonsingular models have N=8 and hence Z(t)=(1+2t+5t^2)/((1-t)*(1-5t)). E_A has k=4, E_B k=2 (count roots of the cubics and O). The respective TVs are 1/12 and 1/18. They have identical aggregate counts for every support-degree partition but unequal class-conditioned histograms. For degree two each has 36 fully rational effective divisors and 48 total effective divisors (Riemann-Roch gives p+1 per class), so the aggregate rational-support probability is 3/4 in both.

Negative result: even exact agreement of all extension-field point counts and all aggregate support-degree counts does not certify equality of class-conditioned representation distributions. This is an elementary consequence of established zeta and multiset theory, not a new literature theorem, and does not assert anything about relative computational difficulty.

## Executed small synthetic validation

Exhaust every nonsingular short Weierstrass coefficient pair over F5, F7, F11. Directly enumerate rational points, unordered rational pairs, and doubling fibers. Compare all counts with the formula and compute TV using exact fractions. Group models by field and cardinality and retain one representative for each observed torsion size. The script below was executed with Python 3.13.5 (rustc absent from PATH). All assertions passed: 172 models, 1,776 class counts, 11,304 unordered pairs. These are coefficient models, not distinct isomorphism classes.

Eight field/cardinality buckets had both k=2 and k=4. Each row gives coefficient pairs (A,B) and exact TV, respectively.

| p | N | k=2 model | TV | k=4 model | TV |
|---|---|---|---|---|---|
| 5 | 4 | (1,2) | 1/10 | (1,0) | 3/20 |
| 5 | 8 | (4,1) | 1/18 | (4,0) | 1/12 |
| 7 | 4 | (3,6) | 1/10 | (0,6) | 3/20 |
| 7 | 8 | (1,0) | 1/18 | (3,0) | 1/12 |
| 7 | 12 | (3,1) | 1/26 | (0,1) | 3/52 |
| 11 | 8 | (2,10) | 1/18 | (1,9) | 1/12 |
| 11 | 12 | (0,1) | 1/26 | (2,0) | 3/52 |
| 11 | 16 | (2,1) | 1/34 | (1,2) | 3/68 |

The equality of the zeta functions and aggregate higher-degree counts is theorem-derived, not a claim of extension-field enumeration. No group-log recovery, relation collection, or performance experiment was run.

Reproduce (executed standard-library Python):

~~~python
from collections import Counter, defaultdict
from itertools import combinations_with_replacement
from fractions import Fraction
from math import comb
models=classes=pairs=0
for p in (5,7,11):
    buckets=defaultdict(dict)
    for a in range(p):
        for b in range(p):
            if (4*a**3+27*b*b)%p==0: continue
            G=[None]+[(x,y) for x in range(p) for y in range(p) if (y*y-x**3-a*x-b)%p==0]
            N=len(G); k=1+sum(y==0 for x,y in G[1:])
            def add(P,Q):
                if P is None: return Q
                if Q is None: return P
                x,y=P; u,v=Q
                if x==u and (y+v)%p==0: return None
                m=((3*x*x+a)*pow(2*y,-1,p) if P==Q else (v-y)*pow(u-x,-1,p))%p
                w=(m*m-x-u)%p
                return (w,(m*(x-w)-y)%p)
            S=Counter(add(P,Q) for P,Q in combinations_with_replacement(G,2))
            F=Counter(add(P,P) for P in G)
            assert set(S)==set(G) and F[None]==k
            assert all(2*S[T]==N+F[T] for T in G)
            C=comb(N+1,2)
            assert sum(S.values())==C
            tv=sum(abs(Fraction(S[T],C)-Fraction(1,N)) for T in G)/2
            assert tv==Fraction(k-1,k*(N+1))
            buckets[N].setdefault(k,(a,b,sorted(Counter(S.values()).items()),str(tv)))
            models+=1;classes+=N;pairs+=C
    for N,bucket in sorted(buckets.items()):
        if len(bucket)>1: print(p,N,sorted(bucket.items()))
print('models classes multisets',models,classes,pairs)
~~~

## Literature verification and barriers

* G. Cornelissen, Curves, dynamical systems, and weighted point counting (2013), https://doi.org/10.1073/pnas.1217710110 . Original article abstract checked: ordinary zeta data do not uniquely determine curves, and equality corresponds to isogenous Jacobians. The present elementary example concerns loss of class-conditioning information, not curve reconstruction.
* A. Muratovic-Ribic and Q. Wang, The multisubset sum problem for finite abelian groups (2015), https://doi.org/10.26493/1855-3974.566.0da and https://arxiv.org/abs/1305.3259 . Author abstract checked; earlier Run 7 inspected the general multiset formula. The degree-two counting formula is established combinatorics, not a novelty claim.
* P. Bruin, Computing in Jacobians of projective curves over finite fields, https://arxiv.org/abs/1003.2563 . Author abstract checked; divisor generation and Jacobian-point generation are distinct.
* M. J. Jacobson et al., Analysis of the Xedni Calculus Attack (2000), https://doi.org/10.1023/A%3A1008312401197 . Publisher abstract checked; negative asymptotic result concerns the analyzed rational lifting method only.
* A. Enge, P. Gaudry and E. Thome, An L(1/3) Discrete Logarithm Algorithm for Low Degree Curves, https://arxiv.org/abs/0905.2177 . Author abstract checked; heuristic complexity under restrictions on growing genus and field growth, not a genus-one bound.

Integer smoothness concerns integer prime factors; polynomial smoothness concerns irreducible factor degrees; divisor smoothness concerns geometric closed-point degrees. None of these distinctions is eliminated by a zeta census. Full rational support includes the entire rational point set and is not a small factor base. The present probabilities describe effective representatives, not reduced representations, a subgroup sampler, or relation-generation cost. Bounded recent literature search did not identify a new applicable prime-field complexity theorem; no exhaustive survey claimed.

Evidence: proven aggregate invariance and degree-two information-loss counterexample; executed exact bounded census; negative result against zeta-based class-distribution inference. Untested: independent external replay, higher-degree classwise geometric enumeration, other sampling laws and repository CI. No conjecture, deployed curve, real key, attack implementation, speed claim or automatic merge.
