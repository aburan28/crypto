# Mixed characteristic-two quotient and resolution census

2026-12-01. Follow-up to merged #6204 and #6405. Reviewed main charter, result sections of all eleven supplementary notes, full binary quotient and resolution notes. Bounded directory and PR searches found no matching mixed/almost ordinary follow-up. No priority claim.

## Proven

For elliptic curves E,F over F_q let K=(E x F)/{1,-1}, with simultaneous negation. Let N_i count rational points, M_i count geometric points satisfying Frobenius(P)=-P, and k_i count rational geometric 2-torsion. Frobenius-stable orbits have representatives in either the rational-rational or anti-rational–anti-rational product. The overlap consists of k_1*k_2 singleton orbits. Burnside and M_i=2(q+1)-N_i (from the single-factor x-line quotient) give

    #K=(N_1*N_2+M_1*M_2)/2=(q+1)^2+tau_1*tau_2
    #rational-lift orbits=(N_1*N_2+k_1*k_2)/2
    #extension-only orbits=(M_1*M_2-k_1*k_2)/2

where tau_i=q+1-N_i. This works in every characteristic and over each extension, without identifying a mixed product with a single-curve S3 model.

For q a power of two, E ordinary and F supersingular, the product has 2-rank one. Lazda and Skorobogatov (2023), Section 3 and Proposition 3.1, give two D8 singularities and all sixteen exceptional components defined over the perfect base field. Both singularities are rational since Frobenius fixes the identity and the unique other geometric 2-torsion point. Each exceptional fiber is a tree of eight smooth geometrically rational components with seven distinct transverse intersections. Over a finite field each component is a projective line and each intersection is rational because its two components meet at a unique geometric point. Thus each fiber contains 8(q+1)-7=8q+1 points. For the minimal resolution Y:

    #Y-#K=16q
    #Y=(q+1)^2+tau_1*tau_2+16q.

The correction also applies to any almost ordinary abelian surface by the same proposition (not the product-specific trace identity). For two ordinary elliptic factors, Proposition 2.1 gives the same correction because all geometric 2-torsion in either factor is rational.

**Negative result:** the number of singularities alone, with a fixed correction per singularity, is insufficient. Four D4 points and two D8 points yield the same correction; an A1 correction would undercount the D8 case by 14q. The supersingular-supersingular case is excluded.

Let alpha_i,beta_i be the two elliptic Frobenius eigenvalues. Expanding the extension count and taking the formal zeta function yields

    Z_Y(T)^(-1)=(1-T)(1-q^2*T)(1-q*T)^18
       * product_{u in {alpha_1,beta_1},v in {alpha_2,beta_2}}(1-u*v*T).

This has degree 24, and specializes to the earlier self-product expression when both factors coincide and are ordinary.

## Executed synthetic validation

Python 3.13.5; rustc not on PATH. Reused E:y²+xy=x³+1 and F:y²+y=x³ over F2. Direct orbit enumeration over F4,F16,F64 tests the unresolved quotient only. The following exact replay was executed:

```python
from itertools import product
for n,mod in [(1,7),(2,19),(3,67)]:
    q=1<<n; size=q*q
    def mul(a,b):
        c=0
        while b:
            if b&1:c^=a
            b>>=1;a<<=1
            if a&size:a^=mod
        return c
    def pw(a,k):
        c=1
        while k:
            if k&1:c=mul(c,a)
            a=mul(a,a);k>>=1
        return c
    assert all(pw(a,size-1)==1 for a in range(1,size))
    def census(a1,a3,b):
        pts=[(-1,-1)]+[(x,y) for x,y in product(range(size),repeat=2) if mul(y,y)^mul(mul(a1,x)^a3,y)==mul(mul(x,x),x)^b]
        def neg(P):
            x,y=P;return P if x<0 else (x,y^mul(a1,x)^a3)
        def frob(P):return P if P[0]<0 else tuple(pw(c,q) for c in P)
        return pts,neg,frob
    E,ne,fe=census(1,0,1);F,nf,ff=census(0,1,0)
    N=[sum(f(P)==P for P in C) for C,f in [(E,fe),(F,ff)]]
    M=[sum(f(P)==g(P) for P in C) for C,g,f in [(E,ne,fe),(F,nf,ff)]]
    k=[sum(f(P)==P==g(P) for P in C) for C,g,f in [(E,ne,fe),(F,nf,ff)]]
    orbits={min((P,Q),(ne(P),nf(Q))) for P,Q in product(E,F)}
    stable=[(P,Q) for P,Q in orbits if (fe(P),ff(Q)) in [(P,Q),(ne(P),nf(Q))]]
    lift=sum((fe(P),ff(Q))==(P,Q) for P,Q in stable)
    t=[q+1-v for v in N]
    assert all(N[i]+M[i]==2*(q+1) for i in (0,1))
    assert len(stable)==(q+1)**2+t[0]*t[1]
    assert 2*lift==N[0]*N[1]+k[0]*k[1]
    assert 2*(len(stable)-lift)==M[0]*M[1]-k[0]*k[1]
    print(q,len(E),len(F),N,M,k,len(E)*len(F),len(stable),lift,len(stable)-lift,len(stable)+16*q)
```

| q | Ordered pairs | #K | Rational-lift | Extension-only | #Y (derived only) |
|---:|---:|---:|---:|---:|---:|
| 2 | 72 | 9 | 7 | 2 | 41 |
| 4 | 144 | 37 | 37 | 0 | 101 |
| 8 | 4536 | 81 | 19 | 62 | 209 |

All 15 scalar count comparisons passed over 4752 candidate ordered pairs. The field inverse checks also passed. Lift proportions are finite observations, not factor-base statistics. Resolution numbers are theorem-derived, not independently enumerated.

## Literature and limitations

- Lazda and Skorobogatov, *Reduction of Kummer surfaces modulo 2 in the non-supersingular case*, 2023, https://doi.org/10.46298/epiga.2023.volume7.9657 ; author text https://www.researchgate.net/publication/369487150_Reduction_of_Kummer_surfaces_modulo_2_in_the_non-supersingular_case (Proposition 3.1 and proof inspected).
- Shioda, *Kummer Surfaces in Characteristic 2*, 1974, https://doi.org/10.3792/pja/1195518796 (publication record).
- Dolgachev, 2024, https://doi.org/10.1112/blms.13033 (publisher introduction).
- Semaev, 2004, https://eprint.iacr.org/2004/031 (author abstract; conditional computational result).
- Karabina, 2015, https://arxiv.org/abs/1504.02347 (author abstract; binary auxiliary-variable tradeoff).
- Gonzalez-Hernandez, 2026-08-21, https://arxiv.org/abs/2608.21534 (preprint abstract; adjacent geometry, not a complexity result; peer review not verified).

No conjectures advanced. Direct resolution enumeration, supersingular-supersingular resolution, binary polynomial scheme identification and computational implications remain untested. Mixed products are geometric controls, not single-curve splitting formulations. No repository CI, solver changes, deployed curves, real keys or automatic merge.
