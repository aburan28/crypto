# Higher-genus representation audit: extension inversion counts and branch-cycle recovery (run 12)

## Scope
Read main charter and preceding eleven research notes; initial #6206 and latest #6395 confirmed merged. Bounded PR searches for higher-genus and torsion identified adjacent work, no duplicate of this specific counting result. This is a mathematical consistency audit of abstract small permutation models, not a relation-finding or solver study.

## Literature and complexity scope
- Diem (2006), https://arxiv.org/abs/math/0606607 : expected soft-O(q^(2-2/g)) with fixed genus g>=2, bounded-degree plane model and cyclic degree-zero class group. At g=2,3,4,5 the exponents are 1,4/3,3/2,8/5. These are upper bounds under hypotheses, not concrete costs or lower bounds.
- Diem (2012), https://jtnb.centre-mersenne.org/articles/10.5802/jtnb.815/ : expected soft-O(q) for nonhyperelliptic genus-three plane quartics; separate plane-degree theorem has a distinct completely split rational line-section hypothesis.
- Falcone and Filippone (2024), https://doi.org/10.1007/s12095-024-00713-2 : section 1 gives the reduced representation with rational Weierstrass infinity.
- On the L-polynomials of curves over finite fields, https://doi.org/10.1017/prm.2025.7 : lemmas 5.2–5.3 identify geometric 2-torsion with the binary permutation module on finite branch points modulo its all-ones line, and compute the Frobenius characteristic polynomial. We use this known description, not a new torsion theorem.
- Bounded recent literature search did not establish a new applicable general classical fixed-genus complexity bound. Source inspection covered author abstracts, publisher HTML sections, not full proof audits or exhaustive novelty searches.

## Proof: branch-cycle recovery from extension inversion counts
Let C/F_q be smooth, y^2=f(x), odd q, squarefree f of degree N=2g+1, and rational Weierstrass infinity. Write r_d for the number of irreducible factors of degree d. Let K(n)=|J(F_(q^n))[2]|, the inversion-fixed class count over extension degree n.

By the known branch-point description, geometric 2-torsion is represented by subsets of the N finite branch roots, modulo complementation. Since N is odd, each class has a unique subset with size <=g. Frobenius preserves subset size, so a class fixed by Frobenius^n has this smaller subset fixed, not exchanged with its complement. A d-cycle of Frobenius splits into gcd(d,n) cycles under its nth power. If c(n)=sum_d r_d gcd(d,n), the invariant subsets number 2^c(n); complement pairs halve this count. Therefore K(n)=2^(c(n)-1).

**Proven:** K(1),...,K(N) determine the complete finite branch factor-degree histogram. To see this, define A(e)=sum_(e|d) r_d. The elementary identity gcd(d,n)=sum_(e|d,e|n) phi(e), with phi Euler's totient, yields
    c(n)=log_2 K(n)+1=sum_(e|n) phi(e) A(e).
Recover A recursively in increasing n:
    A(n)=(c(n)-sum_(e|n,e<n) phi(e) A(e))/phi(n).
Then recover r_d in decreasing order:
    r_d=A(d)-sum_(k>=2,k*d<=N) r_(kd).
This proves injectivity; no assumption of cyclic Jacobian or uniform distribution is needed. This is an elementary consequence of known permutation-module mathematics; no literature-wide novelty claim.

**Negative result:** the base inversion count AND mod-2 Frobenius characteristic polynomial together need not specify the extension profile. Abstract cycle types (1,1,1,4) and (1,2,2,2) on seven letters each have four cycles, and both give characteristic polynomial (t+1)^6 on the quotient module because t^(2^k)-1=(t+1)^(2^k) in F2. Yet their extension-degree-two inversion counts are 16 and 64 respectively. This is a permutation-module example only, not an assertion that two curves have equal full integral zeta functions or that every partition is realizable over a specified finite field.

## Executed validation
Enumerated all integer partitions of N=5,7,9,11 as abstract cycle types. For each, constructed an explicit permutation and directly enumerated the smaller representative subsets under its powers n=1..N. Independently compared fixed counts to the gcd formula and reconstructed the cycle type via the above recursion. All assertions passed (Python 3.13.5, standard library only; rustc unavailable on PATH).

| genus | cycle types | profile entries | subset-power checks | shortest distinguishing prefix in abstract census |
|---:|---:|---:|---:|---:|
|2|7|35|560|3|
|3|15|105|6720|4|
|4|30|270|69120|5|
|5|56|616|630784|7|

Total 108 cycle types, 1026 entries and 707184 subset-power checks in the census (excluding two repeated illustrative profiles). The shortest prefix column is an exact observation for the stated abstract finite census, not a theorem about all genera or realizability over any particular field.

Reproduction (executed):
```python
from collections import Counter
from math import gcd

def partitions(n, lo=1):
    if n == 0:
        yield ()
    for d in range(lo, n+1):
        for tail in partitions(n-d, d):
            yield (d,) + tail

def fixed_counts(ds):
    N = sum(ds); g = (N-1)//2
    perm = []
    for d in ds:
        a = len(perm)
        perm.extend(a+(i+1)%d for i in range(d))
    masks = [m for m in range(1<<N) if m.bit_count() <= g]
    out=[]; p=list(range(N))
    for n in range(1,N+1):
        p=[perm[i] for i in p]
        count=sum(all((m>>i&1)==(m>>p[i]&1) for i in range(N)) for m in masks)
        out.append(count)
    return out, len(masks)*N

def recover(counts):
    N=len(counts); A=[0]*(N+1); r=[0]*(N+1)
    for n,k in enumerate(counts,1):
        assert k>0 and k&(k-1)==0
        c=k.bit_length()  # log2(k)+1
        phi=sum(gcd(n,i)==1 for i in range(1,n+1))
        v=c-sum(sum(gcd(e,i)==1 for i in range(1,e+1))*A[e] for e in range(1,n) if n%e==0)
        assert v>=0 and v%phi==0
        A[n]=v//phi
    for d in range(N,0,-1):
        r[d]=A[d]-sum(r[j] for j in range(2*d,N+1,d))
        assert r[d]>=0
    assert sum(d*r[d] for d in range(1,N+1))==N
    return tuple(d for d in range(1,N+1) for _ in range(r[d]))

for g in range(2,6):
    N=2*g+1; profiles={}; checks=0
    for ds in partitions(N):
        counts,k=fixed_counts(ds); checks+=k
        assert counts==[2**(sum(gcd(d,n) for d in ds)-1) for n in range(1,N+1)]
        assert recover(counts)==ds
        assert tuple(counts) not in profiles
        profiles[tuple(counts)]=ds
    prefix=next(k for k in range(1,N+1) if len({p[:k] for p in profiles})==len(profiles))
    print(g,len(profiles),len(profiles)*N,checks,prefix)
for ds in [(1,1,1,4),(1,2,2,2)]:
    print(ds,fixed_counts(ds)[0])
```
Output:
```text
2 7 35 560 3
3 15 105 6720 4
4 30 270 69120 5
5 56 616 630784 7
(1, 1, 1, 4) [8, 16, 8, 64, 8, 16, 8]
(1, 2, 2, 2) [8, 64, 8, 64, 8, 64, 8]
```

## Evidence labels and limitations
- Proven: extension fixed-count formula and recovery of branch cycle type from counts through N, under the specified odd-degree model assumptions.
- Negative result: base fixed count and mod-2 characteristic polynomial do not determine abstract extension fixed counts.
- Exact empirical observations: exhaustive synthetic permutation census and finite prefix lengths above; not a census of curves or actual finite-field Jacobians.
- Untested: independent external replay, explicit extension-field curve arithmetic, even-degree models, characteristic two, higher torsion and full group structure, repository CI and computational complexity implications. No new conjecture or cryptanalytic improvement claimed. No deployed targets or real keys. No automatic merge requested.
