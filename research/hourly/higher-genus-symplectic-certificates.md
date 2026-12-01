# Higher-genus representation audit: explicit symplectic conjugacy certificates (run 17)

## Provenance and scope
Read the current charter on main, fifteen preceding higher-genus PR summaries, and complete run-15 and run-16 notes. Initial #6206 and preceding #6422 are confirmed merged. Bounded PR searches for higher-genus and symplectic conjugacy did not identify a duplicate of these certificates. This is a finite abstract permutation-module audit, not an algorithm for discrete logarithms.

## Literature checked December 1, 2026
- Adam Morgan (2025), Hasse principle for Kummer varieties in the case of generic 2-torsion, https://doi.org/10.1112/plms.70066, section 8 (as recorded in run 16): intersection parity gives the Weil pairing on even branch subsets modulo complement. Publisher full-text listing inspected again; DOI redirect failed.
- Mikko Korhonen (2019 preprint), Hesselink normal forms of unipotent elements in some representations of classical groups in characteristic two, https://arxiv.org/abs/1908.09661. Author abstract and indexed section 6 identify the role of bilinear-module normal forms; the paper works over an algebraically closed field. We do NOT infer finite-field conjugacy from algebraic-closure conjugacy; instead give explicit witnesses over F2.
- Claus Diem (2006), https://arxiv.org/abs/math/0606607, expected soft-O(q^(2-2/g)) with fixed genus, bounded-degree model and cyclic class group. General fixed-genus result (2011), https://doi.org/10.1090/S0025-5718-2010-02281-1, restated in the introduction of Diem (2012), https://jtnb.centre-mersenne.org/articles/10.5802/jtnb.815/. The 2011 DOI redirect failed; the 2012 author abstract and indexed introduction verify the scope. For genera 2,3,4,5 the exponents are 1,4/3,3/2,8/5. The separate nonhyperelliptic genus-three quartic result is expected soft-O(q); the general plane-degree result assumes a distinct rational line section. Expected time refers to internal algorithm randomization, not average input security; these are upper bounds, not lower bounds.
- Recent adjacent paper: Barbulescu et al., January 23, 2026, https://arxiv.org/abs/2601.17142, rational genus-two Mordell-Weil ranks and implications for quantum cryptography, not a classical finite-field complexity result. Bounded fresh search did not identify a new applicable classical fixed-genus bound; not an exhaustive absence claim.

## Proven: five remaining abstract pairs are symplectically conjugate
For N=2g+2, let H be the even-weight subspace of F2^N modulo the all-ones vector, with pairing B given by coordinate dot product mod 2. Represent a class by its unique even-weight bitmask with highest bit zero. Addition is XOR on these representatives. A partition defines consecutive permutation cycles on coordinates numbered from zero, rotating each cycle forward by one. The induced map F is permutation followed by canonicalization. By run 16, B is nondegenerate alternating and well-defined on H.

Certificate lemma: if u and v are ordered bases of H with equal Gram matrices and the linear map S defined by S(u_i)=v_i satisfies S F_A=F_B S on u_i, then S is a symplectic conjugacy over F2. Proof: invertibility follows from the basis condition; bilinearity extends Gram equality to all pairs, and linearity extends the intertwining equality to all vectors. Therefore F_B=S F_A S^(-1). No classification theorem over an algebraic closure is needed.

The following five witnesses settle exactly the five unresolved pairs from run 16. They were obtained by matching nilpotent chains for T=F-I, matching internal and cross-chain pairing values and pruning dependent images. The separate fixed-witness verifier below does not need that search or any Jordan library. It directly verifies the induced permutation, all vector images and every ordered vector-pair pairing. The witness values are decimal bitmasks, not coordinates of points on a curve.

| genus | branch partition A | branch partition B | Jordan sizes from chain search | conclusion |
|---|---|---|---|---|
|4|(1,1,4,4)|(2,4,4)|(4,4)|conjugate|
|4|(1,1,8)|(2,8)|(8)|conjugate|
|5|(1,1,1,1,4,4)|(2,2,4,4)|(4,4,1,1)|conjugate|
|5|(1,1,1,1,8)|(2,2,8)|(8,1,1)|conjugate|
|5|(1,1,2,8)|(4,8)|(8,2)|conjugate|

Together with run 16's 12 pairing distinctions, these certificates classify all 17 previously enumerated extension-count collision pairs in genera 2–5: 12 are nonconjugate and five are conjugate. This cumulative conclusion uses the prior exhaustive partition census; it is not a classification for arbitrary genus or arbitrary symplectic matrices. In particular full polarized mod-2 Frobenius conjugacy does not always recover the branch partition.

## Executed reproducible certificate verification
Python 3.13.5; rustc not found on local PATH. The following standalone script was executed locally, with the five fixed witnesses obtained by a separate chain-matching script. No external dependencies.

```python
WITNESSES = [
((1,1,4,4),(2,4,4),(5,12,20,60,65,192,320,63),(77,215,380,63,197,335,43,60)),
((1,1,8),(2,8),(5,12,20,60,68,204,340,3),(77,215,380,123,136,408,343,3)),
((1,1,1,1,4,4),(2,2,4,4),(17,48,80,240,257,768,1280,255,3,5),(305,851,1520,255,785,1331,175,240,3,1365)),
((1,1,1,1,8),(2,2,8),(17,48,80,240,272,816,1360,15,3,5),(305,851,1520,495,544,1632,1375,15,3,1365)),
((1,1,2,8),(4,8),(17,48,80,240,272,816,1360,15,5,12),(177,467,629,1695,1103,831,1360,15,819,1365)),
]
def permute(x, ds):
    y=0; offset=0
    for d in ds:
        m=(1<<d)-1; z=(x>>offset)&m
        y |= (((z<<1)&m)|(z>>(d-1)))<<offset
        offset+=d
    return min(y,y^((1<<offset)-1))
def pairing(x,y):return (x&y).bit_count()%2
def verify(a,b,u,v):
    n=sum(a); assert n==sum(b) and len(u)==len(v)==n-2
    h={x for x in range(1<<(n-1)) if x.bit_count()%2==0}
    assert set(u+v)<=h
    s={0:0}
    for x,y in zip(u,v):
        t={k^x:w^y for k,w in s.items()};assert not s.keys()&t.keys();s.update(t)
    assert set(s)==h and set(s.values())==h
    assert all(s[permute(x,a)]==permute(s[x],b) for x in h)
    assert all(pairing(x,y)==pairing(s[x],s[y]) for x in h for y in h)
    return len(h),len(h)**2
if __name__=='__main__':
    counts=[]
    for a,b,u,v in WITNESSES:
        counts.append(verify(a,b,u,v))
        try:verify(a,b,u,(v[1],v[0])+v[2:])
        except AssertionError:pass
        else:raise AssertionError('altered witness accepted')
    print(counts,tuple(map(sum,zip(*counts))), '5 altered controls rejected')
```

Observed output:
```
[(256, 65536), (256, 65536), (1024, 1048576), (1024, 1048576), (1024, 1048576)] (3584, 3276800) 5 altered controls rejected
```
Five positive certificates passed, checking 3,584 vector intertwining identities and 3,276,800 ordered pairing identities. All five altered-witness negative controls (swap first two images) rejected. These are exact finite checks, not probabilistic experiments or cryptanalytic timings.

## Evidence and limitations
- Proven by explicit finite certificates: the five conjugacies over F2, and the cumulative 17-pair classification conditional on the previous exhaustive census and nonconjugacy proofs.
- Negative result: full symplectic conjugacy does not determine the original branch-cycle type, even in genus 4 or 5.
- Exact observations: verification counts above, five altered controls rejected. No claim of literature-wide priority.
- Untested: general genus, integral 2-adic conjugacy, actual finite-field Jacobian arithmetic, external replication, CI, impact on relation generation and complexity. The abstract witnesses are not maps between Jacobians. No deployed targets, real keys, solver, complexity improvement, conjecture or automatic merge.
