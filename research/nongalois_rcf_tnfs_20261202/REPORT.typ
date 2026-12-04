#set page(paper: "a4", margin: 18mm)
#set text(size: 10pt)
= LEAD-TRF-nongalois-rcf-tnfs-base: non-Galois ray class fields of $QQ(sqrt(-3))$ as TNFS base fields

PR \#6619 · branch `claude/magical-fermat-9ibbe5` · 2026-12-02 · standing [pcc:unverified] · native PARI/GP 2.15.4, no sieve run.

== Outcome
Lead *closed at gate G2* (TNFS admissibility). The preregistered prediction (PROTOCOL.md, frozen in commit 983aa8ec45 before the computation) held for both primes, and both controls behaved as specified.

== Gate G1: certificate of $H_39$
```
irreducible: 1
polredabs: x^8 - 2*x^6 - 3*x^5 + 3*x^4 + 3*x^3 - 2*x^2 + 1
signature [r1,r2]: [0, 4]
disc: 1601613 = [3, 6; 13, 3]
#Aut(L/Q) (Galois iff 8): 4
degree of Galois closure over Q: 32
quadratic subfields: [x^2 - x + 1]
quartic subfields: [x^4 - x^3 - x^2 + x + 1]
degrees of factors of f over K=Q(zeta3): [4, 4]
L/K abelian: rnfconductor returned (it raises an error for non-abelian L/K)
conductor ideal: [39, 17; 0, 1]  norm: 39  infinite part: []
ray class group Cl_m(K): [4]
subgroup H (HNF): Mat(4)  [Cl_m:H] = 4
relative Galois group abelian, structure: [4]
conductor stable under complex conjugation: 0
```

== Gate G2: admissibility table
#image("g2_admissibility.svg", width: 100%)

== Reading
Every ray class field of $K = QQ(sqrt(-3))$ contains $K$. Both primes satisfy $p equiv 7 space (mod 12)$, so $p$ splits in $K$, and $p$ is not inert in any field containing $K$. The only fields that could help are subfields of the Galois closure that do not contain $K$. All 7 such subfields of degree $2, 3, 4, 6$ fail for both primes as well.

What this does not cover: putting ray-class polynomials on the $f$/$g$ sides of exTNFS rather than on the base side. That would be a different lead, and it has not been examined.
