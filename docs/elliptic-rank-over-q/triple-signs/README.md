# Two independent points even though every proper subproduct has rank zero

Write Eₙ for y² = x³ − n²x over Q. Compare the following products.

| Prime factors | n | Rank on each single and each pair | Rank on Eₙ |
| --- | ---: | ---: | ---: |
| 433, 1033, 1609 | 719688001 | 0 | at least 2 |
| 433, 1033, 25841 | 11558395049 | 0 | 0 |

In each row the pure 2-Selmer dimension of every subproduct is twice
its number of prime factors. Every prime is 1 modulo 8. Under the
indicated labeling the complete lists of A, C and D signs in the
[pairing calculation](../pairing-recursion/README.md) agree. Every
A is one and every C and D is zero. The triple sign is one in the
first row and zero in the second. [rank.gp](rank.gp) checks every
ordered pair and all six orders of each triple. The pure dimensions
also follow from the [zero Monsky matrix](../README.md).
[pcc:unverified]

**Consequence.** Even with these residue data and all the proper
nonempty subproduct ranks, one cannot decide whether the rank of
the full product is zero. This conclusion uses the point proof and
Tunnell counts below. It is independent of the proposed formula for
the 4-descent pairing. The first rank is not determined exactly here.
The examples give no unboundedness result for rational rank.
[pcc:unverified]

## Direct Lean proof on the positive example

[Triple.rankTwo](Triple.lean) states `LinearIndependent ℤ ![P,Q]`
in the actual Mathlib rational point group. The two points have
coordinates (X/d²,Y/d³).

| | X | Y | d |
| --- | ---: | ---: | ---: |
| P | −22102539492243062078382719232 | 816699398794440551004792998748146404499952 | 5625444769 |
| Q | 122281126173902596967978689 | 254743462147514129710596593543485774560 | 408492481 |

The search used PARI/GP. The proof directly checks the equations
and nonsingularity, computes P+Q by the chord law and excludes
every nontrivial integral relation. It uses neither a numerical
height pairing nor a conjecture on the Tate–Shafarevich group.

For any finite double of (x,y) the duplication formula gives

    x(2R) − n = ((x² − 2nx − n²)/(2y))²,
    x(2R)     = ((x² + n²)/(2y))².

At infinity set the first square test to one. A finite point killed
by two has ordinate zero and abscissa 0, n or −n. None can be a
double here. At 0 and −n the first test is negative, and at n the
second would require n to be a square.

For each of P, Q and P+Q the first square test fails on the point
and all three translates by nonzero rational two-torsion. For a
translate by (t,0) test (y/(x−t))² − x − t − n. The proof checks all
denominators and twelve nonsquare conditions in Q.

Suppose aP+bQ is killed by two. Split both coefficients into twice
their integer quotients and remainders in {0,1}. A nonzero remainder
pair would make one of the twelve tested points a double, after
subtracting aP+bQ. Thus both coefficients are even. The half sum is
killed by four and hence by two by the preceding duplication argument.
Strong induction on |a|+|b| forces both coefficients to vanish.
This establishes a rank lower bound of two. [pcc:unverified]

## Rank zero checks independent of the pairing model

For odd squarefree n let F and G count signed integral triples for
x²+2y²+8z² = n and x²+2y²+32z² = n respectively. A positive rank
would give a rational point off the two-torsion and hence a rational
right triangle of area n. By the unconditional direction of
[Tunnell's theorem as stated by Conrad](https://kconrad.math.uconn.edu/ross2007/congnumber.pdf#page=9)
this requires F = 2G. The equality alone does not establish positive
rank. No converse is used.

| n | F | G | F − 2G |
| ---: | ---: | ---: | ---: |
| 433 | 48 | 12 | 24 |
| 1033 | 48 | 20 | 8 |
| 447289 | 2304 | 1168 | −32 |
| 1609 | 112 | 68 | −24 |
| 696697 | 1024 | 528 | −32 |
| 1662097 | 2304 | 1264 | −224 |
| 719688001 | 56576 | 28288 | 0 |
| 25841 | 688 | 332 | 24 |
| 11189153 | 17536 | 8912 | −288 |
| 26693753 | 10624 | 5360 | −96 |
| 11558395049 | 562176 | 280640 | 896 |

[controls.c](controls.c) enumerates nonnegative y,z, restores sign
multiplicities and counts even z separately. Odd y would force
x² ≡ 7 modulo 8. A residue table rejects nonsquares and both directions
of the integer square-root correction use exact multiplication.
[rank.gp](rank.gp) independently sums the binary norm counts
2 ∑_{d|m} (−8/d) for m = n − 8z² or n − 32z². For odd m this formula
follows from unique factorization in Z[√−2]. Rounding both coefficients
bounds the remainder norm ratio by 3/4. Each split prime contributes
one more choice than its exponent, inert primes require even exponents,
and there are two units.

The [audit log](verification.log) lists n,F,G and the upper bound
from [PARI ellrank](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank).
That bound is four for the first full product. The zero-rank conclusions
use the external theorem and finite computations. They are outside
the Lean proof. [pcc:unverified]

## Conditional general pattern

In the preceding arithmetic model impose A = 1 at every prime and
C = D = 0 on every pair. If every distinct triple has the same bit t,
then on a subproduct of k primes the cross block Z has diagonal one
and off-diagonal (k−2)t in F₂. The two diagonal blocks vanish. Thus
even subproducts and all subproducts for t = 0 have zero radical.
For t = 1 and odd k the cross block is all ones. Its kernel consists
of vectors of coordinate sum zero, giving a full radical dimension
of 2(k−1). [pcc:unverified]

The [successive prime argument](../pairing-recursion/README.md)
would supply an infinite sequence for either pattern. At each step
prescribe a = 1, b = c = 0, zero diagonal of M and off-diagonal t.
Its cochain and prime interpretation remain external. Even under
that interpretation, growing radical dimension alone gives no
positive lower bound for ranks on larger odd subproducts.
Uniform boundedness over Q remains open. [pcc:unverified]

## Lean record and replay

All declarations below are under `EllipticRank.Triple` in
[Triple.lean](Triple.lean). The audit checks all 34 names.

| Names | Scope |
| --- | --- |
| n, curve, G, px, py, qx, qy, onP, onQ, P, Q | Fixed rational model, point coordinates and membership |
| value, eqn, double, roots, noFour | Square tests and torsion in the rational point group |
| avoids, avoidP, avoidQ, sx, sy, avoidSum, blocked, block, blockSum | Exact chord and torsion-translate obstructions |
| halves, independent, rankTwo | Integer descent and linear independence with no arithmetic hypotheses |
| F, entry, coeff, kernel, identity, allOnes | Finite binary model with constant triple bit, including the nonempty case for all ones |

Use the existing pinned Mathlib build, a C compiler and PARI/GP.

```sh
sha256sum -c SHA256SUMS
exp build -- env LEAN_NUM_THREADS=4 bash verify.sh "$MATHLIB" | diff -u verification.log -
```
