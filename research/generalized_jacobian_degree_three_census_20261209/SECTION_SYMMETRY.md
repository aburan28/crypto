# Finite factorial rates on the selected S59 torsion section

For the two S59 curves, fix the largest prime-order subgroup H, sample its nonidentity points uniformly, and use the inversion-invariant degree shift defined below. In every degree d from 2 through 6, the fraction of selected divisors with fully rational support **cannot equal exactly 1/d!**. In degrees 2 and 3 the required number of successes is an odd integer, while successes come in pairs. In degrees 4 through 6 the required number is already nonintegral. This result determines neither the observed fraction nor its limit as subgroup orders grow. [pcc:unverified]

The tracking PR describes exact symmetric-group smoothness in degrees 2 through 6. Its current head contains a task registration. We specify the finite population and degree shift here because the tracking entry leaves them open. The previously published S59 census samples every rigidification above a fixed T. The present argument considers one selected representative for every nonzero T in H. [Tracking entry](https://github.com/isogeny-labs/workspace/pull/482) · [Whole-fiber census](RESULTS.md)

## Why the selected divisors pair

Let E be a short Weierstrass elliptic curve in characteristic p > 3 with identity O. Write J for its generalized Jacobian with modulus d[O], and let H be a cyclic subgroup of odd prime order r different from p. Rigidifications are taken up to a nonzero base-field scalar. The kernel of $J(\mathbb F_p) \to E(\mathbb F_p)$ is the group of invertible jets on d[O] modulo constants. It is a finite p-group. Every rational point lifts because its line bundle restricts to a free rank-one module on the local scheme d[O]. Multiplication by r is invertible on the kernel. Each T in H therefore has a unique lift s(T) killed by r. [Rigidified Picard groups, §1.4](https://www.cambridge.org/core/journals/compositio-mathematica/article/modular-curves-and-neron-models-of-generalized-jacobians/60031C6B9CE3CA2E79A834EB241978CF)

Give the degree-$d$ shift $A$ the underlying line bundle $\mathcal O(d[O])$. For even d, use the restriction of $x^{d/2}$ as its local generator on d[O]. For odd d ≥ 3, use $yx^{(d-3)/2}$. These functions have pole order exactly d at O. The curve involution $\iota(x,y)=(x,-y)$ preserves the even generator and changes the odd generator by the constant −1, so it preserves A as a rigidified class. In degree two this is the x-generated shift of the earlier census. More generally the proof applies to any shift fixed by ι. [Degree-two choice](../generalized_jacobian_degree_two_census_20261208/RESULTS.md)

For T ≠ O the class A+s(T) determines one effective divisor D(T) disjoint from O. Indeed, its underlying line bundle L has degree d, so its space of sections has dimension d. Evaluation on d[O] is injective because L(−d[O]) is the nontrivial degree-zero class T and has no nonzero sections. The target also has dimension d, so the prescribed generator on d[O] singles out a section up to scale and hence its zero divisor.

The involution sends $s(T)$ to an $r$-torsion lift over $-T$. Uniqueness identifies this lift with s(−T). Applying ι to A+s(T) and using the uniqueness of the effective divisor gives $D(-T)=\iota(D(T))$. The involution is defined over the base field, hence it preserves Frobenius orbit lengths and multiplicities. In particular, D(T) is fully split exactly when D(−T) is. Negation has no fixed point on H excluding O. Every splitting-type count in this population is therefore even, including when repeated support counts as split.

## Exact size of the finite constraint

Write m = r−1 and C for the split count. The possible counts allowed by parity run from 0 to m in steps of two. The distance from 1/d! to the closest such fraction is the distance from m/d! to the nearest even integer, divided by m. This is a lower bound on the actual discrepancy. Other geometric conditions may increase it.

| S59 curve | Rational group order | Largest prime r | Nonidentity population m |
|---|---:|---:|---:|
| Rosetta | 288230445966535312 | 263904811 | 263904810 |
| Archived F4 | 288230445453696349 | 313634869916971 | 313634869916970 |

Both primes are 7 modulo 12. Thus m/2 and m/6 are odd, and m contains only one factor of two. For d ≥ 4, d! contains at least three factors of two. The table gives the **minimum gap in units of 1/m**. Divide each entry by the population in its column. [Rosetta parameters](../ic_coordinate_rosetta_20261127/protocol.json) · [Archived F4 parameters](../s59_f4_storage_20261201/reference.jsonl)

| d | Rosetta | Archived F4 |
|---|---:|---:|
| 2 | 1 | 1 |
| 3 | 1 | 1 |
| 4 | 1/4 | 1/4 |
| 5 | 3/4 | 3/4 |
| 6 | 11/24 | 5/24 |

For degree three the minimum discrepancy is 1/263904810 on Rosetta and 1/313634869916970 on archived F4. The grid spacing shrinks as r grows. A limiting 1/d! law, a substantially different rate, and a different distribution induced by a different shift remain compatible with this arithmetic test. A one-sided subset of H, weighted samples, and a full curve group with rational two-torsion have different counting rules.

## Reproduce the arithmetic

Run this Python block in a SageMath environment. It computes both curve orders with PARI, factors each order and checks primality of the largest factor. The residues modulo 2·d! give the distance to the nearest even count using exact arithmetic. The proof of geometric equivariance is above. [pcc:unverified]

```python
from fractions import Fraction
from math import factorial
from sage.all import EllipticCurve, GF, ZZ

field = GF(288230445959117953)
fixtures = [
    ("Rosetta", -3, 11, 263904811),
    ("Archived F4", 112459185902291534, 225627685978838802, 313634869916971),
]
for name, a, b, expected_r in fixtures:
    order = ZZ(EllipticCurve(field, [a, b]).cardinality(algorithm="pari"))
    factors = order.factor(proof=True)
    largest, exponent = factors[-1]
    assert largest == expected_r and exponent == 1 and largest.is_prime(proof=True)
    m = int(largest) - 1
    assert m % 12 == 6
    gaps = []
    for degree in range(2, 7):
        f = factorial(degree)
        residue = m % (2 * f)
        gaps.append(Fraction(min(residue, 2 * f - residue), f))
    print(name, order, factors, m, [str(gap) for gap in gaps])
```

The six nonidentity points of the previously enumerated seven-point curve over F5 provide a small control. With the invariant degree-two shift, the census found two repeated split divisors and four irreducible ones. Its split fraction of 2/6 differs from 1/2 by exactly 1/6, attaining the parity bound in this example. [Exhaustive degree-two census](../generalized_jacobian_degree_two_census_20261208/RESULTS.md)
