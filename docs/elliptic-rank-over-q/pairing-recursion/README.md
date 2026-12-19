# Computing the 4-descent bound from all the prime factors

Take n a product of k distinct primes, all 1 modulo 8 and each a
nonzero square modulo every other. Write Eₙ for y² = x³ − n²x over Q.
The pure 2-Selmer dimension is 2k. Let r(n) be the dimension of the
image from 4-Selmer in 2-Selmer less two for rational torsion.

**Arithmetic claim for review.** The rule below gives r(n) for the
original n, including when the primes were chosen before the calculation.
It uses single, pair and triple residue symbols. For instance the five
primes 17, 137, 257, 433 and 1249 give r(323707637801) = 0. Dropping the
triple terms changes this answer. The bound zero forces rank zero.
Positive bounds need not equal the rank. [pcc:unverified]

**Distribution claim for review.** Fix k. Choose the first prime among
primes 1 modulo 8 and each subsequent prime among larger primes satisfying
the stated conditions with every previous prime. Take successive relative
prime limits, averaging the last prime first for each fixed prefix, then
the preceding prime, and so on. In this sense

    mean 2^r(n) = 3 − 2/4^k
    Pr[r(n) = 0] ≥ (1 + 2/4^k)/3.

These are successive limits. No uniform error in the previous primes,
natural density by product height, or bound on all ranks follows.
[Recursion.lean](Recursion.lean) proves the finite model mean, the
weaker lower bound 1/3, and a bijective update of the parameters.
The arithmetic comparison and its identification with that update
remain on paper. Uniform rank over Q remains open. [pcc:unverified]

## Direct rule

Use binary signs, with zero for a nonzero square. Let pᵢ denote the
prime at position i. Compute the following data in F₂.

* Aᵢ is the sign of 1+√−1 at pᵢ.
* Dᵢⱼ for distinct indices is the quartic bit of pⱼ at pᵢ, so it
  is zero if pⱼ^((pᵢ−1)/4) is one modulo pᵢ. Set Dᵢᵢ = 0.
* Cᵢⱼ is the sign at pⱼ of a norm generator for pᵢ over Q(√2).
  Set Cᵢᵢ = 0.
* Tᵢⱼₗ for distinct indices is the sign at pₗ of x+y√pᵢ where
  x²−pᵢy² = pⱼz² with primitive integral coefficients. Put it equal
  to zero if any indices coincide.

Choose a nonvanishing reduction of the norm expression. The two
nonzero choices give the same bit because their product is a square.
For C one can also allow a square factor in the norm as for T.

Form a square matrix Z with

    Zᵢᵢ = Aᵢ + ∑ⱼ Dᵢⱼ
    Zᵢⱼ = Dᵢⱼ + ∑ₗ Tᵢⱼₗ    for i ≠ j.

The proposed r(n) is the binary nullity of the block matrix

    [ C      Z      ]
    [ Zᵀ     Z + Zᵀ ].

Each row sum of Z equals Aᵢ. The triple terms are symmetric and occur
twice in that sum. Below we derive their symmetry by taking the primes
in different orders. [pcc:unverified]

## Why insertion should give this pairing

Use the [prime coordinates](../prime-law/README.md) from
[Wang, §2.1](https://arxiv.org/pdf/1511.03810#page=3). Denote the
characters of −1, 2 and pᵢ by R, S and Pᵢ. With e = (1,0), f = (1,1)
write Xᵢ = Pᵢe, Yᵢ = Pᵢf. Modulo rational torsion we have

    Re = ∑ᵢ Yᵢ,      Sf = ∑ᵢ (Xᵢ + Yᵢ).

These relations follow by substituting the torsion representatives
(2,2n) and (−2n,2). The X and Y are a basis of the pure space by
the zero Monsky matrix. Put X first and Y second. For one prime the
[reversal argument](../prime-law/README.md) gives Z = [A₁].

Add a prime q. On the old full group use the
[local comparison](../one-prime/README.md) for the
[Selmer pairing](https://arxiv.org/pdf/2103.08530#page=5).
Same-line entries have zero correction since the determinant pairing
vanishes on a line. Cross entries change by splitting cochain values.
Let Mᵢⱼ be the changes at Xᵢ,Yⱼ. Cup reversal changes the splitting
cochain by the product of the characters, zero at the chosen
Frobenius, up to a quadratic character unramified outside 2n.
Thus M is symmetric. The remaining cross changes are

    Re,Sf  ↦ a       Re,Yᵢ ↦ bᵢ       Xᵢ,Sf ↦ cᵢ.

Here a = A(q), bᵢ = Dᵢq + Dqᵢ, cᵢ = Cᵢq, and Mᵢᵢ = Dᵢq by the
[quartic carry and norm computations](../prime-law/README.md).

For i ≠ j the conic defining T has a rational point by the local-global
theorem for conics. The relevant Hilbert symbols are one at pᵢ and pⱼ
by the square conditions, at two by congruence, at infinity by sign
and elsewhere by odd unit support. The square root of x+y√pᵢ gives
the splitting cochain as in the two-prime norm computation. Outside
2pᵢpⱼ any odd prime dividing z splits in the quadratic field, since
primitivity forces y to be a unit there. The conjugate factors cannot
both vanish at the same prime ideal, so every valuation there is even.
This ensures the required ramification control even when z is not a
unit. Thus Mᵢⱼ = Tᵢⱼq. Changing primitive solutions affects the cochain
only by a character killed by the eligible Frobenius. See also the
[governing field construction in Smith, §3](https://arxiv.org/pdf/1607.07860#page=13).
[pcc:unverified]

Write u for the row sums of M. Comparing Xᵢ against Re before and
after insertion gives Zᵢq = uᵢ. Comparing Yᵢ against Re gives the
new Y,Y entry bᵢ. Comparing Xᵢ against Sf gives Cᵢq = cᵢ. The other
cross entry Zqᵢ comes from comparing Yᵢ against Sf. Their correction
is zero, so Zqᵢ = uᵢ + bᵢ. Hence the lower right block remains
Z+Zᵀ. Finally the pairing of Re with Sf is the sum of all entries of
Z, since an alternating block has total sum zero. This gives

    C' = [ C      c  ]      Z' = [ Z+M       u                 ]
         [ cᵀ     0  ]           [ (b+u)ᵀ    a + ∑ᵢ(uᵢ+bᵢ)    ].

The last entry is A(q) + ∑ᵢ Dqᵢ since off-diagonal terms cancel.
The existing off-diagonal entries acquire Tᵢⱼq. For any triple, compare
the same Xᵢ,Yⱼ entry when q is added last and when pⱼ is added last.
The two expressions are Dᵢⱼ + Tᵢⱼq and Dᵢⱼ + Tᵢqⱼ. This gives the
remaining symmetry. Comparing Xᵢ,Xⱼ in the two orders gives symmetry
of C. Induction now gives the direct rule. The arithmetic comparison
is essential to the argument. [pcc:unverified]

## Distribution of the update

In the governing group, a lift with character values (r,s,v) on
R,S,(Pᵢ) contributes on its square

    (a,b,c,M) = (rs, rv, sv, vvᵀ).

All these lifts exist by independence of rational square classes.
The signs add on the subgroup that kills these characters. Taking
v = 0 isolates a. Using a coordinate vector v with r = s = 0
isolates a diagonal entry. Comparing with r or s toggled isolates
individual b or c entries. Taking v supported on two indices and
subtracting the two diagonal contributions isolates any symmetric
off-diagonal pair. This spans the full sign space. As in the
[single-prime frequency argument](../prime-law/README.md), equal
fibers and conjugacy invariance give uniform signs by
[Chebotarev](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=173).
For the first prime use the same argument with only R,S and rs.
[pcc:unverified]

Represent C as J+Jᵀ with an unrestricted binary matrix J, using
independent dummy bits on its diagonal and in one triangle. For
any fixed off-diagonal part K of M, start with independent uniform
old J,Z and new signs a,b,c,diag M. Add an independent row and corner
to J and use c plus that row as its new column. The update is bijective.
Read u from the new Z column, b from the bottom row plus u, diag M
from u plus the row sums of K, and a from the corner. Subtract M
from the leading block to recover Z. The Lean equivalence
`transition` implements this inverse. Uniform independent J,Z at
each size follow by induction in the indicated order of limits.
[pcc:unverified]

## First moment

For two vectors x,y, each coordinate is a binary pair. The coefficient
of Zᵢᵢ in the pairing is their local determinant. If all such coefficients
vanish, both nonzero local pairs at a given index must agree. For
distinct nonzero vectors there is then a position where only one is
nonzero and another where the other is nonzero. One of the J or Z
entries between these positions detects them, as checked by `corner`.
Toggling it reverses the pairing bit. Thus for fixed nonzero x the
average of the sign of its pairing with y is zero except at y = 0,x.
Averaging over y counts membership of x in the radical. Summing
over x gives 3 − 2/4^k. A nonzero radical has at least four elements
by parity. This gives the displayed lower bound on nonsingularity.
[pcc:unverified]

## Verification record

All declarations are in `EllipticRank.Recursion` in [Recursion.lean](Recursion.lean).

| Names | Scope |
| --- | --- |
| Matrix, Data, Space, ca, cz, form | Binary coordinates and the two coefficient functions |
| localZero, corner, separate, plus, additive, dep, toggle, mean | Exact mean for unrestricted matrix parameters using [Mean.moment](../mean-radical/Mean.lean) |
| Vec, block, col, row, join, sums, total, diag, sumDiag | Block operations and row sums |
| step, back, rebuild, unpack, transition, preservedMean | Bijection and moment after the update for fixed K |
| border, last, polar | Scalar implications of the torsion equations and mixed outer product identity |
| sym, pairing, parity, size, third | Alternating form, even nullity from [Forms.average](../alternating-forms/Forms.lean), radical size and fraction at least one third |

[PARI checks](rank.gp) solve the norm equations and compare the
direct rule with [ellrank](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank).
[Python controls](controls.py) read the resulting signs, compare all
325 insertion orders with labels restored, enumerate the 31 kernels
and check the exact mean through three prime slots. The omitted-triple
control changes three bounds. See the [verification log](verification.log).
These checks do not establish the local comparison or prime densities.
[pcc:unverified]

Run from this directory with PARI/GP and the pinned Mathlib checkout already built.

```sh
sha256sum -c SHA256SUMS
exp build -- env LEAN_NUM_THREADS=4 bash verify.sh "$MATHLIB" | diff -u verification.log -
```
