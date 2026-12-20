# Counting alternating matrices in the descent recurrence

[Forms.lean](Forms.lean) connects the [border process](../border-moment/Border.lean)
to actual matrices. In particular matrixLaw states

    #{M alternating of size 2i over F₂ with nullity 2j}
       = #{M alternating of size 2i over F₂} · Border.kernel.P i j.

The equality is in the reals. The zero matrix belongs to the sample
space, so the identity determines the probability. Here alternating
means xᵀMx=0 for every x. The nullity uses the right kernel of
matrix-vector multiplication. This is the finite transition in
[Smith II, Case 2.13](https://arxiv.org/pdf/2207.05143#page=9)
at even starting sizes. The proof does not assume a formula for the
number of forms of any rank. [pcc:unverified]

## The two radical maps

Let A be an alternating form on a finite-dimensional binary space V.
View A as a map into the dual by fixing the first argument. Let K
be its kernel, of dimension j. Every alternating form on V × F₂ is
uniquely

    B((x,t),(y,s)) = A(x,y) + s·l(x) − t·l(y)

for one A and one linear functional l. Recover A by restriction and l
by evaluation against (0,1) in the second slot. Alternation gives
skew symmetry, so these data determine both cross terms.

A pair (x,t) is in the new radical exactly when A(x,·)=t·l and
l(x)=0. There are two cases.

* If l vanishes on K, it lies in the image of the flipped map by
  duality. Skew symmetry then gives u with A(u,·)=l. The map
  (z,t) ↦ (z+tu,t) identifies K × F₂ with the new radical.
  Subtraction of tu is its inverse. The new dimension is j+1.
* Otherwise evaluating A(x,·)=t·l on K forces t=0. Here
  z ↦ (z,0) identifies the kernel of the nonzero restriction of l
  to K with the new radical. Its dimension is j−1.

Exactly a fraction 2^(−j) of the dual annihilates K by the dimension
of the annihilator. In particular the first case is certain when j=0.
Summing any real function of the new dimension over l gives the old
one-step operator times the number of columns. Summing over A and
transporting along linear equivalences gives the full law by induction
on dimension from zero.

## Why the matrix convention matters

The radical calculation fixes the first argument. Matrix-vector
multiplication puts the tested vector in the second argument of
the bilinear form. matrixRad first uses skew symmetry to switch
arguments and then evaluates on coordinate unit vectors. The result
is equality of the two kernel subspaces. This also avoids any
implicit assumption about how a basis identifies V with its dual.

## Verification record

All names below are in EllipticRank.Forms. The [audit](verification.log)
checks 13 theorems, 12 definitions, three abbreviations and two
finite instances after compiling the four imported project files.

| Declarations | Result or role |
|---|---|
| F, Form, skew, extend, strip, column, split | Scalar field, alternating forms and the bijection with the form and column data. |
| null, rad, annih, up | Radical equations and the increasing case. |
| restricted, lastZero, down, jump | Decreasing case and dimension formula. |
| dualFinite, formFinite, columnSum | Finite enumeration and exact average over new columns. |
| pull, changeSpace, pullRad, average, law | Transport of radicals and the count in any finite-dimensional binary space. |
| Alt, coords, matrixRad, matrixLaw | Coordinate matrices and the right-kernel probability at even sizes. |
| allSizes, parity, rowSum | Arbitrary sizes, zero count for opposite parity, total transition mass one. |

The [earlier proof](../border-moment/README.md) used a paper argument
to identify the finite transition. The identification is now in Lean.
The passage from the published initial law to the limit through even
sizes, the Galois and Selmer hypotheses of the chosen twists and
the empirical error bound remain external. The result controls a
distribution of upper bounds. It leaves uniform boundedness of
Mordell–Weil rank over Q open. [pcc:unverified]

## Independent controls

[controls.c](controls.c) enumerates every alternating matrix up to
size seven by choosing the independent entries and the new column.
For each old matrix it lists kernel vectors directly, counts columns
vanishing on the list, and independently measures the new nullity by
binary elimination. It also changes the zero corner to one and deletes
the transposed row separately. At size seven the former changes
1,183,085 answers and the latter changes 914,067 of 2,097,152.
Deleting the transposed row at size one is vacuous. Neither mutation
is required to change every individual nullity.

    sha256sum -c SHA256SUMS
    exp build -- env LEAN_NUM_THREADS=4 bash verify.sh /path/to/mathlib4 | diff -u verification.log -
