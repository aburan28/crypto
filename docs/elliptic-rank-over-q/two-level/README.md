# How often do the first two Selmer pairings recur?

The [finite recurrence argument](../finite-recurrence/README.md) gives
31 blocks at two levels for a single plane, then uses an eight-vertex
argument to reduce this to four. Here is a count for arbitrary dimensions
and simultaneous curves. The [Lean result](TwoLevel.lean) starts with
explicit comparison data. Their construction for elliptic curves remains
an arithmetic hypothesis. [pcc:unverified]

## The bound

Take n disjoint blocks as in [§1](../finite-recurrence/README.md#1-the-proposed-finite-result).
Products form the binary vector space of dimension n, with addition by
symmetric difference. For each curve let W be the fixed 2-Selmer space
and T the radical of its initial first pairing. Let a be the rank of
the combined linear changes in the first pairings. Let

    b = sum over curves of dim(T)·(dim(T)−1)/2.

Assume the first changes are linear and that each second entry on
the common kernel V has the comparison data below. Then the number R
of products preserving both initial pairings satisfies

    2^(n−a) ≤ 4^b R.

In particular n ≥ a + 2b + 1 suffices for a nonempty return. One may
replace a by the sum of dim(W)·(dim(W)−1)/2. There are no cross terms
between different curves. For a plane with zero initial first pairing
the worst case is a=b=1. With a nondegenerate first pairing on a
plane we have b=0, so two blocks already suffice. No prime density
statement is needed. [pcc:unverified]

## Where the hypotheses enter

For each curve fix a basis of T. Each off-diagonal second entry q
is a bit on V. Fix h in V and write v for the variable point of V.
The following are inputs, with their intended arithmetic interpretation.

* For h nonzero take A=W and B the common mod-two Selmer group of
  the restriction after adjoining the square root of the h-product.
  The norm has kernel equal to the diagonal image. Only containment
  in the image is used. The base pairing is constant on V.
* The enlarged first pairing p at v is symmetric, additive in its
  first variable and adjoint along the diagonal to the norm. For each
  fixed pair of arguments it is affine in v. This includes v whose
  prime support meets h. The proposed local calculation is in
  [§2](../finite-recurrence/README.md#2-arithmetic-inputs-for-the-selection-rules).
  [Morgan–Smith, Definition 3.2](https://arxiv.org/pdf/2103.08530#page=11)
  provides the cochain construction. The affine claim for these twists
  is a separate step requiring review.
* At every v there exist lifts of the two fixed radical vectors x,y
  under the norm for which p equals q(v+h)−q(v). See the proposed
  [quadratic step](../inert-tower/README.md#2-the-quadratic-step)
  at m=2. This comparison of Cassels–Tate values remains an input.
  For h=0 trivial groups and zero pairings suffice.

In [TwoLevel.lean](TwoLevel.lean) all names are in EllipticRank.TwoLevel.
Comparison records these inputs. normMatched subtracts two representatives
of x. Their difference is diagonal, so its pairing with a lift of y is
the base pairing with y, hence zero. Symmetry handles the second argument.
The proof uses only radical membership of x and y. The base pairing
may be nonzero. fixedLift chooses representatives at v=0 and reuses them
for every v. Consequently each first difference of q is affine.
This proves vanishing of every third difference under Comparison.
[pcc:unverified]

## Counting the matches

low k means all k-fold differences vanish. In particular low 0 means
identically zero. plus, shift, zeroLow and times give the calculus of
differences, using the product rule with one translated factor.
hitLow assigns degree at most two to 1+q(v)−q(0). scoreLow and scoreIff
multiply these b factors to give an indicator f of degree at most 2b
which is one at zero. The empty product is allowed.

For any function of degree at most d nonzero at zero, let S cover its
support. If it vanishes at h, its difference along h remains nonzero
at zero, has degree at most d−1 and is supported on S union (S−h).
Induction gives |V| ≤ 2^d |S|. A nowhere-zero function already requires
S=V. This is supportBound. returns and normReturns apply it to the
indicator under the two sets of hypotheses. Substituting |V|=2^(n−a)
by rank-nullity and taking S to be the exact return set gives the stated
count. This last dimension substitution and the identification of the
entries with alternating forms are on paper. [pcc:unverified]

## Sharpness and independent controls

The exponent is optimal for abstract quadratic tests. Use b disjoint
pairs of coordinates, with one test x+y+xy per pair. A return sets all
2b coordinates to zero and leaves the others free. This example makes
no assertion about realizability by curves.

The [C controls](controls.c) evaluate binary polynomials directly.

* Of 1,048,576 ordered pairs of four-variable quadratics with zero
  constant terms, 13,776 isolate the origin.
* In five variables fix the second entry to the OR of the last two
  coordinates. Of 32,768 first entries, 3,584 attain two matches and
  none has fewer. Adding the product of the first three coordinates
  violates the lower bound in 512 cases.
* A nonzero base form on four coordinates pairs the first two.
  Two independent radical vectors have 256 pairs of lifts. Both
  affine values are independent of the lifts. Changing a cross term
  breaks adjunction and changes 256 of 512 evaluations. [pcc:unverified]

The [log](verification.log) covers twelve Lean theorems and these tests.
The C checks do not validate the arithmetic inputs. Even exact agreement
of the two pairings only controls the filtration through the next radical.
Rational classes survive every level, while classes in the finite part
of Sha can survive two levels and disappear later. No uniform bound on
Mordell–Weil rank follows from this count. [pcc:unverified]

    sha256sum -c SHA256SUMS
    exp build -- env LEAN_NUM_THREADS=4 bash verify.sh /path/to/mathlib4 | diff -u verification.log -
