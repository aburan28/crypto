# A uniform fraction of rank-zero completions

**Arithmetic claim for independent review.** Fix any squarefree positive
n with k ≥ 1 prime factors, each 1 modulo 8 and each a square modulo
every other. Among primes q that are 1 modulo 8 and nonzero squares
modulo every p dividing n, a subset of relative natural density at least

    max(2^(−k−1), 11/126)

gives rank zero on y² = x³ − (nq)²x over Q. More precisely, on this
subset the pure 2-Selmer dimension is 2k+2 and the pure image from
4-descent is zero. The second lower bound is independent of n. It
improves the [one-prime argument](../one-prime/README.md) from k = 3
onward. The eligible primes themselves depend on n. There is no
uniform estimate here on the size of the first suitable prime.
[pcc:unverified]

The conditional [Lean theorem](Uniform.lean) proves the fraction from
a weighted count and a pointwise cost inequality. Their geometric
verification below is partly on paper. The arithmetic comparison is
external. The argument changes the original curve. It supplies no
upper bound for the original seed and leaves uniform rank over Q open.
[pcc:unverified]

## Finite statement

Let A be an m-dimensional binary vector space of size Q, and let V
be the binary plane with determinant pairing ω. Put W = Hom(A,V).
Use a nonempty finite index set X with alternating forms Dₕ on W,
allowing repetitions. Suppose that for each a in A a permutation Tₐ
of X satisfies

    D_{Tₐ h}(x,y) = Dₕ(x,y) + ω(x(a),y(a)).

Then at least 11/126 of the forms are nonsingular. In particular one
may fix any alternating matrix on two blocks of size m and add a
uniform symmetric m by m matrix to the upper right block and its
transpose to the lower left. Adding aaᵀ to the symmetric matrix
permutes the sample. [pcc:unverified]

### Which pairs can the permutations detect?

Call x,y silent if ω(x(a),y(a)) vanishes for every a. If they are
distinct and nonzero they must take values in a common binary line.
Indeed at some u exactly one value is zero, say y(u) = 0. Whenever
y(a) is nonzero, both x(a) and x(a+u) are multiples of y(a).
Their sum x(u) is nonzero and must equal y(a). Adding a fixed point
where y is nonzero handles the remaining inputs. This is
`Uniform.line`. [pcc:unverified]

For x fixed, let c(x) count its silent partners. The zero vector has
Q² partners. A nonzero x taking values in a line has Q partners,
all maps into that line. A surjective x has two, zero and itself.
For any x,

    Pr[x in rad Dₕ] ≤ c(x)/Q².

Indeed the indicator is the average of (−1)^Dₕ(x,y) over y. For any
nonsilent pair a permutation reverses the sign, so those averages
over h vanish. Each remaining term contributes at most one.
`Uniform.incidence` implements this cancellation. [pcc:unverified]

### A weighted upper bound

For each of the three lines L of V write W_L = Hom(A,L), of size Q.
The restriction of Dₕ to W_L is invariant under every Tₐ. Partition
X according to the three restrictions and work on each nonempty part
separately. Let b be the number of nonzero restrictions. Give zero
and all surjective maps weight one. For a nonzero x in W_L give
weight zero if it lies outside the radical of the restriction. Such
x can never be a radical vector of Dₕ. Otherwise use the following
weights.

| Restriction on W_L | b < 2 | b ≥ 2 |
| --- | --- | --- |
| Zero | 1 | 5 |
| Nonzero | 5 | 5 |

A nonzero alternating restriction has rank at least two, so at most
Q/4 maps qualify on that line. The sum p of weights of all nonzero
maps into lines satisfies

    4p/Q ≤ 4(3−b)+5b   for b < 2,
    4p/Q ≤ 20(3−b)+5b  for b ≥ 2.

Both expressions are at most 30 in their respective ranges. Thus
the capacity ∑ₓ w(x)c(x) is at most Q² + 2Q² + Qp ≤ 21Q²/2.
By incidence the mean weight of the radical is at most 21/2.
`Uniform.lineBudget` checks the scalar inequality. The geometry and
the partition giving its hypotheses are paper deductions. [pcc:unverified]

### Why invisible planes cost sixteen

The radical has even dimension since the ambient dimension and the
rank of an alternating form are even. Dimension at least four costs
at least sixteen because every radical vector has positive weight.
For dimension two call the plane visible if some evaluation is
invertible on it. Otherwise the common-line lemma puts the entire
plane inside some W_L.

If that line has a zero restriction and b < 2, another line M also
has zero restriction. In the direct sum W_L ⊕ W_M the matrix is then
zero on both diagonal blocks. Its two cross blocks are transposes of
one another. Their nullities are equal because both are square. Thus
a nonzero radical wholly inside W_L is impossible. This rules out the
only case in which an invisible plane could have unit weights.
Its weight is therefore 1 + 3·5 = 16. [pcc:unverified]

Write G and U for the fractions of nonsingular forms and forms with
visible radical plane. Their costs are at least one and four. Thus

    16 − 15G − 12U ≤ 21/2.

### Converting visible planes to nonsingular forms

For a visible plane with basis x,y choose u where ω(x(u),y(u)) = 1.
The function f(a) = ω(x(a),y(a)) is quadratic. Its difference in
direction u is 1 plus a linear functional. If the functional is zero,
one of a,a+u works everywhere. Otherwise take v on which the functional
is one. One of a,a+u,a+v,a+v+u works for every a. Hence at least a
quarter of the evaluations are invertible on the radical.

For each such a the updated form is nonsingular. Testing a new radical
vector against x,y forces its evaluation at a to vanish. It is then
in the old radical, where evaluation is injective. Averaging over a,
each Tₐ preserves counts, so U ≤ 4G. Substitution gives 11 ≤ 126G.
These steps are formalized in the Lean file. [pcc:unverified]

## Application to primes

Use the finite quotient Γ, subgroup H and cochains in the
[one-prime comparison](../one-prime/README.md). Take X = H and m = k+1.
There the old Selmer group has coordinates x(gᵢ) in V including the
torsion coordinate. Identify it with W by linear extension from a
basis of A. For a binary vector a choose the ordered product g of the
gᵢ for which aᵢ = 1. Evaluation gives x(g) = x(a) since the original
classes are homomorphisms. Every square g² lies in H. The cochain
identity gives γₓᵧ(g²h) = γₓᵧ(h) + ω(x(a),y(a)) for h in H. Thus
left multiplication by g² gives exactly Tₐ. This uses squares of
products, including mixed terms missing from products of coordinate
squares. [pcc:unverified]

The preceding comparison uses the
[Monsky coordinates](https://arxiv.org/pdf/1511.03810#page=3),
[Selmer pairing](https://arxiv.org/pdf/2103.08530#page=5) and
[Chebotarev theorem](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=173).
Conjugacy invariance passes the good proportion on H to a relative
density of eligible primes. Both lower bounds concern the identical
property of nonsingularity on the full old Selmer group. This step
retains all the arithmetic assumptions of that comparison and needs
independent review. [pcc:unverified]

## Verification record

All names are under `EllipticRank.Uniform` in [Uniform.lean](Uniform.lean).

| Names | Statement or purpose |
| --- | --- |
| bit, rad, good, visible | Indicators, radical membership, nonsingularity and a detected plane |
| shared, line | Distinct nonzero additive maps silent on every input have a common line |
| cover | Four translates of a nonzero determinant test cover the input group |
| removePair, count | Symmetry, additivity of evaluation and the permutation law imply U ≤ 4G |
| incidence | Additivity in the second input and the permutation law bound each radical incidence |
| weightSum, capacity | Weighted radical size and weighted count of silent pairs |
| lineWeight, lineBudget | Numerical upper bound for three lines given the restriction counts |
| uniform | Conditional fraction under the capacity and cost inequalities and the displayed evaluation laws |

[Independent tests](controls.py) enumerate the full symmetric shifts
in every orbit through dimension six, plus eight orbits in dimension
eight. They check silence counts, weights, local and global inequalities
and actual nonsingularity by exhaustive kernel enumeration. Restricting
to diagonal changes loses the mixed update. Giving all radical vectors
weight one fails on invisible planes, including 588 in dimension six.
See the [audit and results](verification.log). [pcc:unverified]

Run from this directory with a built checkout of the pinned Mathlib revision.

```sh
sha256sum -c SHA256SUMS
exp build -- env LEAN_NUM_THREADS=4 bash verify.sh "$MATHLIB" | diff -u verification.log -
```
