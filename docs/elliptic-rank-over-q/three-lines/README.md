# The finite density bound on binary pairs

**Finite theorem in Lean.** Let U be any finite binary vector space.
Take a nonempty finite indexed family of alternating bilinear forms Dₕ
on U × U, allowing repetitions. Suppose that for every linear functional
a on U the following change permutes the family, counting multiplicity.

    Dₕ(x,y) ↦ Dₕ(x,y) + a(x₁)a(y₂) − a(x₂)a(y₁)

Then at least 11/126 of the forms have zero radical.
[Binary.fraction](Binary.lean) proves the integer count inequality.
It allows an empty index set as well. This discharges the two weighted
hypotheses of [Uniform.uniform](../uniform-completions/Uniform.lean)
in this setting. The permutation law is the only extra assumption
on the family. [pcc:unverified]

## The three lines

Evaluate x at a by taking (a(x₁),a(x₂)). The three lines in the binary
plane correspond to the images of u ↦ (u,0), u ↦ (0,u) and u ↦ (u,u).
A pair of distinct nonzero vectors is silent when every evaluation
has zero determinant on the pair. By the
[common-line lemma](../uniform-completions/Uniform.lean) both
evaluation functions have values in a common line. Separation by the
dual puts the original vectors in the corresponding image. Any two
of the three images are complementary.

Write Q for the size of U. Partition the sample by the three
restrictions of Dₕ to these images. Each permutation preserves all
three restrictions. Work in one part. For each nonzero vector in one
image assign weight zero if it lies outside the radical of the
restriction. Otherwise assign five if the restriction is nonzero or
both other restrictions are nonzero. Assign one in all other cases,
including zero and vectors outside the three images.

### Capacity

A nonzero restriction has a pair with value one. Its radical and
three translates by the pair and their sum are disjoint. Thus it
has at most Q/4 elements. Across the eight possible patterns of
vanishing restrictions, the total price of qualifying vectors,
including a separate zero for each image, is at most 30Q/4.
A nonzero vector in an image has at most Q silent partners. A vector
outside the images has at most two. Zero has Q² partners. Summing
weight times partner count gives at most

    Q² + 2Q² + Q(30Q/4) = 21Q²/2.

This is the capacity inequality in [Lines.budget](Lines.lean).
[pcc:unverified]

### Cost

[Binary.sizes](Binary.lean) applies the archived
[alternating form average](../alternating-forms/Forms.lean) to the
indicator of the given nullity. Odd nullity would give mean zero
even though the form itself contributes one. The radical therefore
has one, four or at least sixteen elements. Every radical vector has
weight at least one. [pcc:unverified]

Consider a radical with four elements that no evaluation detects
invertibly. Fix a nonzero x in it. Each other nonzero vector forms
a silent pair with x, putting all of them in the same image. If a
different image had zero restriction, the pairing between these two
images would have a nonzero left kernel. Its right kernel has the same
size by summing the sign of the pairing in opposite orders. A nonzero
right kernel element would then annihilate both images and thus be a
radical vector outside the first, a contradiction. Each of the three
nonzero vectors consequently has weight at least five. This proves
the required cost of sixteen. [pcc:unverified]

[Binary.fixed](Binary.lean) now invokes the weighted incidence proof.
[Binary.fraction](Binary.lean) sums the resulting counts over all
triples of restrictions. See the
[earlier derivation](../uniform-completions/README.md) for the
quadratic test and the constants. [pcc:unverified]

## Relation to rank over Q

[Binary.subgroup](Binary.lean) supplies the permutation law directly
from a splitting cochain on a group G. The index set is a finite
subgroup H. Evaluations p vanish on H and the cochain γ satisfies

    γₓᵧ(gh) = γₓᵧ(g) + γₓᵧ(h) + det(pₓ(g),pᵧ(h)).

Assume the forms on H equal a fixed pairing plus γ, and each dual
functional is represented by some g acting by the corresponding
evaluation with g² in H. Then multiplication by g² supplies the
required permutation. For any nonnegative integer statistic on H
bounded by nullity the theorem gives at least 11/126 zeros.

For the [one-prime application](../one-prime/README.md), use nullity
itself as the statistic. The arithmetic argument identifies this with
the pure image dimension from 4-descent for an eligible prime. The
rank can vary among primes with the same Frobenius data. The zero
upper bound would force rank zero on every prime in those classes.
The construction of the governing extension, the local pairing
comparison, the rank inequality for the actual curves and the
Chebotarev passage to prime density remain external. This result
leaves the rank of the unchanged seed and uniform rank over Q open.

## Declaration and test record

The [audit](verification.log) checks all 37 source declarations. The
names in each row use the stated namespace and file.

| Namespace and file | Declarations | Scope |
| --- | --- | --- |
| EllipticRank.Lines in [Lines.lean](Lines.lean) | Ix, Pair, radical, flat, silent, Frame, Alt, Alt.left, Alt.zero | Three embeddings, pairing properties and radical |
| Same | quarter, cross | Four translates and equal kernel counts for transposes |
| Same | heavy, fee, price, priceBound, paid, weight, paidPos, weightPos, piece | Weight construction, positivity and the eight patterns |
| Same | mates, pure, budget | Silent partner counts and capacity for a frame with ambient size Q² |
| Same | plane, opposite, cost | Four-element radical, opposite kernel and cost given size alternatives |
| EllipticRank.Binary in [Binary.lean](Binary.lean) | embed, ev, separate, frame, form, alt, sizes | Coordinate realization, alternating form and nullity parity |
| Same | restrict, fixed, fraction, subgroup | Restriction fibers, total count and cochain consequence |

[Direct controls](controls.py) test all square binary matrices of
sizes one through four against their transposes. In dimension eight,
allowing only coordinate changes gives one nonsingular form out of
sixteen, below 11/126. The missing mixed change takes that sample
outside itself. Restoring all symmetric changes gives 448 nonsingular
forms out of 1,024 for the zero starting form. The verifier also
replays the [earlier orbit controls](../uniform-completions/controls.py).
The diagonal example refutes dropping the all-functionals hypothesis
in favor of changes at a fixed basis. [pcc:unverified]

Run from this directory with the pinned Mathlib checkout already built.

```sh
sha256sum -c SHA256SUMS
exp build -- env LEAN_NUM_THREADS=4 bash verify.sh "$MATHLIB" | diff -u verification.log -
```
