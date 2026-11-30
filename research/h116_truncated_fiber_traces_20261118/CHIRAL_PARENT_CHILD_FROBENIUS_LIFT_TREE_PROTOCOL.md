# H116 chiral parent-child Frobenius lift-tree protocol

Protocol ID: `H116-CHIRAL-PARENT-CHILD-FROBENIUS-LIFT-TREE-001`

Filed after the flat second-lift cycle-count panel was measured null and before
evaluating any parent-child lift-tree bit against a scalar label.
[pcc:unverified]

## Related work and novelty boundary

Successive division preimages of a point on an elliptic curve and their Galois
action are classical arboreal/Kummer objects.  Jones--Rouse, *Galois theory of
iterated endomorphisms*, <https://arxiv.org/abs/0706.2384>, constructs the
preimage tree for multiplication maps on abelian algebraic groups.  The
elliptic-curve image is studied quantitatively by Cerchia--Rouse,
*Uniform bounds on the image of the arboreal Galois representations attached
to non-CM elliptic curves*, <https://arxiv.org/abs/1909.07468>.  For curves
with rational 2-torsion, Liang--Rouse, *The density of odd order reductions
for elliptic curves with a rational point of order 2*,
<https://arxiv.org/abs/1810.10583>, studies the corresponding affine 2-adic
representation.  Jones's survey <https://arxiv.org/abs/1402.6018> explains
why Galois acts by automorphisms of the complete preimage tree rather than by
an arbitrary permutation of each level.

Targeted repository, arXiv, ePrint and web searches found no generic
prime-field ECDLP scalar-parity decoder from the parent-decorated Frobenius
cycle signature below.  In particular, the cited image and density results do
not supply such a decoder.  This is a prior-art screen, not a novelty proof.
[pcc:unverified]

## Information discarded by the flat control

For every admitted marked source or dual model

```text
E: y^2 = x^3 + A*x^2 + B*x,       T=(0,0),
N(x) = (x^2-B)^2,
D(x) = 4*x*(x^2+A*x+B),
H(x) = N(x)^2-B*D(x)^2,
```

the prior panel factored the degree-eight polynomial `H` and retained only the
complete cycle census on the 16 points in `[4]^-1(T)`.  It discarded the map

```text
[2] : [4]^-1(T) -> [2]^-1(T).
```

Consequently two Frobenius actions with the same leaf-cycle counts but
different placement of leaf cycles above first-lift parent orbits were
identified by the control.

## Frozen parent-child observable

For every irreducible factor `h` of `H`, compute in `F_p[x]/(h)`

```text
u = N(x)/D(x).
```

Require `u^2=B`.  Its minimal polynomial is a distinct factor of `U^2-B` and
has degree `e` in `{1,2}`.  In the minimal parent field, independently test the
quadratic character of

```text
u*(u^2+A*u+B).
```

This records whether the two parent points over that parent x orbit form two
Frobenius cycles of length `e` or one cycle of length `2e`.  Assign the point
cycle(s) lifted from `h` to that parent x orbit and accumulate their counts for
leaf-cycle lengths `(1,2,4,8,16)`.

There are at most two parent x orbits.  Represent each by

```text
(present, parent_x_degree_is_2, parent_y_is_square,
 c1, c2, c4, c8, c16).
```

Canonically sort the present profiles by this tuple and pad to two slots.  A
slot uses one presence bit, one degree bit, one y-splitting bit and the
lossless cycle-count widths `(5,4,3,2,1)`, for 18 bits.  Thus each marked fiber
contributes 36 bits and the eight ordered source/dual fibers contribute 288
Boolean features.  Test each bit and its complement separately: 576 frozen
candidate rules predicting canonical scalar parity on the 1,520 frozen
nonidentity targets.  No XOR, pairwise, learned or post-selected combinations
belong to this gate.

## Frozen flat control

On the same admitted models and scalar labels, rerun the previously frozen
120 flat cycle-count bits and 240 bit/complement rules.  Use exactly the same
within-curve permutations as the candidate panel.  Report both independently
reselected maxima, exact-rule counts and family-wise empirical p-values.  The
flat arm must reproduce the committed second-lift result or the run fails.

## Frozen algebraic controls

Retain every inherited branch, resultant, binary-quartic, genus-one,
marked-isogeny, rational-halving and flat second-lift control.  Additionally,
for every admitted source/dual model require:

1. every child factor maps through a nonzero duplication denominator to a
   root of `U^2-B`;
2. a nonconstant parent has Frobenius degree exactly two, while a constant
   parent has degree one;
3. the parent y-character is computed in the minimal parent field, not in a
   possibly even-degree child extension;
4. every child point-cycle length is divisible by its parent point-cycle
   length;
5. the distinct parent minimal polynomials reconstruct `U^2-B`;
6. parent point cycles have weighted census four;
7. the children over a parent x orbit of degree `e` have weighted census
   `8e`;
8. summing parent-decorated child counts exactly reconstructs the flat
   16-point cycle census;
9. the canonical two-slot encoding is sorted and has its frozen width.

The pre-run selftest must pass all inherited fixtures plus all 296 nonsingular
marked models `y^2=x^3+A*x^2+B*x` over `p in {5,7,11,13}`.

## Calibration and evidence boundary

Rank each candidate rule by `(2*M-C)^2/C` when `2*M>C`.  In each of 4,096
deterministic within-curve parity shuffles, reselect across all 576 candidate
rules.  Separately reselect the 240 flat-control rules on the identical
shuffle.  Retain total and covered exact counts, all control counters,
per-curve scores and a byte-identical deterministic replay.

A total exact feature with a generic proof would give the public binary
recursion

```text
d=k mod 2,
Q'=[2^(-1) mod r](Q-[d]P)=[floor(k/2)]P.
```

The fixed-degree field arithmetic and factorization have polynomial expected
cost in `log p`, and the recursion would make `O(log r)` calls.  Thus a proved
generic rule would be polynomial-time and hence subexponential.  A finite
exact fit remains only a candidate.  A null closes only the frozen 288 bits
and complements, not the complete depth-two arboreal representation.
[pcc:unverified]
