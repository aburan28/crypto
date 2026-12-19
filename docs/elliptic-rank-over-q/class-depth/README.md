# Changing the rational isogeny representative costs at most one level

For every B,D ≥ 0 there are rank-zero curves E over ℚ such that on
**every** curve F rationally isogenous to E, **every** pure Selmer
rank at levels 2,4,…,2^(D+1) exceeds B. The conclusion allows the
choice of F and of level to depend on the twist. It concerns the
minimum of these upper bounds. A uniform bound on Mordell–Weil rank
over ℚ remains open. [pcc:unverified]

Here E is a twist of y² = x³ − x. Even the following more precise
statement holds. Write r_i for Smith's rank at 2^(i+1), starting at
i = 0. Fix m ≥ 1. On the set of integer twist parameters with
r_i(E) = 2m for 0 ≤ i ≤ D+1 and zero thereafter, every F satisfies

* r_i(F) ≥ 2m for 0 ≤ i ≤ D,
* r_i(F) = 2m for 1 ≤ i ≤ D,
* r_i(F) = 0 for i ≥ D+3.

This set has positive density in the integer parameter count by
[Smith I, Theorem 1.5](https://arxiv.org/pdf/2207.05674#page=4)
and the [earlier mass calculation](../finite-depth/README.md)
with D replaced by D+1. The parameters may repeat a squareclass.
Finitely many squareclasses contribute only O(√H) integers up to H.
The claim gives no bound on the density uniform in m or D.
[pcc:unverified]

## Arithmetic inputs outside Lean

The [definition of Selmer rank](https://arxiv.org/pdf/2207.05674#page=2)
uses the quotient by the image of rational torsion. The source rank
vanishes by Kummer at i = D+2. Isogeny preserves rational rank, so
on every model the quotient at level i equals Sha[2^(i+1)] by
[Kummer exactness](../README.md). Write A for the 2-primary part of
Sha and put

    L_i(A) = A[2] ∩ 2^i A.

This is the image of multiplication by 2^i on the finite group
Sha[2^(i+1)]. Its size is 2^r_i by the elementary divisor theorem.
Indeed each cyclic factor of full order contributes one binary
dimension, and every smaller factor contributes zero. The images
of independent full-order generators are independent after that
multiplication. No finiteness assumption on Sha is needed.

For the twist with roots 0,d,−d, the three products in
[Smith II, (3.1)](https://arxiv.org/pdf/2207.05143#page=11)
are −d²,2d²,2d². Thus E has no rational cyclic 4-isogeny.
For any rational isogeny E → F, remove the largest full torsion
subgroup E[a] in its kernel by factoring through [a]. The remaining
kernel is cyclic by the two invariant factors of the original
kernel, and the factor map is defined over ℚ by uniqueness.
Its order cannot be divisible by four, since its unique subgroup
of order four would be Galois stable. This handles arbitrary
targets without restricting the odd part of the degree.

The resulting map and its dual compose both ways to multiplication
by the degree. They act on Sha by functoriality of cohomology and
local restriction. See the [isogeny notes](https://math.mit.edu/classes/18.783/2013/LectureNotes5.pdf)
and [Conrad on isogeny invariance](https://math.stanford.edu/~conrad/BSDseminar/Notes/L6.pdf).
On 2-primary groups multiplication by any odd integer is invertible,
as is seen on each finite exponent subgroup. Divide the reverse map
by the odd part and double it if the original cyclic degree was odd.
This gives maps f : A → T and g : T → A composing both ways to
doubling, where T belongs to F. The geometric and cohomological
identifications here are external. [pcc:unverified]

## Why the shift is one

Let X = L_(i+1)(A), Y = L_i(T) and K = Y ∩ ker g. For x in X
choose a with 2^(i+1)a = x and put b(x) = 2^i f(a). Then g b(x) = x
and 2b(x) = f(x) lies in K. For each attained k = f(x) choose
one representative r(k) in X. There is an injection

    X × K → K × Y
    (x,h) ↦ (f(x), b(x) + h − b(r(f(x)))).

The second coordinate is divisible by 2^i and killed by two.
Equal first coordinates let us cancel the representative. Applying
g recovers x and then cancellation recovers h. Thus |X| ≤ |Y|.
The reverse comparison follows by exchanging the maps. Sandwiching
an interior level between equal source levels gives equality.
One step after the first zero the target must be zero too.
Take m = floor(B/2)+1 for the initial assertion.

## Formal record and independent checks

All names are in `EllipticRank.ClassDepth` in [ClassDepth.lean](ClassDepth.lean).

| Declaration | Lean scope |
| --- | --- |
| Layer | Subtype defining L_i |
| adjacent | Counting injection for arbitrary additive groups with finite target layer and gf = 2 |
| interior | Two-sided comparison for equal neighboring cardinalities with fg = gf = 2 |
| class_failure | Simultaneous strict lower bounds for every target under Distribution, Kummer and the source rank-zero layer formula |
| window | Exact interior and final vanishing from the source profile and both compositions, assuming finite layers |

The [audit](verification.log) builds [Depth.lean](../finite-depth/Depth.lean)
first. [controls.py](controls.py) enumerates maps on six finite groups
by generator images. Removing the shift fails for 67 of the 214 pairs
satisfying both compositions. The quotient from order eight to order
two with reverse multiplication by four also tests the degree restriction.
[rank.gp](rank.gp) computes (r₀,r₁) using [PARI ellrank](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank)
on all four models at d = 17 and 113. At 17 a neighbor changes (2,0)
to (0,0). At 113 a neighbor changes (2,2) to (2,0). These finite
checks are independent of Smith's theorem. [pcc:unverified]

```sh
sha256sum -c SHA256SUMS
exp build -- env LEAN_NUM_THREADS=4 bash verify.sh "$MATHLIB" | diff -u verification.log -
```
