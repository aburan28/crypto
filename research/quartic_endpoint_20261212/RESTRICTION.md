# Low-degree restriction on a two-pair parent

Use the conventions of [WEIGHT.md](WEIGHT.md). Put $D_0=\overline M_{0,6}$ inside $Y$ by prescribing two disjoint terminal pairs. Let $i$ denote this inclusion, $D_0^\circ=M_{0,6}$ its open stratum and $A=i^*K$. Write $U=A|_{D_0^\circ}$. We show
$$
 \dim\ker\left(H^2(D_0,A)\to H^2(D_0^\circ,U)\right)
 \ll D S^2P^6 .
 \tag{1}
$$
This is an ordinary dimension estimate on the complex model. The two old even directions are primitive independent, so $U$ is the simultaneous old invariants in degree zero by [the independent direction calculation](https://github.com/isogeny-labs/crypto/blob/e43341e71aec564b72ae77dd3e2da22efe3b4478/research/quartic_middle_20261212/MIDDLE.md). Higher stalks on the compactification are allowed. [pcc:unverified]

## Odd supports

First remove from the parent the union of all new odd divisors. Filter this support by its normal crossing strata, including crossings with new even divisors. Near a stratum split the commuting odd meridians into signs on the **tensor**. Intermediate extension is locally a product of their one-variable extensions with the remaining middle complex, by the local support and cosupport characterization. This product description persists under restriction to the two old coordinates. For any nontrivial odd sign the normal costalk in that direction vanishes. In a trivial direction it contributes a shift of two by smooth purity.

The remaining complex starts in degree zero, and its degree-zero sheaf is simultaneous invariants, the ordinary direct image from the open of the remaining coordinates. In particular it has no sections supported on a proper coordinate face. Its costalk along any additional nonempty set of new even coordinates therefore starts in degree at least one, by the support spectral sequence. Thus only an open single odd divisor can contribute to support degree two. The contribution is bounded by the dimension of global sections of the simultaneous-invariant system there. This argument uses costalks within the parent, with the two old coordinates fixed.

A new odd split separates either three singletons or one singleton and one attachment from the rest, up to interchange. There is a four-odd-flag component with three actual marks. Its motions give an elliptic plane group independently of the two old shears. Count orbits as in [the parent calculation](https://github.com/isogeny-labs/crypto/blob/e619d192e8e219d1f158313213f864afed27ca1b/research/quartic_eight_20261212/PARENT.md). In the complementary four-space two independent diagonal shears give $O(q)$ projective single orbits and $O(q^4)$ pair orbits by Burnside. For fixed representatives the plane adds boundedly many single types and $O(q)$ pair types. Pure plane lines alongside a vector or each other have boundedly many joint types. Hence $O(q^2),O(q^6)$ suffice. Angular vectors fixed on each finite orbit cost at most $D$, since one value determines its translates. This proves the required odd support bound by localization.

## The cone on the rest

Write $j_0:D_0^\circ\to D_0'$ for inclusion after these deletions. Set
$$
 C=\operatorname{Cone}(A|_{D_0'}\to Rj_{0*} U).
$$
We need $C$ in degrees at least one. The degree-zero map is an isomorphism by successive ordinary invariants in local coordinates. **One also needs injectivity in degree one.**

Here is the local verification. In a normal polydisk fix the old punctures and the new ones as distinct coordinate factors. Cohomology on a sufficiently small disk with the middle complex computes its stalk at the center by radial conical structure. Degree one of this stalk injects into degree one on the full punctured product. Indeed the first extension over individual divisors is ordinary direct image and injects in degree one by Leray. Every subsequent Deligne truncation on a codimension $c\ge2$ stratum retains through degree $c-1$ and cannot change hypercohomology in degree one. This last assertion follows from the triangle with cone in degrees at least two. The same argument applies in the direct limit of polydisks.

The map to the full punctured product factors in degree one through the stalk of $Rj_{0*}U$. To see the maps, first leave all new coordinates punctured and keep the complete small disk in the two old coordinates. Projection to the new punctured product has derived direct image there equal to $U$. Fiberwise this follows from radial contraction to the old center and independence of the old directions, and restriction to that center realizes the isomorphism. These calculations are local over contractible pieces in the new punctured coordinates and respect their transport. Restricting further to punctured old coordinates gives the claimed factorization. This proves injectivity including at dependent triples.

It follows that $H^1(D_0',C)=H^0(D_0',\mathcal H^1C)$. Bound these sections by summing section dimensions on individual boundary strata. The summands of a stalk are indexed by the finite orbits of **all** local meridians on tuples. On any one orbit the total dimension needed is $O(D)$, as follows.

* Locally the finite characters are simultaneous. Any nontrivial one kills the middle stalk by the commuting puncture argument of [#7953](https://github.com/isogeny-labs/crypto/blob/e43341e71aec564b72ae77dd3e2da22efe3b4478/research/quartic_middle_20261212/MIDDLE.md), as angular meridians are unipotent. It also kills the new torus calculation after old invariants, either already at an old coordinate or by an invertible difference operator at a new coordinate.
* The trivial part on a transitive orbit is one-dimensional before tensoring. Fixed-depth truncation and the torus complex bound both stalks by a constant times $D$. Splitting by orbits is functorial for the adjunction map. Transport normalizes meridians and permutes their orbits, so a section is determined by at most this much data per orbit under the additional stratum motions.

With two or more new even edges use the [four-shear count](https://github.com/isogeny-labs/crypto/blob/e619d192e8e219d1f158313213f864afed27ca1b/research/quartic_eight_20261212/FACES.md), giving $O(S^2P^6)$ orbits. With just one new edge, a fourth compatible even split is available as a loop along the stratum. In the path split off an internal pair, in the star with two central marks split off those marks, and in the empty-center star split a pair from the four-mark end. Thus the same orbit bound holds, including the dependent triple. The cone long exact sequence now gives (1).

The local argument does not identify $A$ with ordinary extension across dependent triples. In particular a degree-one stalk may survive. Its injection into the new torus cohomology is what permits the section estimate. ∎
