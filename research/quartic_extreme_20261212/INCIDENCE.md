# A trace-localized incidence bound

For an odd auxiliary prime $\ell\le p^{1/1000}$ count ground-field genus-three hyperelliptic curve classes whose canonically polarized Jacobian has a geometric hyperelliptic neighbor of the type used in [the certificate](README.md). Require that for one sign $\epsilon=\pm1$ all three real normalized roots satisfy
$$
 0\le 2-\epsilon x_i\le p^{-3/50}.
 \tag{1}
$$
With $k=\lfloor p^{1/50}\rfloor$ the count is
$$
 \boxed{\ll \ell^6 p^4/k+\ell^{12}p^{7/2}+\ell^{24}p^3.}
 \tag{2}
$$
In particular the estimate is uniform in the short hit prime, including three. [pcc:unverified]

## Equations on each ordering twist

Use the [ambient degree theorem](https://github.com/isogeny-labs/crypto/blob/393ffd52be872b8430b682c1fa319bbc8f45e33c/research/quartic_rotations_20261212/DEGREE.md) and its [incidence review](https://github.com/isogeny-labs/crypto/blob/749e80298a3b70a5a5404e7edaaa1eeddbc6b4df/research/quartic_torelli_20261212/INPUTS.md). The isogeny has polarization multiplier $\ell^2$ and elementary divisors $(1,\ell,\ell,\ell,\ell,\ell^2)$. The geometric incidence is contained in the nonzero binary-octic equation of degree at most
$$
 27 d_\ell,\qquad d_\ell=(\ell^{12}-\ell^6)/(\ell^6-\ell^5).
$$
Here one needs the norm construction, beyond a count of its rational zeros. The ambient theta norm, after clearing torsion with a power $r$, has homogeneous octic degree $27r d_\ell$. Each factor meeting the smooth locus occurs with multiplicity at least $r$. Removing irrelevant factors and multiplicities leaves the stated divisor. Its support on smooth octics is intrinsic, since the zero condition there is the vanishing of a transported theta evaluation on at least one target. In particular the support is unchanged by a projective change of coordinates or constant twist. Noncontainment on the geometric hyperelliptic locus holds in the indicated characteristics by [the all-prime rotation argument](https://github.com/isogeny-labs/crypto/blob/393ffd52be872b8430b682c1fa319bbc8f45e33c/research/quartic_rotations_20261212/ROTATIONS.md).

On the split $M_{0,8}$ normalize three marks to $0,1,\infty$ and substitute the branch form with the remaining five marks. The resulting equation is nonzero because every smooth geometric branch orbit has a representative in this chart. Its degree is $O(\ell^6)$. In the fixed projective embedding of [SLICES.md](SLICES.md) the sum of degrees of the closures of these geometric hypersurface components is $O(\ell^6)$. For example the embedding coordinates on the normalized chart are fixed-degree rational functions after clearing common denominators. Intersect a component with four general hyperplanes and apply Bézout in the chart. General intersections avoid its boundary, and the coordinate denominators can be chosen nonzero on the chart using the cross-ratio embedding. This bound is unchanged by linear descent on an ordering twist.

No bound on an auxiliary splitting field is required. On each twist take the union over the geometric components. A rational point of a component not fixed by Frobenius lies also on its distinct Frobenius transform, costing $O(\ell^{12}p^3)$ in total by Bézout and the degree point bound. A fixed reduced geometric component descends to the ground field and has the hypotheses of the slicing lemma with degree $d\ll\ell^6$. In particular $d^2=o(p)$ uniformly. We may sum powers of component degrees by the corresponding power of the sum.

As in [the trace calculation of #7953](https://github.com/isogeny-labs/crypto/blob/e43341e71aec564b72ae77dd3e2da22efe3b4478/research/quartic_middle_20261212/TRACE.md), every ground-field branch orbit occurs on some ordering twist. The rational genus-zero form is split over a finite field, and the same ordered twisted configuration gives at most two curve classes. More explicitly, the ordered configuration has no projective stabilizer fixing all labels, so for fixed Frobenius permutation its descent datum on the marked line is unique. The two double-cover twists change the common sign, invisible in (1). Summing over the fixed $8!$ twists with this bounded multiplicity allows all branch polynomials and automorphisms.

## Why an even split supplies inertia

Take a good normalized plane curve from [SLICES.md](SLICES.md) and delete the points over the marked boundary. Call the resulting smooth geometrically connected curve $U$. On a geometric ordering chart let $\mathcal V$ be the rank-six first cohomology of the double covers with five-adic coefficients. The system
$$
 \mathcal F_k=\operatorname{End}(\operatorname{Sym}^k\mathcal V),\qquad
 D=\binom{k+5}{5},\quad \operatorname{rank}\mathcal F_k=D^2
$$
descends to every ordering twist. The two lifts of each projective coordinate change differ by a deck sign and give identical endomorphism actions, hence satisfy descent. It is pure of weight zero. Its trace on a rational point is the squared absolute value of the symmetric character on unitary normalized eigenvalues, since dual eigenvalues invert and the scalar weight cancels.

All local monodromies are tame for sufficiently large $p$. Geometrically we can use the split family on the normalized marking chart. The five-adic lattice of first cohomology has image in $\mathrm{GL}_6(\mathbf Z_5)$, whose congruence quotients involve only a fixed finite set of primes. Wild inertia at any deleted point thus acts trivially, also on every indicated tensor. This argument is uniform in $k$.

At some deleted point the limiting stable marked sphere has an even edge. Over the geometric local field after finite extension take the admissible double cover, or construct it by the usual degree-two stable reduction. On each component the cover branches at its marks and the odd nodes; an unbranched component lifts to two copies. At an odd node the two branches have ramification index two and one uses a square root of the smoothing parameter. At an even node there are two edges over the node. These descriptions follow from parity on either side of each cut. Equivalently normalize the marked semistable model in the quadratic function field after making the vertical orders even by an even base change. On a component the orders at adjacent nodes modulo two are the branch counts in their subtrees, by summing the principal-divisor degree equations on that side. One may subdivide nodes first to account for thickness. Locally the only nontrivial tame node cover has the square map on both branches. Resolution or contraction of unstable rational components does not change the graph's first Betti number.

Cut the marked tree at the chosen even edge. On **each** side its lifted subgraph is connected. There is at least one mark, so some lifted vertex is connected over its vertex. Grow the subtree from that vertex. At a split vertex both copies attach by the two lifts of the incoming unramified edge, and a connected vertex attaches by at least one edge. The two lifted edges between the sides therefore make a cycle even at a simultaneous degeneration. The Jacobian has positive toric rank by the generalized Jacobian description of semistable reduction.

We use the semistable monodromy theorem for abelian varieties and the Néron–Ogg–Shafarevich criterion. After this finite extension inertia acts unipotently on first cohomology and cannot act trivially, since the semiabelian special fiber has positive toric rank. This is geometric inertia at the puncture. We thus get a nonidentity unipotent element on $\mathcal V$, with no assumption that the section meets the boundary transversely. This graph argument avoids any choice of signs or tangent directions for simultaneous vanishing cycles.

## Uniform invariant fraction

Let $A$ be the logarithm of that unipotent on a six-dimensional characteristic-zero space, so $A$ is nonzero nilpotent. The invariant space in the endomorphism module is contained in the kernel of commutation with the infinitesimal symmetric action of $A$. Indeed commuting with a unipotent is equivalent to commuting with its logarithm.

In a Jordan basis keep a single arrow of $A$ and scale all the other arrows to zero. This is a limit of conjugates by a diagonal one-parameter subgroup, by giving the retained arrow weight zero and all others positive differences along their chains. Kernel dimension can only rise at this specialization by the rank minors. For the resulting rank-one operator the six-space is one two-string plus four trivial coordinates. On degree $k$ symmetric tensors the strings of length $j+1$ occur $\binom{k-j+3}{3}$ times for $0\le j\le k$, by ordinary monomials in the trivial coordinates. There are $\binom{k+4}{4}$ strings. A commuting map is determined by the images of their generators. Consequently the invariant dimension is at most
$$
 D\binom{k+4}{4}=\frac{5}{k+5}D^2 .
$$
This also bounds invariants of the dual by the trace pairing. It requires no classification of the full geometric monodromy group.

## Counting extreme traces

At a point satisfying (1), after a common sign each unitary eigenvalue has distance at most $p^{-3/100}$ from one. All degree-$k$ monomials have distance at most $k p^{-3/100}$ from one by telescoping, hence the normalized trace of $\mathcal F_k/D^2$ (meaning the trace divided by its rank) is at least $1/4$ for large $p$. At every other rational point the same statistic is nonnegative.

On $U$ the genus is $O(d^2)$ and the puncture count $O(d)$. The Grothendieck–Ogg–Shafarevich formula and tameness bound the first compact Betti number by $O(d^2 D^2)$. The second compact group is dual to dual invariants with Tate twist and hence costs at most $5D^2/(k+5)$ in dimension. Compact degree zero vanishes since there is a puncture. The trace formula and the weight bounds on a curve, followed by division by $D^2$, give
$$
 \#\{u\in U(\mathbf F_p):\text{(1) holds}\}\ll p/k+d^2\sqrt p .
$$
The growth of the representation cancels in the error. Apply the last estimate in [SLICES.md](SLICES.md) to each fixed component. Its cost is $O(p^4/k+d^2p^{7/2}+d^4p^3)$. Summing components and the exceptional intersections proves (2). ∎
