# From weight three to a Siegel threefold

Let $X=M_{0,8}$, $j:X\hookrightarrow Y=\overline M_{0,8}$, $V$ the finite permutation system on $\Omega$ of [RETURNS.md](RETURNS.md), now for the full six-dimensional hyperelliptic monodromy. Use characteristic-zero five-adic coefficients, $5<q\le p^{1/22}$, at most thirty distinct primes. Write $L=j_*V$ for ordinary direct image. We prove
$$
 \dim\operatorname{Gr}^W_3 H^2(X,V)+
 \dim\operatorname{Gr}^W_3 H^3(X,V)\ll_\delta d M^{-\delta}
 \tag{1}
$$
for the range of [RETURNS.md](RETURNS.md), in particular $\delta=1/4$. All weights refer to Frobenius over a finite field. The permutation action is self-dual. [pcc:unverified]

## Proper supports and old inertia

Use [#7950, sections 2 and 3](https://github.com/isogeny-labs/crypto/blob/711dd63d1876ed7369e5df58c75fd753626cd335/research/quartic_inertia_20261212/WEIGHTS.md). The uniform bound of 28 primes there may be replaced by 30 throughout. All monodromy order factors are still prime to $p$, since each individual prime power factor $q^9$ and each $q^{2i}-1$ for $i\le3$ is smaller than $p$. Products affect only fixed constants. On each proper closed intersection the restriction of $L$ is the ordinary extension of the old inertia invariants and has cohomology pure of the cohomological degree. The local model is the finite pushforward from the normalization, a disjoint union locally of tame diagonal quotients of root charts. This gives rational smoothness, comparison of proper dimensions to the complex model and the iterated invariant description at crossings. One may extend the ground field to split labels of the strata without changing weights. Comparison is used for dimensions, never to infer Frobenius weights from a complex dimension.

The Leray terms $R^b j_*V$ for $b=1,2$ are sums over $b$-fold intersections of these restrictions twisted by $(-b)$ via the Kummer generators. In degree two only $H^1$ on individual divisors with twist $(-1)$ can contribute weight three. In degree three the term of lowest weight is bounded by $H^3(Y,L)$. Indeed the same exterior-generator calculation for $b=3$ gives weight six in total degree three, and $b=1,2$ give four and five. No degeneration is needed.

A nonzero transvection on a symplectic subblock fixes $n_5(q)$ of the $n_6(q)$ lines, $n_i(q)=(q^i-1)/(q-1)$. Its orbit count on $e$ ordered copies is
$$
 n_5(q)^e+\frac{n_6(q)^e-n_5(q)^e}{q}\ll n_6(q)^e/q.
$$
One integral transvection to a fixed power two or four supplies independent cyclic subgroups by Chinese remaindering. Hence its invariants cost $O(d/M)$, with the same conclusion on submodules. On any stratum having an even split the meridian is a squared transvection up to global sign, so the old invariant rank has this bound. All cohomology costs on these strata or their closures are $O(d/M)$ by a fixed finite cellular model, duality on smooth open strata and filtration. These are the separating and nonseparating motions described in [#7953](https://github.com/isogeny-labs/crypto/blob/e43341e71aec564b72ae77dd3e2da22efe3b4478/research/quartic_middle_20261212/FIBERS.md).

Every odd divisor is $\mathbf P^1\times\overline M_{0,6}$, with open $M_{0,4}\times M_{0,6}$. Capping at the ramified seam gives orthogonal blocks of ranks two and four. The seam acts by sign on one block up to global sign. On its invariants both block signs act trivially, as the global sign fixes all labels. Thus independent marked monodromies act without a framing ambiguity. Split over the complex numbers into external products of finite modules for the two commuting images. Extension over the full product is the external product of ordinary extensions, by the simultaneous invariant stalks. Each factor costs at most a constant times its rank in each degree by the same fixed stratifications.

Degree zero in either block gives block invariants. Their dimension on the full module is $O(d/M)$ by a pure twist on two adjacent branch points within that block. This also applies to dual invariants and degree two on the first proper factor, by duality for finite extensions or by top compactly supported cohomology on the punctured curve. Thus Künneth proves the required $H^1$ bound on all odd divisors.

For $H^3(Y,L)$ restrict to the union of **whole** odd divisors. Its complement consists of $X$ and strata containing only even edges. The affine fivefold $X$ has $H_c^3(X,V)=0$ by affine vanishing and duality. The other strata cost $O(d/M)$ (also, any affine stratum of dimension greater than three gives zero). Localization therefore leaves the weight-three part on the closed union. Add divisors successively. The kernel in degree three from each proper overlap comes from degree two there, of weights at most two by properness and the weight-zero stalks. It suffices to sum the weight-three dimensions on individual divisors. The sole remaining Künneth case is
$$
 H^1(\mathbf P^1,L_1)\otimes H^2(\overline M_{0,6},L_2).
$$
Charge the first dimension by a constant times the rank. Summing over the decomposition therefore asks for the second cohomology on the second factor with the whole module of seam invariants, denoted $V_2$. No separate full-rank charge for a product of three four-point spaces is needed.

## Filling the genus-two separating locus

First restrict this degree two to $M_{0,6}$. The kernel is $O(d/M)$. To see this, use the proper rationally smooth threefold normalization in the permutation cover for $V_2$. Degree two with support over the boundary is dual by support duality to degree four on its inverse image, whose dimension counts irreducible surface components. Finite maps introduce none over deeper intersections. Over each generic even divisor their count is bounded by the transvection orbit count. Over a $3+3$ split the generic cover has at most as many components as orbits of the inertia and the two elliptic motions together. In particular the pure transvection from one of the triples gives the same bound. This argument also bounds direct summands.

Over $\mathbf C$ use the orbifold $\mathcal A=[\Gamma(2)\backslash\mathcal H_2]$. Its indecomposable open has coarse space $M_{0,6}$ by genus-two Torelli. Indeed every indecomposable polarized abelian surface is a Jacobian, and a symplectic level-two marking labels the six odd theta characteristics, equivalently the six Weierstrass points, by the faithful $\mathrm{Sp}_4(\mathbf F_2)\simeq S_6$ action. The ordered line configuration has no automorphisms, leaving just the hyperelliptic sign upstairs. Thus the module $V_2=\mathbf C[\Omega]^{\{\pm1\text{ on the four-space}\}}$ extends as a local system on the orbifold, and its cohomology on this open agrees with that on the coarse space by finite stabilizer averaging. This identification uses the same symplectic homology marking, so it applies to the given finite monodromy, including labels with nonzero components in both blocks.

The omitted locus is the compact-type filling at $3+3$. Its points are products of two elliptic curves, obtained by gluing at the origins with three other branch labels on each side. Uniqueness of the polarized splitting follows also because an elliptic subvariety of polarization degree one projects with degrees summing to one. Thus the product loci upstairs are disjoint smooth divisors, with finite stabilizer actions allowed on the quotient. There are finitely many components modulo level two by integral symplectic basis change. On each, up to finite index the group is a product of level-two elliptic groups. Use restriction and transfer to level four on each factor. This also handles any finite permutations of factors. In particular one must allow the independent signs along the divisor, even though the common sign acts trivially. Working on the orbifold retains exactly this ramification, with coarse direct image taking invariants.

Gysin bounds the degree-two open cohomology by degree two on $\mathcal A$ plus degree one on the omitted divisors. The latter is $O(d/M)$ by the product decomposition, since one elliptic factor contributes degree zero and contains a fourth power transvection. Finally restriction to the torsion-free $\Gamma(4)$ is injective over characteristic zero, and the central invariant module is a direct summand of $\mathbf C[\Omega]$ there. The remaining problem is exactly to bound
$$
 \dim H^2(\Gamma(4),\mathbf C[\Omega]).
$$

## Ordinary versus square-integrable cohomology

By the covering-space description this is ordinary degree two on the finite, possibly disconnected cover in [RETURNS.md](RETURNS.md). Use the Borel–Serre compactification of the **fixed** base with the permutation coefficients. The boundary has total cohomology $O(d/M)$. Here are details to include all cusps.

* Filter the boundary by its finitely many open parabolic faces. Each fibers over a locally symmetric Levi quotient of finite topological type with compact nilmanifold fiber from the integral unipotent radical. This is the Borel–Serre face description, with split center removed. Passing to a fixed torsion-free finite index on a Levi if needed costs a fixed factor by transfer.
* In the cover the fiber is a disjoint union indexed by orbits of the radical lattice on the labels. In dimension four every rational proper parabolic stabilizes a line, plane or full isotropic flag and the radical contains a fourth power transvection along a primitive vector there, by integral conjugation. The number of orbits is $O(d/M)$. Each connected fiber has bounded total Betti number by Nomizu's theorem for lattices in the same simply connected nilpotent group. The higher direct images hence have this rank bound, regardless of Levi monodromy.
* Compactly supported cohomology on the fixed Levi spaces costs a constant times rank. The fiber spectral sequence and the finite face filtration give the assertion, including corners.

The exact sequence for the compactification now leaves only the image of $H_c^2$ in ordinary $H^2$. Its dimension is bounded by the square-integrable harmonic dimension. In fact a closed compactly supported representative orthogonal to all such forms is in the $L^2$ closure of exact forms by the complete-manifold Hodge decomposition. Pairing with any closed compactly supported complementary form gives zero by integration by parts and continuity. Ordinary duality with compact supports kills its ordinary class. This argument requires neither surjectivity from harmonic forms nor equality of ordinary and intersection cohomology. Apply [RETURNS.md](RETURNS.md) to finish (1). ∎
