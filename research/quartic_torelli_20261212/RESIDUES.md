# First cohomology detected by odd clusters

Let $X=M_{0,8}$ be the scheme of eight ordered distinct points on a projective line up to projective equivalence. Use the genus-three double cover branched there. Fix three labels at $0,1,\infty$ to obtain a family. Other choices differ, locally for the étale topology, by an isomorphism unique up to the covering involution over the prescribed map of projective lines.

Consider tensor products $\mathcal V$ of the following systems and their duals.

* Finite representations on odd torsion as in [the comparison note](COMPARISON.md), trivial on the simultaneous central sign.
* Algebraic symplectic similitude representations on the five-adic first cohomology of the double cover, trivial on the central sign. For an irreducible of highest symplectic weight $\lambda$ we take the extension with scalar character $z^{|\lambda|}$ and $|\lambda|$ even. This system has weight $|\lambda|$ by its realization in the corresponding tensor power.

We take a pure tensor system of weight $w$ before normalization. These systems and the transition isomorphisms are independent of the choice of a square root in a change of binary form, since the involution acts trivially on the system. Assume the prime restrictions of [COMPARISON.md](COMPARISON.md). We prove that
$$
 H^1(X_{\overline{\mathbf F}_p},\mathcal V)
 \quad\text{is pure of weight }w+2 .
$$
This includes the zero space. For finite coefficients of weight zero in characteristic-zero coefficient fields, it rules out the weight-one contribution. The argument also treats the algebraic angular systems. [pcc:unverified]

## 1. A finite family of test maps

Label the first seven points in the affine line and the eighth at infinity. For each subset $I$ of the first seven of size $r=3,5,7$, use the ordered branch positions
$$
 z_i=2^i s^2\ (i\in I),\qquad z_j=3^j\ (j\notin I,\ j\le7),\qquad z_8=\infty .
$$
Let $C_I$ be the parameter line with zero, infinity and all collisions removed. Write $C_I^+$ for the same curve with zero restored. The excluded nonzero squares $3^j/2^i$ are distinct in characteristic zero, and these formulas give good relative pairs away from finitely many fixed primes. The map $f_I:C_I\to X$ is obtained by forgetting the affine frame. The pulled-back coefficient system extends as a lisse sheaf $\mathcal V_I^+$ over $C_I^+$ and its value at zero is pure of weight $w$.

Here are the degeneration details. In the seven-point model take the equation
$$
 y^2=\prod_{i\in I}(x-2^i s^2)\prod_{j\notin I,\ j\le7}(x-3^j).
$$
For $r=7$ rescale $x=s^2 u$, $y=s^7 v$ to a constant smooth curve. For $r=3,5$ the stable marked rational base has two components and a node of thickness two, obtained by separating the cluster with $u=x/s^2$. The inner chart uses $v=y/s^r$, giving on the special fiber
$$
 v^2=\prod_{i\in I}(u-2^i)\prod_{j\notin I,\ j\le7}(-3^j).
$$
On the outer component divide $y$ by $x^{(r-1)/2}$, giving at zero the cover branched at $x=0$, the remaining finite points and infinity. At the node the base chart has $x b=s^2$ with $b=1/u$. The square of the outer coordinate is $x$ times the unit $\prod_i(1-2^i b)\prod_j(x-3^j)$, with the two products over their respective index sets. After adjoining a square root of the unit étale locally the normalized chart is $x=h^2,\ b=k^2,\ hk=s$. This is normal and finite with the prescribed function field. Thus the double cover has a separating node with smooth components of genera $(r-1)/2$ and $(7-r)/2$. The same charts work in the relative model away from the fixed exclusions. The connected relative Picard is an abelian scheme since this is a compact-type degeneration. Its special fiber is the product of the component Jacobians. Torsion and first cohomology extend, with purity by the Weil theorem. This proves the assertions including compatibility with the mixed-characteristic lifts.

Consider the restriction followed by quotient
$$
 H^1(X,\mathcal V)\longrightarrow
 \bigoplus_I H^1(C_I,f_I^*\mathcal V)/
             \operatorname{im}H^1(C_I^+,\mathcal V_I^+).
 \tag{1}
$$
All groups here are geometric. By localization and purity for the smooth point zero, each quotient injects into $(\mathcal V_I^+)_0(-1)$, pure of weight $w+2$ over the finite field. To prove the lemma it suffices to show (1) injective. By [functorial comparison](COMPARISON.md), its kernel dimension is the same as for the corresponding complex local systems after scalar extension. The argument compares maps of cohomology spaces and uses no comparison of Frobenius with a complex monodromy operator.

## 2. The exact braid group and the loops

Over $\mathbf C$ write $Y$ for the ordered configuration of seven points in the affine line. The projection to $X$ has a section and $Y\simeq X\times\mathbf C\times\mathbf C^\times$ by normalizing the first two points and retaining their translation and scale. Thus pullback on $H^1$ is injective. Its fundamental group is the pure disk braid group $PB_7$. The extra full turn of scale is the central full twist. It acts as $-1$ on ordinary homology and trivially on our coefficients. Keeping the affine frame here avoids importing generators from a surface with the wrong markings.

Under the seven-root monic equation, integral homology monodromy is the symplectic representation of the braid group at Burau parameter $-1$. Indeed take a disk containing the points, with the outside branch at infinity. The double cover of the disk has one boundary component and genus three. Capping that boundary preserves first homology. The lifts of adjacent half twists fixing the outside are Dehn twists in the chain of lifts of the adjacent intervals. The monic family makes the same choice of lift, as the square root at a point sufficiently far outside the moving roots has zero winding. The chain intersection matrix is unimodular and the six transvections give the symplectic summand of Burau at $-1$ (equivalently use the lifting description in the source below). Passing to dual homology uses the polarization. The finite systems are formed from the reductions of this same integral representation.

We use [Brendle, Margalit and Putman, arXiv 1211.4018v4](https://arxiv.org/pdf/1211.4018), Theorem C and **Proposition 2.1**, with $2g+1=7$. Together with the A'Campo image statement recorded there this gives
$$
 PB_7/\langle T_c^2 : c\text{ surrounds an odd number of points}\rangle
 \simeq\mathrm{Sp}_6(\mathbf Z)[2].
$$
Here $[2]$ is the principal level-two subgroup. Single-point peripheral twists are trivial. Include the boundary twist squared, which deals with all seven points. We use precisely this disk formulation.

A small complex loop around $s=0$ in $C_I$, before forgetting the affine frame, rotates exactly the cluster twice and represents $T_c^2$ up to conjugation and orientation. Every curve surrounding the same subset is carried to this curve by a pure mapping class: identify the two disks inside and their punctured complements respecting labels and the outside boundary, then glue. The full twist square for seven is covered as well. The projection of that test to $X$ is constant, consistent with descent from $X$.

## 3. Cocycle descent

An element in the kernel of (1) pulls back on $Y$ to a group one-cocycle $z$ with values in the representation space $V$, modulo coboundaries. The degree-one identification requires only a connected space with simply connected universal cover. On each test curve the class extends across zero. Its value on the small loop is therefore zero: the action on that loop is the identity, so coboundaries there vanish too. If $h$ acts trivially and $z(h)=0$, the cocycle identity gives $z(ghg^{-1})=0$ for every $g$. Thus $z$ vanishes on all the indicated squares and on the generated kernel. Since the coefficients factor through the integral symplectic image, the cocycle descends to $\Gamma=\mathrm{Sp}_6(\mathbf Z)[2]$.

For only finite representations, pass to the finite-index kernel of the action. Its first cohomology with trivial characteristic-zero coefficients vanishes by property T for higher-rank lattices. Restriction is injective by transfer. This proves the finite version.

For the angular extension, take the finite-index kernel of the **finite factors** in $\Gamma$. The remaining coefficients restrict to copies of rational algebraic symplectic representations after extension of scalars. The degree-one vanishing for nontrivial irreducibles is the higher-rank lattice vanishing theorem of Raghunathan, also in the symplectic cohomology formulation in [Hain, *Infinitesimal presentations of the Torelli groups*, Theorem 3.2](https://arxiv.org/pdf/alg-geom/9512001). The genus is three and the cohomological degree is one. Trivial summands again use property T. These assertions over characteristic-zero coefficient extensions follow by scalar extension of the linear cocycle equations on a finite generating set. Complete reducibility and transfer now give $H^1(\Gamma,V)=0$. The original class is zero by the section of $Y\to X$. This proves injectivity and the stated purity. ∎
