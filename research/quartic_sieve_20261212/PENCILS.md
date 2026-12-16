# Exceptional hyperelliptic curves in the interior argument

Fix $\theta=1/100$ and put $Y=p^\theta$. Use the primes $\ell\equiv1\bmod4$ in $[Y/2,Y]$ after deleting any bounded number depending on the field. For all sufficiently large primes $p$, the number of ground-field genus-three hyperelliptic curve classes with **no** fully split regular Frobenius on the indicated torsion groups is
$$
 O(p^{5-\theta}\log p).
$$
Fully split regular means that all six eigenvalues are distinct and in $\mathbf F_\ell^\times$. This guarantees a simple non-self-conjugate root because the alternating form pairs the eigenvalues by $x\mapsto p/x$ and every self-paired eigenspace would have even dimension. The condition is invariant under the central sign. [pcc:unverified]

## 1. Good pencils

Work with the monic family $y^2=f(x)+t$ with
$$
 f(x)=x^8+u_7x^7+\cdots+u_1x .
$$
Call $u$ good if $f'$ has seven distinct roots with distinct critical values. Equivalently the resultant in $x$ of $f+t$ and $f'$ as a degree-seven polynomial in $t$ is squarefree. For $p>7$ this defines a nonempty open $U$ of affine seven-space, as $x^8+x$ shows. Its complement has $O(p^6)$ rational points by the polynomial zero bound with absolute degree. For $u\in U$ the parameter line omits seven finite punctures and infinity. Globally these punctures are a finite étale divisor in $\mathbf P^1_U$.

### Geometric monodromy on each pencil

For one or two distinct auxiliary primes in the interval, write
$$
 G=\prod_\ell \mathrm{Sp}_6(\mathbf F_\ell).
$$
The geometric monodromy on the joint torsion over **each** good geometric pencil is $G$. Here are details of the descent from the full family, since a global monodromy assertion by itself would not justify averaging over individual lines.

* For the full hyperelliptic curve stack in odd characteristic the geometric image on each odd prime torsion away from the characteristic is the full symplectic group by Achter–Pries, *The integral monodromy of hyperelliptic and trielliptic curves*, Math. Ann. **338** (2007), 187–206. The squarefree binary octic family has this same image. Indeed giving a cover amounts to choosing a genus-zero quotient with a line bundle of degree four and a section of its square with simple zero divisor. Étale locally these data are a projective line with $\mathcal O(4)$ and a binary octic. Its change-of-frame group is connected (an extension of $\mathrm{PGL}_2$ by scalar bundle automorphisms). Thus the binary octic atlas induces a surjection on geometric fundamental groups, as is also seen by pulling back connected finite étale covers along this smooth atlas with connected fibers.
* Restricting to a dense open of the smooth parameter scheme preserves the geometric image, since a connected finite étale cover there before restriction is normal and irreducible. On the open of nonzero leading coefficient the family is the monic family twisted by the scalar parameter. The extra scalar contributes only a central sign on torsion, so the monic geometric image together with this sign is the full group. The monic image itself is full because $\mathrm{Sp}_6(\mathbf F_\ell)$ is perfect for $\ell\ge5$. Again restrict to the good coefficient open with the seven critical parameters deleted. Write $G_0\subseteq G$ for this total geometric image. At this stage only surjectivity of each projection is needed.
* For clarity, work over an algebraic closure of the ground field. The connected Galois cover with group $G_0$ compactifies by normalization over $\mathbf P^1_U$. It has order prime to $p$, since $|G_0|\le Y^{42}<p$. This normalization is smooth and proper over $U$. Locally along a puncture, after strict henselization and splitting the étale divisor, tame Abhyankar's lemma and purity give a disjoint union of Kummer charts in a relative parameter. In detail, adjoining a root of the parameter of order $|G_0|$ kills codimension-one ramification. The resulting base is regular, so purity gives an étale cover, split over the strictly henselian local base. Descending by subgroups of the cyclic Kummer group replaces the root by a power of it. The resulting local relative parameter is smooth. There are no crossing boundary components.
* The connected components of the geometric fibers of a smooth proper morphism form a finite étale cover here (Stein factorization). It is connected since the total normalization is connected. The action of $\pi_1(U)$ on one fiber's components is therefore transitive and commutes with the deck group $G_0$. Removing the finitely many points over the punctures does not disconnect those smooth curve components. The deck group is also transitive on them, by transitivity on a fiber over a nonbranch point. All component stabilizers inside $G_0$ are equal by the commuting transitive action. Their common value is a normal subgroup, equal up to basepoint to the image of the pencil fundamental group. Equivalently, its cosets label the connected components of the restricted torsor.
* At any finite critical value the curve has a single ordinary node with connected normalization. The double root is simple as a collision since $f''$ there is nonzero. The local parameter $t-t_0$ smooths the node to order one. The étale Picard–Lefschetz formula gives a symplectic transvection on each auxiliary torsion group for a generator of tame inertia. Here the vanishing cycle is primitive because the node is nonseparating and the smoothing thickness is one. Equivalently the dual graph has a single loop of length one and the monodromy pairing on its integral cycle lattice is $(1)$. See SGA 7, the Picard–Lefschetz formula for ordinary quadratic singularities and the semistable Jacobian monodromy pairing. Each transvection has exact order $\ell$. For two primes, powering this inertia element isolates a nontrivial transvection in either factor alone.
* By normality and projection surjectivity, the pencil subgroup contains all conjugates of each isolated transvection by its full symplectic factor. Powers give all parameters in the prime field and symplectic changes of basis carry a nonzero direction to every other. Symplectic transvections generate the symplectic group by symplectic elimination. This proves the assertion, including the joint case, without any disjointness hypothesis on the arithmetic fields.

## 2. A uniform finite-field estimate

The arithmetic Frobenius coset on the chosen torsion is the full product of the multiplier-$p$ cosets of the symplectic similitude groups. This follows from geometric surjectivity and the Weil pairing. One can use the convention with inverse Frobenius throughout, inverting the eigenvalues and multiplier, without changing the statistic.

For any conjugation-stable subset $C$ of this coset, on a good rational pencil the count of smooth rational parameters in $C$ is
$$
 p\,|C|/|G|+O(|G|\sqrt p)
$$
uniformly in $u$ and the primes. We give the dependence explicitly. Take the geometrically connected cover of symplectic frames over the geometric punctured line, fixing the roots of unity for the pairings. For each $g$ in the coset, Frobenius on frames followed by right multiplication by $g^{-1}$ preserves the pairing choices and gives a descent of this cover. The descent is effective since the data and the finite-order correction trivialize over a finite extension. The descended compact curve is geometrically connected of degree $|G|$ over the line, tamely ramified at most at the eight punctures. Riemann–Hurwitz gives genus at most $1+3|G|$. Hasse–Weil and deleting at most $8|G|$ points give $p+O(|G|\sqrt p)$ rational frames for each twist. At a rational parameter the frame choices have total multiplicity $|G|$ in the sum over $g\in C$ if its Frobenius lies in $C$, zero otherwise. Divide by $|G|$. This works even if one specifies stability only under conjugation by $G$.

For one prime let $m=(\ell-1-\#\{x:x^2=p\bmod\ell\})/2$. The exact fully split regular proportion is
$$
 \mu_\ell=\binom m3/(\ell-1)^3 .
$$
Indeed choose three different reciprocal pairs from the $m$ possibilities. Symplectic eigenbases show there is one symplectic conjugacy class for each such choice, with centralizer the split torus of order $(\ell-1)^3$. Conversely these diagonal elements are all allowed. The proportion tends to $1/48$ uniformly in $p\bmod\ell$ and is bounded below by an absolute positive constant once $\ell$ is large. The product coset gives exactly $\mu_\ell\mu_r$ for a pair of distinct primes. No statistical independence of the actual samples is assumed.

Let $M\asymp Y/\log Y$ be the number of primes retained, and $X_\ell(t)$ the fully split indicator. By expanding the square and using the one- and two-prime estimates with $|\mathrm{Sp}_6(\mathbf F_\ell)|<\ell^{21}$,
$$
 \sum_{t\ \mathrm{smooth}}\left(\sum_\ell (X_\ell(t)-\mu_\ell)\right)^2
 \ll pM+ M^2Y^{42}\sqrt p.
$$
A miss at all primes costs $\gg M^2$. Thus the number of misses on the pencil is
$$
 O(p/M+Y^{42}\sqrt p)=O(p^{1-\theta}\log p).
$$
Here $42\theta+1/2=0.92<1-\theta$. The same argument applies to every good rational coefficient vector with the same prime list, even when the bounded deletion set depends on $p$.

## 3. Passage to curve classes

Sum over at most $p^7$ good vectors and use the trivial $O(p^7)$ total contribution from bad vectors. There are $O(p^{8-\theta}\log p)$ exceptional smooth monic octics. For any rational branch set of size eight, at most $8/(p+1)$ of the rational projectivities put a branch at infinity. Its stabilizer injects into the permutation group of the eight points. Consequently for large $p$ there are $\gg p^3$ distinct rational images with infinity unbranched, each giving a unique monic octic. The degree-two covers above that set have at most two constant square classes. A change of coordinates may introduce a twist, but multiplying all six eigenvalues by minus one leaves full regular splitting unchanged. This proves the claimed curve-class bound. ∎

The [finite pencil arithmetic](pencils.txt) tests the critical-value criterion and splitting statistic, including small primes where the proportion may be zero. It does not test uniformity of the cohomological inputs.
