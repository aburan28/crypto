# Reviewing the inherited argument and extending the prime range

This proof uses [#7915 at 18f1c468](https://github.com/isogeny-labs/crypto/tree/18f1c4689577b8f14f7444e423b5d032502a44c3/research/quartic_density_20261212). I found no step requiring a new hypothesis for its stated exponent. Two estimates there need strengthening for the present result. The trace-slice rounding term was $O(p^2)$, and the geometric argument kept **every** prime in a short range whose exponent depended on an unspecified jet order. We [improve the rounding](BOUNDARY.md) and below allow a bounded number of excluded primes. The distinction between a normal-order estimate and an arbitrary-order estimate also matters. [pcc:unverified]

## 1. Polarized classes in the specified order

Use the [prior mass proof](https://github.com/isogeny-labs/crypto/blob/18f1c4689577b8f14f7444e423b5d032502a44c3/research/quartic_density_20261212/MASS.md). Here are the dependencies and checks of its delicate points. Let $K=\mathbf Q(\pi)$, $k=\mathbf Q(w)$ with $w=\pi+p/\pi$, $B=\mathbf Z[w]$ and $R=B+B\pi$. Let $h$ be the real cubic. The ordinary simple hypothesis gives $[K:\mathbf Q]=6$ by Honda–Tate with exponent one. Absolute simplicity implies the same for every $\pi^n$, so an endomorphism defined over a finite extension already commutes with $\pi$. This identifies the geometric endomorphism ring with the multiplier ring of the ordinary Deligne module. In particular an invertible $R$-ideal gives exactly $R$.

**Starting polarization.** Mere existence somewhere in the isogeny class would be insufficient. The trace dual is $\delta^{-1}R$ for $\delta=h'(w)(\pi-\bar\pi)$ by the two monogenic relative bases. For each CM type from the ordinary correspondence choose a global sign so that the signs required of $v\in k$ for $\pm1/(\delta v)$ to be positive in that type have even negative parity. This uses the odd real degree. At the finite part of a ray modulus containing the quadratic conductor and multiples of the two order conductors impose $v\equiv1$. Weak approximation realizes these local data for a preliminary generator. Global reciprocity gives trivial Artin image in $K/k$ of its principal ideal, since the real contributions multiply to one. A prime in the same ray class away from the modulus is therefore split and has an integral generator $v$ with the same signature and congruence. Contraction of either prime above it gives an invertible $A$ with $A\bar A=vR$, since all bad localizations see units. This supplies the principal trace polarization using the Deligne–Howe criterion. No global principality of an arbitrary member is being assumed.

**Norm map and units.** A local generator $x$ of an invertible ideal has $x\bar x$ in the real algebra. Changing by a local $R$-unit changes this by a $B$-unit since $R_\ell\cap k_\ell=B_\ell$. Thus the product ideal descends to $B$ and we obtain a map to its narrow Picard group. The kernel acting on $A$ gives distinct polarized vertices, so
$$
 L\ge \frac{h(R)}{h^+(B)}\ge\frac{h(R)}{8h(B)}.
$$
No surjectivity is needed. For any order $S$ in a field $E$ of degree at most six, comparison of local unit volumes gives
$$
 h(S)=h(\mathcal O_E)\frac{[\mathcal O_E:S]}{[\mathcal O_E^\times:S^\times]}
 \prod_{\ell\mid[\mathcal O_E:S]}c_\ell,\quad
 (1-1/\ell)^6\le c_\ell\le(1-1/\ell)^{-6}.
$$
This follows from the exact sequence of units and invertible classes modulo the conductor. Equivalently use local generators of ideals whose extension to the maximal order is trivial. The local unit proportions are products of $1-\ell^{-f}$ over the residue fields of the semisimple quotient. The total correction and its inverse cost arbitrarily small index powers. The potentially large real unit index cancels in the needed direction since
$$
 [\mathcal O_K^\times:R^\times]\le
 [\mathcal O_K^\times:\mathcal O_k^\times]\,[\mathcal O_k^\times:B^\times].
$$
The first factor is bounded via $u/\bar u$, a root of unity of bounded degree. The same bound controls the regulator ratio of the maximal orders, accounting for the factor two in complex logarithms.

**Analytic input.** Apply bounded-degree Brauer–Siegel in its arbitrary-field form to the two maximal orders, with ineffective lower constants allowed. Normality of either field is not required. One justification of this version uses the fixed-degree exceptional-zero descent of Stark (*Some effective cases of the Brauer–Siegel theorem*, Invent. Math. 23, 1974) and Siegel for imaginary or real quadratic characters, as in the residue estimates of the cited mass proof. The discriminants of the two orders are $O(p^9)$ and $O(p^3)$, hence both the field discriminants and the indices are polynomially bounded. Combining the estimates gives for every fixed $\kappa>0$
$$
 L\gg_\kappa p^{-\kappa}
 \frac{[\mathcal O_K:R]}{[\mathcal O_k:B]}
 \sqrt{\frac{|\operatorname{disc}K|}{\operatorname{disc}k}}
 =p^{-\kappa}\sqrt D\quad\text{up to a constant},
$$
where $D=|\operatorname{disc}R|/\operatorname{disc}B$. The free quadratic basis and evaluation of $h$ at both endpoints give exactly the formula in [the boundary proof](BOUNDARY.md).

## 2. Uniform incidence with bounded prime deletions

The [prior geometric proof](https://github.com/isogeny-labs/crypto/blob/18f1c4689577b8f14f7444e423b5d032502a44c3/research/quartic_density_20261212/GEOMETRY.md) yields the following strengthened range.

**Lemma.** For all large $p$ there is a set of $O(1)$ excluded primes such that for every other $\ell\equiv1\bmod4$ up to $p^{1/100}$, at most $O(\ell^6 p^4)$ ground-field hyperelliptic curve classes in genus three have a geometric polarized neighbor on the hyperelliptic locus under a multiplier-$\ell^2$ isogeny with elementary divisors $(1,\ell,\ell,\ell,\ell,\ell^2)$.

**1. Restriction and monodromy.** In the moduli stack $\mathcal A_3$, let $Z$ be the reduced closure of the smooth hyperelliptic Jacobians. On the finite étale correspondence $s,t$ of this type, both projections are finite étale by prime-to-characteristic torsion, isotropic descent and duality. A kernel is specified by a primitive vector $x$ modulo $\ell^2$ and all $\ell y$ orthogonal to $x$ modulo $\ell$. The killed-by-$\ell$ part must have dimension five and thus fills that hyperplane. There are $\ell^6-\ell^5$ primitive choices in the same kernel, giving degree $(\ell^{12}-\ell^6)/(\ell^6-\ell^5)$. The symplectic action is transitive, and the Achter–Pries theorem supplies the full geometric group modulo $\ell^2$ on the smooth hyperelliptic family, not just on the ambient Siegel space. The resulting connected cover of a smooth irreducible stack is irreducible. Its image is dense in $s^{-1}Z$ by openness of étale maps, so the latter is irreducible too.

**2. Tangents.** Suppose the entire source restriction maps into $Z$. Since it is reduced, the map factors through $Z$, including on formal arcs. At $E^3$ for the fixed elliptic curve $E:y^2=x^3-x$, the product locus gives all diagonal arc derivatives. Products lie in $Z$ by smoothing compact-type chains glued at involution-fixed points, two distinct such points on the middle elliptic component. Each node has invariant smoothing parameter, since both branches transform by minus one. On a fine level chart in characteristic zero choose a local equation vanishing on $Z$ with nonzero leading jet of finite order $m$. The chart is smooth, the hyperelliptic image has dimension five in dimension six, and the product can be lifted with a fixed level structure over a number field. Spreading the point, chart and this one equation to large characteristic preserves its first nonzero jet and vanishing on the smooth family by constructibility, hence on the closure. It suffices to use that fixed chart for arc derivatives at the product, with level transported back via the specified identification after each composite.

For $\ell=u^2+v^2$ use $u>v>0$ and the rational rotation on a coordinate pair with first column
$$
 (a,b)/\ell=((u^2-v^2)/\ell,2uv/\ell).
$$
The integral numerator has Smith factors $1,\ell^2$ since $(a,b)=1$. Factoring the rational matrix as $L\operatorname{diag}(\ell^{-1},\ell)R_0$ with unimodular ends and separating the two diagonal entries gives two single-coordinate modifications, each extended by its contragredient on the other Tate half. After multiplying by $\ell$ each has the required elementary divisors. The intermediate self-dual lattice gives the isotropic quotient. Only the **composite** must come from the displayed rational self-map. Its integral multiple by $\ell^2$ has the same kernel as the composite and the same pullback polarization, so their targets are polarized-isomorphic. This uses the rational Tate space modulo the lattice to identify the $\ell$-primary kernel. At other primes both integral maps have invertible degree there.

The Kodaira–Spencer identification of the tangent with symmetric matrices gives congruence by that orthogonal rotation. Indeed the normalized isogenies identify the symplectic de Rham spaces, and tangent vectors are symmetric maps out of the Hodge Lagrangian. Thus all products of the three coordinate-plane rotations applied to arbitrary diagonal directions are again arc derivatives in $Z$. The leading equation vanishes on them. If the rotation order exceeds $4m$, varying each of the three powers gives Laurent interpolation in three independent torus parameters, with exponents between $-2m$ and $2m$ per parameter. Congruence by this product of tori on diagonal matrices is dominant, since at the identity and diagonal $(0,1,2)$ the three skew directions give the three off-diagonal entries with nonzero difference factors and the remaining derivatives give the diagonal. This contradicts nonzero leading jet.

**3. New range argument.** Work in the rotation torus over $\overline{\mathbf F}_p$, identified with $\mathbf G_m$ in odd characteristic. There are at most $\sum_{j\le4m}j$ elements of order at most $4m$. Distinct primes up to $p^{1/100}$ give distinct rotations there. Equality modulo $p$ would make both cross differences of numerator coordinates multiples of $p$ of magnitude at most $2p^{2/100}<p$. They would vanish over the integers. But each first column has reduced common denominator exactly its prime. Hence only a bounded number of primes must be deleted. This argument needs no explicit upper bound on $m$. It avoids choosing a numerical cutoff exponent from an unknown local equation.

**4. Degree and descent.** The remaining uniformity in the prior proof comes from fixed data. On a projective Satake model a fixed positive power of the Hodge line is very ample. Spread out the characteristic-zero compactification, fixed level cover, finite quotient and line bundle identification away from finitely many primes. The boundary has codimension at least two and normality of the geometric fibers persists after shrinking. The finite group quotient commutes with base change away from its order. Thus sections of the appropriate Hodge power on the stack descend and extend across the boundary. This uses Baily–Borel or the minimal compactification of Faltings–Chai (*Degeneration of Abelian Varieties*, Ch. V).

Fixed projective equations cut out $Z$ on the interior uniformly. The characteristic-zero interior closure consists of hyperelliptic Jacobians and products by stable reduction and the toric rank formula for a stable curve. The constructible union of those two images specializes with that equality after removing finitely many primes. Products remain in the closure by the compact-type smoothing argument, including a genus-two component joined to an elliptic one. In particular the reduced zero sets give the right $Z$ in the large characteristics under consideration.

Since the restriction is irreducible and not preserved, one fixed-degree equation is nonzero at the generic target over $Z$. Pull it to the correspondence, identify the Hodge lines by the universal prime-to-characteristic isogeny, and take the norm along $s$ **on the ambient space**. The norm is nonzero generically on $Z$ and vanishes on the incidence sources. Its degree in the fixed embedding is $O(\ell^6)$ by the degree of $s$. The uniform passage from sections to polynomials uses relative Serre vanishing on the fixed family of projective ideals, after increasing the initial common degree if necessary. No varying Hecke equation is specialized from characteristic zero.

Composing with the fixed rational presentation of the binary octic Jacobian map on a dense open gives a nonzero polynomial of degree $O(\ell^6)$ in nine affine coefficients. The omitted set is contained in a fixed hypersurface. The polynomial zero bound gives $O(\ell^6p^8)$ rational forms, even if the equation has coefficients in an extension. Divide by $\gg p^4$ representatives per branch orbit, including scalar multiples. The stabilizer acts faithfully on eight points and there are at most two twists. This proves the lemma. ∎

## 3. What does and does not change

The earlier argument with a smaller unspecified positive cutoff, its full coefficient box, and its coarser rounding term still proves the stated $O_\epsilon(p^{2+\epsilon})$. No numerical value of $m$ or effective Brauer–Siegel constant is inferred. The present proof changes the estimates and adds the [family argument](PENCILS.md). It does not require a correction to the earlier exponent.
