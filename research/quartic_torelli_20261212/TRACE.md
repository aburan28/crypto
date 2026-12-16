# A full-family trace error of order rank times the fourth power

Take $X=M_{0,8}$, of dimension five, and let $X_\sigma$ be its twist by any permutation $\sigma$ of the labels. The finite statistics used below are sums of characters of representations on the torsion groups with primes $5<q\le p^{1/22}$. Each representation is trivial on the simultaneous central sign. Let $Z$ be one such character of dimension $d$, evaluated on arithmetic torsion Frobenius, and let $g$ be the normalized compact Frobenius class of the genus-three double cover. Let $\chi_\lambda$ be a symplectic character of even central parity. Write $\nu(Z)$ for its **finite** counterpart's average, that is, the average of $Z$ on the product of the multiplier-$p$ cosets. Then uniformly in the primes, representations and ordering,
$$
 \sum_{x\in X_\sigma(\mathbf F_p)}\chi_\lambda(g_x) Z(x)
 ={\bf1}_{\lambda=0}\,p^5\nu(Z)
 +O\left(p^4 d\dim V_\lambda\right).
 \tag{1}
$$
Here and below $p$ is sufficiently large. The constant is independent of the number of factors. [pcc:unverified]

## Descent and branch classes

The double cover is determined geometrically by the branch points up to the covering involution. On a change of normalized coordinate the lift of the unique projective change taking the designated labels to their new positions exists étale locally and has two choices. The choices differ by this involution. On the central-even systems the maps therefore agree and satisfy the cocycle condition. This gives the descent through every ordering twist, including points with extra projective symmetries. A rational point of a twist gives a configuration with its Frobenius permutation on a genus-zero form. Indeed the ordered configuration has no automorphisms fixing all labels, so the coordinate descent data are unique. The line splits over the finite field. The geometric double cover descends by choosing the rational binary branch form, with the two constant square classes giving at most two curves. Evaluation of either statistic is unchanged under the sign change.

Conversely every rational branch orbit gives a rational point on at least one twist by choosing an ordering. For any given twist, two rational configurations with the same normalized ordered point are projectively equivalent over the ground field by uniqueness of the projective change and Frobenius compatibility. Thus for nonnegative sign-invariant majorants an upper bound for curve classes is twice the sum over all $8!$ twists. No assertion that all branch points are rational or that every curve has trivial automorphism group is needed.

## Top degree

Use geometric Frobenius in the trace formula. For torsion use the character evaluated after inversion (the contragredient), so its rational point values are the stated arithmetic ones. For $\lambda$ use the algebraic representation on $R^1$ with central character $z^{|\lambda|}$ as in [the residue calculation](RESIDUES.md), and divide traces by $p^{w/2}$ with $w=|\lambda|$. Before normalization the tensor sheaf $\mathcal F$ is pure of weight $w$ and rank $d\dim V_\lambda$.

The dimension of geometric invariants of the dual system is the same as on the complex ordered space by [comparison](COMPARISON.md). Pullback to the seven-point configuration space does not change them since the map on fundamental groups is surjective. There the image on homology is $\Gamma=\mathrm{Sp}_6(\mathbf Z)[2]$. Modulo any finite list of distinct odd primes its image is the full product of symplectic groups. Indeed integral symplectic transvections with even parameters belong to $\Gamma$. By lifting vectors and choosing the parameter by the Chinese remainder theorem we obtain each transvection in one factor alone. These generate the finite symplectic groups. Moreover the kernel of this finite action is Zariski dense in the characteristic-zero symplectic group by the same transvections with parameters divisible by twice the product. The identification of the homology transition also follows from the lift description immediately before Proposition 2.1 in Brendle–Margalit–Putman.

For $\lambda\ne0$ there are consequently no geometric coinvariants. For $\lambda=0$ the geometric invariant space of the finite dual **contains** the invariant subspace of the full product, since the geometric action factors through that product on the chosen model. Equality of dimensions by comparison gives equality of spaces. This suffices even without asserting surjectivity for a specific choice of lift of a projective torsion frame. The averaging projector onto the full-product invariants commutes with arithmetic Frobenius, which normalizes the product. Its trace against Frobenius is the uniform coset average. One can compute using a lift of the rational permutation descent in the chosen geometric frames. Its ambiguity is a central sign, and the multiplier on arithmetic torsion is $p$. After inversion for the contragredient the finite trace is exactly $\nu(Z)$. The trace on geometric coinvariants agrees with that on the invariant summand by the finite averaging projector. Thus $H_c^{10}$ contributes the main term by duality.

## Degree nine and below

The [odd-cluster injection](RESIDUES.md) for $\mathcal F^\vee$ makes $H^1$ pure of weight $2-w$. It was proved over $X$ and applies to $X_\sigma$ since the twist splits over a finite extension, which raises Frobenius eigenvalues to a fixed positive power. By Poincaré duality
$$
 H_c^9(X_{\sigma,\overline{\mathbf F}_p},\mathcal F)
 \simeq H^1(X_{\sigma,\overline{\mathbf F}_p},\mathcal F^\vee)^\vee(-5)
$$
has weight $8+w$. The general upper bound would allow $9+w$. Degrees at most eight already have weights at most $8+w$ by Deligne's *Weil II*, Theorem 3.3.1. Dividing by $p^{w/2}$ bounds each nontop eigenvalue by $p^4$. The [linear Betti bound](COMPARISON.md) and Grothendieck trace formula give (1). ∎

## Angular use

The [angular majorant](https://github.com/isogeny-labs/crypto/blob/866ae9ff51b2e15e4f813047d0feb75b412079fd/research/quartic_angles_20261212/ANGLES.md) is nonnegative, dominates the indicator of $W\le\tau$, has Haar mean $O(\tau^2)$ and character cost $\sum |c_\lambda|\dim V_\lambda\ll\tau^{-6}$. Replace it by its average at $g,-g$. The mass $W$ is sign invariant, so domination persists and only even central characters remain. At $\tau=1$ use the constant one if the mass restriction is to be removed. The line, self-pair and flag characters used in [the sieve](SIEVE.md) are individually central-even, including the induced character summands since the diagonal ratios and the squared line scalar divided by multiplier are unchanged. Applying (1) term by term therefore incurs no odd-character contribution.
