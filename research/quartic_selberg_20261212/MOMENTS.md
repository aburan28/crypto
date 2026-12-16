# Joint moments and a secondary band of primes

Use $H=\log p$, $\theta_*=1/22$, $\alpha=6\theta_*/5$, $p^{-\alpha}\le\tau\le1$ and $Y=p^{\theta_*}\tau^{8/11}$. Let $U$ be the product of upper factors from [LOCAL.md](LOCAL.md). Let $\mathcal C_\tau$ count ground-field genus-three hyperelliptic **curve classes** with separable integral Frobenius polynomial, $W\le\tau$ and no hit on the chosen list. At $\tau=1$ we may omit the restriction on $W$. The two lists have exponents $1/22$ and $1/100$.

**Lemma.** For either test we have
$$
 \sum_{C\in\mathcal C_\tau} U(F_C)
 \ll p^{5-\theta_*}\tau^{14/11} H^{21/22}(\log H)^4.
$$
A separate fractional sieve calculation gives $H^{22/23}\log H$ in place of $H^{21/22}(\log H)^4$. Omitting the secondary band gives $H$ with no log-log factor. [pcc:unverified]

## 1. A trace estimate on good pencils

Use smooth fibers of $y^2=f(x)+t$, where $f$ is a monic octic with constant coefficient zero and seven simple critical points having distinct values. The smooth parameter line has eight geometric punctures including infinity.

We use three types of finite torsion factors, supported on disjoint primes. The first is the line statistic $\mathcal A$ of [the tuple construction](TUPLES_PROOF.md). The second, when present, will be the split statistic below. The third, when present, comes from divisors in the fractional sieve. The following trace estimate applies to **each term** of their expansions.

Let $Z$ be a permutation character of degree $d$ from the line factors. On a disjoint set of primes with squarefree product $r$, let $b$ be any conjugacy-invariant function on the product of multiplier-$p$ cosets with $|b|\le1$. Use the compact angular majorant $P_\tau$ of [#7931](https://github.com/isogeny-labs/crypto/blob/866ae9ff51b2e15e4f813047d0feb75b412079fd/research/quartic_angles_20261212/ANGLES.md), or the constant one at $\tau=1$. For the normalized Frobenius class $g_t$ and the associated finite torsion at a rational parameter, we claim
$$
 \sum_{t\ \mathrm{smooth}}P_\tau(g_t)Z(t)b(t)
 =p\,\mu(P_\tau)\,\mathbf E_{\rm coset} Z\ \mathbf E_{\rm coset} b
 + O\left(\sqrt p\,\tau^{-6}d\,r^{21/2}\right).
 \tag{1}
$$
The expected values are uniform over the specified cosets. The convention for the finite functions is arithmetic Frobenius acting on torsion. For geometric Frobenius in the sheaf trace formula, precompose with inversion and use the inverse cosets. This leaves the stated averages unchanged.

**Monodromy for all factors.** Here are the checks extending [#7931's proof](https://github.com/isogeny-labs/crypto/blob/866ae9ff51b2e15e4f813047d0feb75b412079fd/research/quartic_angles_20261212/MOMENTS.md) to a growing number of primes.

1. All finite primes used are odd, larger than 5 and at most $p^{1/22}$. For each, the geometric image on the total good family projects onto $\mathrm{Sp}_6(\mathbf F_q)$ by Achter–Pries, *The integral monodromy of hyperelliptic and trielliptic curves*, Math. Ann. 338 (2007). The binary octic atlas preserves the image by connected change of frame for the quotient line and its degree-four bundle. Dense open restriction preserves connected finite étale covers on the smooth base. Removing a scalar quadratic twist from the leading coefficient loses at most the central sign, hence loses nothing by perfectness. At 5 the same reasoning gives Zariski density in characteristic zero, since an index at most two in the full integral group suffices.
2. On the product of the selected primes, the total geometric image has order prime to $p$. Every factor in $q^9\prod_{i=1}^3(q^{2i}-1)$ is smaller than $p$. The number of groups is irrelevant to divisibility. The same tameness holds separately at all powers of 5 by the 5-group reduction kernel. Thus wild inertia acts trivially even at infinity.
3. For the geometric torsor of the total image, normalization over the relative projective line gives a smooth proper family over the good coefficient open. The punctures form an étale divisor. After strict henselization, adjoining a root of the boundary parameter of order the group order kills tame codimension-one ramification. Purity makes the cover over the root chart étale and split. Quotients by cyclic parameter scalings are smooth in the relative coordinate. The component scheme of the fibers is connected finite étale by Stein factorization. Its transitive base action commutes with the deck action. The latter is transitive on components, whose stabilizers therefore coincide. Removing the punctures does not disconnect them. Thus the pencil image is normal in the total image.
4. A finite critical value gives one nonseparating thickness-one node. Picard–Lefschetz and the primitive vanishing cycle give a transvection of order $q$ at each finite prime. Raise the common inertia element to the product of **all other** primes. This isolates a nontrivial transvection in just one factor. By normality, full projections and powers, the pencil image contains every symplectic transvection there. They generate the factor. Repeating proves the full geometric product without a disjointness assumption on arithmetic division fields.
5. At 5, normality at all finite levels gives normality of the compact pencil image. A nontrivial unipotent of infinite order from the node and conjugation by the Zariski-dense total image give full symplectic Zariski closure. Restricting to the kernel of any finite torsion action preserves density by connectedness of the algebraic group.

**Character expansion.** Extend $b$ by zero outside its multiplier cosets in $\prod_{q\mid r}\mathrm{GSp}_6(\mathbf F_q)$. For its irreducible character coefficients $b_\psi$, finite Plancherel and the sum of squared dimensions give
$$
 \sum_\psi |b_\psi|\dim\psi
 \le\left(\prod_{q\mid r}|\mathrm{Sp}_6(\mathbf F_q)|\right)^{1/2}
 \le r^{21/2}.
$$
The index of the cosets cancels the extra similitude factor exactly. This estimate has no constant raised to the number of primes. For the compact factor, the type-$C_3$ Weyl integration and character calculation gives $\mu(P_\tau)\ll\tau^2$, $P_\tau\ge{\bf1}_{W\le\tau}$ and $\sum |c_\lambda|\dim V_\lambda\ll\tau^{-6}$, with $P_\tau\ge0$ everywhere. See [the audit](AUDIT.md).

For each tensor summand use the finite sheaves over $\overline{\mathbf Q}_5$ and the algebraic representation of $\mathrm{GSp}_6$ on first cohomology of highest weight $\lambda$, with scalar action $z^{|\lambda|}$. This representation exists since the central signs agree. Normalize the trace by $p^{|\lambda|/2}$ after evaluation. The sheaf before normalization is pure of weight $|\lambda|$ as a summand of that tensor degree. For $\lambda\ne0$ there are no geometric coinvariants even after the finite kernel restriction. For $\lambda=0$, on the finite factors the trace on coinvariants is the average over the Frobenius coset by the averaging projector onto geometric invariants. The full product assertion factors this average across disjoint sets, including when arithmetic multipliers are linked.

Tameness and Grothendieck–Ogg–Shafarevich give compactly supported Euler characteristic minus six times rank. Compactly supported degree zero vanishes and degree two has dimension at most rank. Deligne's weight bound (*Weil II*, Théorème 3.3.1) therefore bounds the normalized degree-one contribution by seven times rank times $\sqrt p$. Summing the character estimates proves (1). In particular $\mathbf E X_\ell=1$, $\mathbf E X_\ell^2=3$ since the geometric orbits on lines and pairs are transitive for one line and split into equality, distinct perpendicular and nonperpendicular for two. Symplectic basis completion proves these assertions and similitudes preserve the orbits.

## 2. Secondary splitting statistic

For $Z_0=H^{1/23}$ or $H^{1/22}$, take the $m\asymp Z_0/\log Z_0$ eligible primes $q$ in $[Z_0/2,Z_0]$, with the same bounded deletions. This lies above the sieve primes and below the line bins for large $p$. Put
$$
 \mathcal B=\left(\sum_q(I_q-\nu_q)\right)^2 ,
$$
with the bounded regular split indicator and its exact mean in [LOCAL.md](LOCAL.md). A miss has $\mathcal B\gg m^2$ since $\nu_q$ is uniformly positive for large $q$. In the coset model $\mathbf E\mathcal B\le m$. Its expansion has $m^2$ terms of absolute value at most one, each supported on a prime product at most $Z_0^2$. This statistic does not require any bound on the number of small primes dividing the discriminant. Such a bound would be unavailable here.

Write $R_0\asymp Y/H$ for the size in [the tuple lemma](TUPLES_PROOF.md). The weights $P_\tau,\mathcal A,\mathcal B$ are nonnegative, and on a counted miss their product is $\gg R_0^2m^2$. To omit the secondary band set $\mathcal B=m=Z_0=1$.

## 3. Applying the fractional sieve

Multiply the pointwise majorant of $U$ by $P_\tau\mathcal A\mathcal B$, sum over smooth parameters and divide by $R_0^2m^2$. In (1) the main term uses $\mathbf E\mathcal A\ll R_0$, $\mathbf E\mathcal B\le m$ and the Selberg average $\prod C_q/G\ll1$. For errors the two divisor indices contribute at most $D^2$ terms with coefficients at most one, supported on lcm at most $D^2$. Their combined prime product with the split statistic is at most $D^2 Z_0^2$. The line expansion has $O(R_0^2)$ terms of degree $O(Y^{10})$. This gives the upper bound on a good pencil
$$
 \ll \frac{p\tau^2}{R_0 m}
 +\sqrt p\,\tau^{-6}Y^{10} Z_0^{21} D^{23}(\log H)^3 .
$$
The final log-log factor here comes from $\prod C_q$. Since $1/2+10\theta_*=1-\theta_*$ and $80/11-6=14/11$, the common scale is $p^{1-\theta_*}\tau^{14/11}$. With no secondary band the remaining factors are $H$ and $H^{23/10000}(\log H)^3$. With $Z_0=H^{1/23}$ they are $O(H^{22/23}\log H)$ and $H^{21/23+23/10000}(\log H)^3$. Thus both claimed sieve estimates hold. A full group-order error without Plancherel, or taking $D=H^{1/100}$ here, would overspend the second budget.

## 4. Larger secondary band with a pointwise cost

There is an asymptotically stronger alternative. Bound $U\ll(\log H)^3$ pointwise as in #7933 and use (1) without the Selberg factors. This avoids the $D^{23}$ cost. Choose $Z_0=H^{1/22}$. The remaining logarithmic cost is
$$
 \ll(\log H)^3\left(H/m+Z_0^{21}\right)
 \ll H^{21/22}(\log H)^4 .
$$
This gives the strongest displayed estimate independently of the fractional sieve. The sieve calculation explains how to remove the local loss itself.

## 5. Curve classes

There are at most $p^7$ good coefficient vectors. The bad locus contributes $O(p^7)$ monic models by the nonzero critical-value resultant discriminant test and the example $x^8+x$ for $p>7$. Even after multiplying by the worst weight $O((\log H)^3)$ this is absorbed since $p^{1-\theta_*}\tau^{14/11}\ge p^{1-\theta_*-14\alpha/11}$ grows by a positive power. Every rational branch orbit contributes $\gg p^3$ monic models, by the bounded stabilizer on eight points and the fraction at most $8/(p+1)$ putting a branch at infinity. A finite-field genus-zero quotient is split. There are at most two constant twists. The weight $U$, separability, $W$ and the miss condition are twist invariant, so division gives the asserted estimates over curve classes. ∎
