# A short-return criterion for mixed orbits

This supplementary argument uses the hyperelliptic search alone. Its bound of six was chosen after the census. It is a sufficient condition, with no claim of necessity or priority. [pcc:unverified]

## Proposition

Fix an ordinary absolutely simple orbit in [the census family](README.md) of parity 11. Assume there is a hyperelliptic Jacobian. Choose its sign $F$, put $K=\mathbf Q(\pi)$ for Frobenius, and take an upper bound $H$ on the number of ground-field isomorphism classes of **principally polarized** hyperelliptic Jacobians of that sign.

If for every $1\le d\le H$ the integers of $K$ contain no $\alpha$ with
$$
 \alpha\bar\alpha=2^d,\qquad
 (v_{\mathfrak p}(\alpha),v_{\bar{\mathfrak p}}(\alpha))=(d,0)
$$
for one fixed ordering of the primes above two, then the orbit contains a smooth plane-quartic Jacobian over the ground field. Valuations are normalized by $v(2)=1$. The sign of that Jacobian is unspecified.

### Proof

The ordinary irreducible Frobenius polynomial gives endomorphism algebra $K$ over the ground field. Its Rosati involution sends $\pi$ to $p/\pi$ and hence acts by complex conjugation. Modulo two the polynomial is
$$
 \Phi_7=(T^3+T+1)(T^3+T^2+1).
$$
These distinct reciprocal irreducibles imply that $\mathbf Z_2[\pi]$ is the product of two unramified cubic integer rings by Hensel lifting. It is already maximal at two. The Tate module splits into two rank-one lattices over the corresponding discrete valuation rings, since the rational representation contains each factor once. Conjugation interchanges them. This description applies at every member of the isogeny class.

Choose the first summand modulo two. It gives a Frobenius-stable subgroup of order eight, defined over the ground field even when its points are not individually rational. It is isotropic for the polarization pairing since the adjoint of its projector is the other projector. Its dimension three makes it maximal isotropic. By the prime-to-characteristic polarized quotient theorem the quotient has a principal polarization pulling back to twice the given one. Equivalently the doubled polarization has kernel the full two-torsion, and descent by the isotropic subgroup leaves kernel its orthogonal quotient, here trivial. Uniqueness of the descended polarization as a morphism gives rationality. Iterate with the **same** factor of the Frobenius polynomial.

Every vertex is absolutely simple and therefore geometrically indecomposable. By the dimension-three Jacobian theorem and [arithmetic Torelli descent](https://github.com/isogeny-labs/crypto/blob/aa2026b73867915348cfce37a2408ecad1f1c78c/research/quartic_weil_family_20261211/DESCENT.md) it comes from a smooth curve over the ground field up to a quadratic sign. A nonhyperelliptic curve gives the conclusion by its canonical embedding. In the hyperelliptic case the involution induces minus one, so a quadratic twist is again an actual hyperelliptic Jacobian with the chosen polynomial $F$.

If the first $H+1$ vertices are all hyperelliptic, two are isomorphic as polarized varieties over the ground field. Compose the intervening $d$ quotient maps with this isomorphism back to the earlier vertex. The result is an integral endomorphism $\alpha$ with $\bar\alpha\alpha=2^d$ by the pullback identity. Each step on Tate modules has cokernel of order eight supported on the first factor, as is seen by identifying the kernel on the rational Tate space modulo its lattice. Thus its length over that cubic ring is one. All maps commute with Frobenius, including the closing isomorphism, so these lengths add to $(d,0)$. This contradicts the hypothesis. ∎

## An exact exclusion by two discriminants

For parity 11, any cover has a single rational branch and a septic orbit. Count all normalized monic septic hits with **either** sign, once per polynomial before twisting, in [branches.rs](branches.rs). This gives $H$ for either sign. Indeed every hyperelliptic curve has one of these models up to a constant and coordinate change by [coverage](COVERAGE.md). Of the two constant square classes exactly one gives the specified sign since $c$ is odd. Duplicates can only increase the bound.

Let $s(n)$ remove all square factors of a positive integer. Use the pair of square classes of the absolute discriminant of $K$ and the discriminant of its real cubic subfield. For a generator of norm $q$ over the real field with polynomial coefficients $(a,b,c)$ in the reciprocal convention, the pair is
$$
 \left(
 s\big(4q(b+q)^2-(c+2qa)^2\big),
 s\big(\mathrm{disc}(X^3+aX^2+(b-3q)X+c-2qa)\big)
 \right).
$$
Indeed the real generator $w$ is the sum with its conjugate. Its power basis gives the real discriminant up to index squared. The relative basis consisting of one and the CM generator has discriminant $w^2-4q$. In the tower the real discriminant enters squared. Taking the norm of $4q-w^2$ gives the first expression by evaluating the real cubic at the two endpoints. The pair for $K$ follows using $\pi$ at $q=p$ and is unchanged upon changing sign.

For a possible return take $q=2^d$ and $w=\alpha+\bar\alpha$. The valuations make $\alpha$ nonreal and $w$ a unit at two. Every conjugate of $w$ is strictly between $\pm2\sqrt q$. There are two cases since the real field has prime degree.

* If $w$ is rational it is an odd integer. Then $K$ is the compositum of the real cubic and the imaginary quadratic of discriminant class $w^2-4q$. The tensor product trace matrix gives the quadratic discriminant cubed times a square. Retain every pair whose first entry is $s(4q-w^2)$, with no restriction on its second entry.
* Otherwise $w$ generates the real cubic and $\alpha$ generates $K$. The constant term of the real cubic is odd by the unit condition, hence $c$ is odd. Replacing $\alpha$ by its negative permits $a\ge0$. Enumerate every strict real cubic in the reciprocal box for $q$, allowing reducible candidates as a safe enlargement. Keep every resulting pair. The first norm lies in $(0,(4q)^3]$, so testing only square multiples of the desired first entries up to that bound is exact.

[certificate.rs](certificate.rs) checks both strict-root interval implementations at each column, including square values of $q$. It reads no plane data. For $1\le H\le6$, [certificate.csv](certificate.csv) lists the first distance up to six surviving these necessary tests. An entry greater than $H$ proves the proposition applies. A surviving distance gives no existence claim about a return, or even about field isomorphism. The method leaves all other cases open on its own.

| Field | Septic orbits | Tested | Certified |
|---:|---:|---:|---:|
|5|27|25|22|
|7|38|0|0|
|11|183|65|54|
|13|201|39|36|
|17|528|82|78|

At 7 the normalization retains translations, so the bound exceeds six throughout. Over 17, orbit 1636 has $H=1$, pair $(47,91529)$ and first possible distance five. The argument forces an orbit witness. [The signed search](examples.txt) finds it only on the minus sign. Over 11, orbit 66 has $H=6$ and a surviving distance six, yet both plane signs exist. The method currently says nothing about parity 01, where the two irreducible factors at two have degrees two and four and there is no stable three-dimensional subspace.
