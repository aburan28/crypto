# Average the displacement count before using the sieve

Write $l=\log Y$. Use the [fifteen-prime family](https://github.com/isogeny-labs/crypto/blob/e619d192e8e219d1f158313213f864afed27ca1b/research/quartic_eight_20261212/SIEVE.md) $\mathcal M$ of squarefree products in $[Y/2,Y]$ with primes in $[Y^{0.064},Y^{0.069}]$. It has $J\asymp Y/l$ members. Let $m,n$ be independent uniform members and $h=(m,n)$. Use $\Pr(d\mid m)\ll1/d$ for proper divisors of members, by leaving one free prime for completion and using bounded reciprocal sums on the band. For any divisor, including a whole member, we have $\Pr(d\mid m)\ll l/d$. All expectations below are over the original ordered pair with divisor or range conditions imposed by indicators. There is no renormalization within a range.

Use the notation and reduction of [#7970](https://github.com/isogeny-labs/crypto/blob/a262efd06179f52255c2a9f05816fde7ca60e1f0/research/quartic_endpoint_20261212/WEIGHT.md). For a monomial in the expanded square allow any submultiset of the primes of $mn$. Write $S,P$ for the products of retained single and repeated primes, $M=SP$, $A=S^5P^{10}$ and $B=S^3P^7$. Write $D$ for angular dimension and $N$ for one plus partition size. We bound the **average of the absolute dimension costs** for normalized compact weights seven and eight by
$$
 \begin{aligned}
 &O\left(D N^3 Y^{10-2\delta}l^{5\delta/4}\right),
 &&\delta=1/\sqrt{10},\\
 &O\left(D N^3 Y^{6-3/20}l\right),
 \end{aligned}
 \tag{1}
$$
respectively. The proof is uniform for $N\le Y$ and arbitrary deletions depending on the pair. The rank bound $O(DY^{10})$ suffices at lower weights. [pcc:unverified]

## A common harmonic inequality

In [#7970](https://github.com/isogeny-labs/crypto/blob/a262efd06179f52255c2a9f05816fde7ca60e1f0/research/quartic_endpoint_20261212/WEIGHT.md) the terms other than the interior harmonic contributions cost $O(DA/M)$ at seven and $O(DB/\sqrt M)$ at eight, by the support, boundary and kernel bounds. Their averages suffice. Each primewise cost increases with multiplicity, so at full multiplicity
$$
 A/M=(mn)^4 h,\qquad B/\sqrt M=(mn)^{5/2} h^{3/2}.
$$
Here $\mathbf E h\ll l$ by [the proper divisor estimate](https://github.com/isogeny-labs/crypto/blob/e619d192e8e219d1f158313213f864afed27ca1b/research/quartic_eight_20261212/SIEVE.md) and $h\le Y$. In particular the kernel bound is well within (1).

For the harmonic terms let $d$ be the number of sheets and $f_\gamma$ the fraction fixed by $\gamma$ on those sheets. For seven these are the full labels $\Omega$, with $d\asymp A$. For eight they are the elliptic quotient $\Lambda$, with $d\asymp B$. For a chosen radius parameter $R\ge1$ of order $l$, the cost is bounded by
$$
 C D N^3 e^{-R/\sqrt2}\left(d+
 \int \sum_{\gamma\ne I,\ d(x,\gamma x)\le 2R} d f_\gamma\,dx\right).
 \tag{2}
$$
The integral uses the common truncated charts of [PACKING.md](PACKING.md) with $L=C' l$. We may enlarge to the full integral symplectic group since the terms are nonnegative and fixed fractions invariant by integral conjugation. At eight we also take $-I$ out at cost $d$. The other use of $d$ inside the displacement condition denotes distance.

Here are the uniformity details in (2).

* Use the [unitary splitting, decay, truncation and evaluation proof](https://github.com/isogeny-labs/crypto/blob/ff4e4027fc29a687998943ec7eab71839613d490/research/quartic_angular_20261212/HARMONIC.md) with each four-space algebraic constituent and sum the ranks including multiplicities. The flat harmonic form satisfies the connection equation $(DD^*+D^*D)\alpha=0$ in that paper's differential notation. For the unitary connection choose a smooth local principal $K$ frame whose connection one-form vanishes at the evaluation center, for example by radial parallel transport. By homogeneity the principal coefficients and any fixed number of derivatives are uniformly bounded on a fixed ball. The induced connection matrices are $O(N|z|)$ in centered coordinates $z$, their positive-order derivatives $O_j(N)$ by the tensor power realization.
* Rescale $z=N^{-1/2}u$. A connection one-form acquires another $N^{-1/2}$. Its rescaled size and all fixed derivatives are bounded, since for derivative order $j\ge1$ the factor is $O_j(N^{1-(j+1)/2})$. After constant metric rescaling the scalar leading symbol stays uniformly elliptic, with uniformly bounded lower coefficients in operator norm, including the curvature terms. Apply the componentwise interior estimates and Sobolev evaluation of #7961 on this fixed rescaled ball. In real dimension six the squared evaluation costs $N^3$. The local frame is unitary and the ball decay beyond radius one is unchanged. The old polynomial global derivative bounds still suffice for truncation.
* In the nonconstant cusp estimate of #7961 the polynomial loss is $(2MN)^j$. Here $M\le Y^2$ and $N\le Y$, so a sufficiently large multiple of $l$ works simultaneously, even when $N>M$ or $M=1$. The constant-mode tail is uniform by the finite-dimensional translation estimate there. Thus the pointwise evaluation and integrated displacement argument apply on common charts. In those coordinates $g,g^{-1}$ have polynomial size in $Y$, so every counted integral matrix has entries of polynomial size by the Cartan norm bound. Any specified nonzero minor or entry difference has only boundedly many prime divisors in the band. This assertion is pointwise on the charts before integrating.

## Seven, the radius and the line case

Separate $h=1$ with $U=1$. For $h>1$ use intervals $U\le h<2U$ with dyadic $U\gg Y^{0.064}$. Put
$$
 R_0=\frac{4l-(5/2)\log l}{2\sqrt5},\qquad
 R=R_0-\frac{\log U}{\sqrt5}.
$$
All radii are comparable to $l$. Relative to the common prefactor
$$
 e^{-R_0/\sqrt2}=Y^{-2\delta}l^{5\delta/4},
$$
the evaluation cost multiplies by $U^\delta$, and $e^{2\sqrt5 R}=Y^4 l^{-5/2} U^{-2}$. The identity costs $O(Y^{10})$ after factoring out the common decay and $DN^3$, since $\mathbf E h^\delta\ll1$. This last bound follows by summing $d^\delta\Pr(d\mid m)^2$ over proper divisors with bounded reciprocal sum and handling the diagonal by $Y^\delta/J$.

For any prime of $mn$ let $r_q=\operatorname{rank}_q(\gamma-I)$ on the four-space. The number of fixed six-space lines is $O(q^{5-\min(2,r_q)})$ by the rational eigenspaces, including the two stationary coordinates. Therefore
$$
 d f_\gamma \ll (mn)^5\prod_{q^e\parallel mn} q^{-e\min(2,r_q)} .
 \tag{3}
$$
An omitted occurrence costs one and is also bounded by this full local count. The powers in (3) retain repeated occurrences.

If the rational rank is one, the element is unipotent by the reciprocal polynomial. Use (3) in the form $(mn)^4 a b$, with $a,b$ the products of rank-zero primes in $m,n$. Set $c=[a,b]$ for the least common multiple. Then $ab\le c^2$, and the rank-one integral at level $c$ is $O(e^{2R}/c^2)$ by [PACKING.md](PACKING.md). Sum for each pair over the bounded set of possible divisor pairs $a,b$. After the radius adjustment this costs at most $O(Y^8 e^{2R_0})$ since $\delta<2/\sqrt5$. It has strict slack by $4/\sqrt5<2$.

## Seven, all higher ranks

At a fixed matrix of rational rank at least two let $\mathcal B$ be the band primes of rank at most one, and $\mathcal I\subseteq\mathcal B$ those of rank zero. A nonzero two-row minor bounds $|\mathcal B|$ absolutely on the charts. For a member $m$ set
$$
 d_m=\prod_{q\mid m,\ q\in\mathcal B}q,\qquad
 a=\prod_{q\mid m,\ q\in\mathcal I}q
$$
and similarly $d_n,b$. Then (3) costs $O(Y^6 d_m d_n a b)$. For fixed choices of these prime subsets the probability is bounded by $\Pr(d_m\mid m)\Pr(d_n\mid n)$, where on the right the prescribed divisors are fixed integers. The factor $d_m d_n$ therefore disappears at a cost at most $O(l^2)$. For **nonunipotents** there is no such log cost. Indeed with $A_0=\gamma-I$ we have
$$
 d_m\mid\operatorname{tr} A_0,\qquad d_m^2\mid\det A_0 .
$$
At rank at most one the eigenvalues are all one modulo the prime by reciprocity, and determinant divisibility follows from rank alone. At least one integer is nonzero and $d_m\ll e^R=o(Y)$ by the exterior power bounds. Thus only proper divisors occur, also for $n$.

Group by $c=[a,b]$. For each $c$ the number of possible subset choices at a fixed matrix is bounded, $ab=c(a,b)$, $(a,b)\le h<2U$ and $\gamma\in\Gamma(c)$. We can thus dominate the averaged integrand by summing over positive $c\le Y^2$, retaining just this congruence. The bounded number of choices is used **before** interchanging the positive sum and integral. No fixed minor valid everywhere is required.

* For unipotents use $ab\le c^2$. The last two rows of the table in [PACKING.md](PACKING.md) give a cost at most
$$
 \ll Y^6 l^6 U^\delta
 \sum_{c\le Y^2} c^{-1}e^{(2+1/\sqrt2)R}
$$
after extracting the common factors. This is power smaller than $Y^{10}$ since $(2+1/\sqrt2)2/\sqrt5<4$ and the net $U$ exponent is negative.
* For nonunipotents with $c=1$ use the first count of (1) in [PACKING.md](PACKING.md) with $ab=1$. The cost is $O(Y^{10}U^{\delta-2})$ since the $l^{5/2}$ cancels. For $c>1$ use $ab\le 2Uc$ and the second count. The result is
$$
 \ll Y^{10} l^6 U^{\delta-1}
       \sum_{c\ge Y^{0.064}} c^{1-\sqrt5}.
$$
The series tail saves a fixed power since $\sqrt5>2$. Both dyadic sums converge uniformly. Replacing $ab$ by $c$ without paying for their common primes would give an invalid estimate.

This proves the first bound in (1).

## Eight, both scalar signs

Take a common $R=(3\sqrt2/20)l$. For $\gamma\ne\pm I$ let $\mathcal T$ be the band primes where it reduces to either scalar sign. A nonzero off-diagonal entry or difference of diagonal entries bounds the size of $\mathcal T$. In fact the square of their product divides $\operatorname{tr}(\gamma)^2-16$ by determinant expansion after changing signs locally. The entry argument works even at trace $\pm4$.

By [the quotient-label count](https://github.com/isogeny-labs/crypto/blob/e619d192e8e219d1f158313213f864afed27ca1b/research/quartic_eight_20261212/WEIGHT.md) the fixed fraction is $O(1/q)$ away from these primes, for either multiplicity. Write $t(v)$ for the product of the primes of $\mathcal T$ dividing $v$. At full multiplicity, also dominating deletions by local monotonicity,
$$
 d f_\gamma\ll (mn)^2 h^2\,t(mn).
$$
To average, fix $h$. Since $t(mn)=t(h)t(m/h)t(n/h)$ when the gcd is exactly $h$, prescribe the scalar prime sets of the two quotients. They are disjoint from the primes of $h$ by squarefreeness. For products $a,b$ of the prescribed sets the probability is at most $O(l^2/(h^2 ab))$ using divisibility by $ha,hb$. There are boundedly many choices. The average is therefore
$$
 \ll Y^4 l^2 \sum_{h\le Y}t(h)\ll Y^5 l^2 .
$$
Indeed expand over divisors of the product of $\mathcal T$ using $t(h)\le\sum_{d\mid t(h)}d$. This includes the whole diagonal. The first count of (1) in [PACKING.md](PACKING.md) gives strict slack since $2\sqrt5(3\sqrt2/20)<1$. Both scalar matrices themselves cost at most $O(Y^6\mathbf E h)=O(Y^6 l)$ before decay. As $e^{-R/\sqrt2}=Y^{-3/20}$ this proves the second bound. ∎
