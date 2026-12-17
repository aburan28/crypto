# Can a short interval list the Dickson alphabet?

15 December 2026 · [PR #8386](https://github.com/isogeny-labs/crypto/pull/8386) · [Ordered lists](orders.csv) · [Moment ranks](span.csv) · [Second calculation](moments.csv) · [Bounds](bounds.csv) · [Replay](replay.sh) · [Hashes](SHA256SUMS)

**A proposed obstruction to a direct substitution.** The public P-61 study [#8385](../p61_dickson_coefficients_20261215/REPORT.md) computed four exact seven-sum coefficients by large lists. The counting argument in [#8369](../p61_fixed_exponent_20261215/REPORT.md) instead uses labels with simple arithmetic checks. We tested whether a low-degree formula on consecutive labels can supply the original Dickson coordinates to that argument. [pcc:unverified]

| Requirement at P-61 | All 1,024 roots | 486 lifting roots |
|:---|---:|---:|
| Polynomial degree in two prescribed orders | 1,023 | 485 |
| Rational degree in the same orders | 512 | 243 |
| Polynomial degree in **any** order | At least 6 | At least 6 |
| Distinct hits by a quadratic on that many labels | At most 42 | At most 31 |

![The rank reaches the full space at degrees 14 and 15. This rules out every nonconstant polynomial of degree at most five in both cases.](rank.png)

[Chart source](rank.svg) · The horizontal axis is the degree of an equation in five coefficients. The candidate map on labels has degree at most five throughout. [pcc:unverified]

**Growing family.** For $h=\Theta(p^{1/7})$, producing $\Omega(h)$ distinct Dickson roots from $O(h)$ consecutive labels requires rational degree $\Omega(h^{1/3})$, or bidegree bound $\Omega(h^{1/7})$ for a general algebraic relation with finite fibers. The proof uses a published intersection theorem. Other ways of recognizing a root remain open. [pcc:unverified]

## Fixed sets and two specified orders

Work over $\mathbb F_p$, $p=2^{61}-1$. For powers of two define $D_1(X)=X$, $D_{2j}(X)=D_j(X)^2-2$. Use $h=1024$ and the [#5289 fixture](../p61_dickson_m7_20261127/PROOF_NOTE.md). The full set $T$ comprises the roots of $D_h$. The subset $L$ comprises those $x\in T$ where $x^3-3x+B$ is a square, with $B=\text{0x54aa66b458b77ec}$. None gives zero on this curve. [pcc:unverified]

For either list of length $N$, label the entries by $0,\ldots,N-1$ with no gaps. The first order is the sequence of traces $g^{2j+1}+g^{-(2j+1)}$ from the [original program](../p61_dickson_m7_20261127/p61_audit.rs), with $g$ of order $4h$. Filtering keeps the relative order and renumbers the surviving labels. The second order is increasing integer representative of $x$. Changing input labels by an invertible affine transformation preserves the degree tests. [pcc:unverified]

### Lower and upper certificates

For outputs $y_i$, [orders.cpp](orders.cpp) interpolates the unique polynomial of degree below $N$ and checks its degree independently by finite differences. Each proposed rational expression $A/B$ comes from polynomial Euclid. In this paragraph $B$ denotes the denominator. The checker requires $B(i)\ne0$ and $A(i)=y_i B(i)$ at **every** label. Define degree by the maximum of the two polynomial degrees after cancellation. [pcc:unverified]

For the proposed degree $d$ form a matrix with one row per label
$$\big(1,i,\ldots,i^{d-1},-y_i,-y_i i,\ldots,-y_i i^{d-1}\big).$$
Full column rank excludes any nonzero pair of lower degree, even one with simultaneous numerator and denominator zeros at some labels. The four ranks are $2d=N$. The verified degree pairs are $(512,511)$ for $T$ and $(243,242)$ for $L$, in both orders. The [digests](orders.csv) use 64-bit big-endian residues, coefficients in increasing degree, numerator followed by denominator with $B(0)=1$ and no padding. [pcc:unverified]

These ranks certify minimal degree for the specified sequences. An unordered set can have an entirely different minimum. We test that next. [pcc:unverified]

## Eliminating every permutation through degree five

Let $Y_k$ be the mean $k$-th power of the centered output set in the field. Write $X=t-(N-1)/2$ for the centered label. The mean operator below divides by $N$. If a degree-at-most-five polynomial lists all $N$ distinct outputs, its centered values have the form
$$F_c(X)=\sum_{i=1}^5 c_i(X^i-\mathbb E X^i),\qquad c\ne0.$$
Consequently the homogeneous polynomials $m_k(c)=\mathbb E F_c(X)^k$ must equal $Y_k$ independently of the permutation. [pcc:unverified]

### Necessary homogeneous equations

Both sets have $Y_2\ne0$. For even $k\ge4$ use
$$Y_2^{k/2}m_k-Y_k m_2^{k/2}=0.$$
All odd moments of $T$ vanish by symmetry, so use $m_k=0$ for odd $k\ge3$. For $L$ the second and third centered moments are $1232017527260710312$ and $1210721497542993818$. Use the degree-six relation and then one relation for each odd $k\ge5$, with $j=(k-3)/2$,
$$Y_2^3m_3^2-Y_3^2m_2^3=0,\qquad Y_3Y_2^j m_k-Y_k m_3 m_2^j=0.$$
These equations are necessary even without dividing by any unknown. The constant coefficient of the original polynomial drops out on centering. [pcc:unverified]

### The rank test

At degree $D$ take all products of each left side with monomials bringing it to degree $D$. They lie in a space of dimension $\binom{D+4}{4}$. At a common zero, every linear combination also vanishes. Full rank therefore forces $c_i^D=0$ for each $i$, contradicting $c\ne0$. This works even over the algebraic closure. A deficient rank alone cannot show that a map exists. [pcc:unverified]

| Set | $D$ | Columns | Rank at $D$ | Deficit at $D-1$ |
|:---|---:|---:|---:|---:|
| $T$ | 14 | 3,060 | 3,060 | 5 |
| $L$ | 15 | 3,876 | 3,876 | 4 |

These tests do not resolve arbitrary degree-six orderings, degree thirteen at this fixed prime, or unrestricted permutations described by more general predicates. [pcc:unverified]

## Two ways to verify the rank

The [Rust calculation](span.rs) constructs $T$ by ten successive inverse images of zero under $x\mapsto x^2-2$. The [C++ calculation](moments.cpp) starts from a single inverse path giving a root $x$. It generates successive odd traces by the second-order recurrence with multiplier $x^2-2$, checking the defining polynomial and distinctness. Both select lifts by an independent square test. [pcc:unverified]

For an exponent vector $e$ of weight $k$, the coefficient of $c^e$ in $m_k$ is
$$\frac{k!}{\prod_i e_i!}\ \mathbb E\!\left[\prod_i (X^i-\mathbb E X^i)^{e_i}\right].$$
The degree ceiling in these checks is 18. All factorials used are invertible. Each program builds the finite homogeneous equations directly. [pcc:unverified]

### Graded row spaces

Starting from the previous homogeneous basis, multiply each basis vector by all five variables. Append the equations of the new degree and reduce. Every positive-degree monomial multiplier factors off a variable, so this spans the required space by induction. The [first ledger](span.csv) records the exact rank at each degree up to the first full rank. [pcc:unverified]

### Triangular reduction

The second program represents a pivot as a monomial equal, at every common zero, to a combination of smaller monomials. Multiples of earlier pivots give independent triangular constraints, one per distinct leading monomial. Reducing a monomial two different ways yields a further valid relation. The program eliminates selected such differences and the new equations on the remaining columns. Sign symmetry of $X$ permits splitting the columns by the parity of $e_1+e_3+e_5$. [pcc:unverified]

Using only some differences gives a **lower bound** on rank. The [second ledger](moments.csv) agrees with the first in all 25 common rows, checked by [bounds.rs](bounds.rs). At the decisive degrees it has 3,059 and 3,875 inherited pivots respectively, plus one fresh independent pivot each. The proof of full rank needs no assertion that every critical pair was generated. [pcc:unverified]

As positive controls, a reversed interval, a cubic image and a quadratic image each survive their respective tests. The last control also evaluates the new forms and rules at known coefficients. [pcc:unverified]

## Partial lists and the spacing test

Allow the map to miss on arbitrary labels, and count only **distinct** outputs in $T$. Let $[v]=\{v,-v\}$ and let $\mathcal D$ consist of the nonzero differences of two roots up to sign. There are 262,144 distinct elements in $\mathcal D$. Two checks find that the map
$$([d],k)\longmapsto [kd],\qquad 1\le k\le1023,$$
takes **268,173,312 distinct values** on the same number of inputs. [pcc:unverified]

The [first check](products.rs) sorts [products](products.csv) from the inverse tree. The [second](slopes.cpp) indexes [quotients](slopes.csv) from the torus order, comparing full keys. A collision of quotients is equivalent to one of products by interchanging the two spacings and cross multiplying. Both partition the absolute representatives, between 1 and $2^{60}-1$, into four disjoint ranges. [pcc:unverified]

Choose one label for each distinct root hit by a polynomial $f$ on an interval of length $H\le1024$. Equal secant slopes for two label pairs force equal positive spacings by the check. An affine function can therefore hit at most two distinct roots, since three ordered labels give different spacings. For a quadratic, the slope between $i<j$ is $a(i+j)+b$. Two pairs with equal sum would have equal spacing and hence identical labels. The selected labels are thus a weak Sidon set, with all sums of two distinct labels different. [pcc:unverified]

### Counting short gaps

For $m$ sorted selected labels, equal positive gaps must share an endpoint, forming a three-term progression. Otherwise the two disjoint pairs would give a repeated sum. No gap occurs three times, and a given interior point centers at most one progression. At most $m-2$ repeated gaps are possible. [pcc:unverified]

Take index separations $1$ through $w<m$. This gives $R=wm-w(w+1)/2$ gaps. With $s=\min(m-2,\lfloor R/2\rfloor)$ and $J(k)=k(k+1)/2$, their sum is at least $J(R-s)+J(s)$, by assigning the smallest available positive integers. Telescoping bounds it above by $\sum_{j=1}^w j(H-j)$, using the largest and smallest $j$ labels. [pcc:unverified]

For $(H,m,w)=(1024,43,9)$ this requires $46312\le45795$. For $(486,32,6)$ it requires $10476\le10115$. Larger sets contain these forbidden sizes. This proves the [42 and 31 ceilings](bounds.csv), including for any subset of the roots. [pcc:unverified]

## A shifted intersection bound

The growing-family argument follows the interval and subgroup method of [Mérai and Shparlinski, Theorem 1.3 and §3](https://arxiv.org/pdf/1803.02165#page=4). Their statement assumes irreducibility after every power substitution. Here we work component by component using [Corvaja and Zannier, Theorem 2, p. 1929](https://ems.press/content/serial-article-files/31918#page=3). The interval exponent has prior art. We detail the degree dependence, multiplicative independence and finite constants for this application. [pcc:unverified]

Let $k=\overline{\mathbb F}_p$, $p>2$ and $1\le h<p$. Since $D_h(u+u^{-1})=u^h+u^{-h}$, the root test is $u^{2h}=-1$. Each root has two different reciprocal lifts, since $u=\pm1$ fails. The same identity defines the usual Dickson polynomial for general $h$. [pcc:unverified]

Consider an irreducible relation between $t,u$, with smooth projective normalization $C$. Both coordinates are nonconstant with respective map degrees $a,b<p$. The plane relation has degree $a$ in $u$ and $b$ in $t$. For a nonzero shift $\delta$, pair a point at $t$ with a point at $t+\delta$ on the same relation, writing $v$ for its second coordinate. [pcc:unverified]

### Why dependent components cannot occur

On every normalized component $Y$ of the fiber product over the label line, the two projections to $C$ have the same degree $m$ by the tower law. The sum of these $m$ is $a$, since the two covers have degree $a$ and are generically separable. Finite maps of smooth curves are flat, so the product has no isolated vertical components. Normalization surjects onto all geometric points, including singular fibers. Counting all lifted pairs can only overcount the affine pairs. [pcc:unverified]

Both $u$ and $v$ have degree $mb$ on $Y$. A multiplicative dependence modulo constants forces equal absolute exponents, hence $v=c u^{\pm1}$. This would preserve the irreducible relation under $(t,u)\mapsto(t+\delta,c u^{\pm1})$. Squaring in the inversion case, or iterating by the order of $c$ in the scaling case, fixes $u$ but translates $t$ nontrivially. Indeed every nonzero element of $k$ has finite order prime to $p$. The orbit then has $p$ labels in a generic $u$ fiber of size at most $b<p$, impossible. [pcc:unverified]

## Counting the lifted pairs

For the normalized curve $C$ in the preceding argument, the bidegree genus bound on $\mathbb P^1\times\mathbb P^1$ gives $g_C\le(a-1)(b-1)$ by adjunction. Riemann–Hurwitz for the degree-$a$ map to $t$ gives ramification degree at most $2(a-1)b$. The covers are tame since $a<p$. Locally the two maps at a shared base value have parameters of the form $s_1^{e_1},s_2^{e_2}$ after absorbing units. The normalized product has ramification index $e=\operatorname{lcm}(e_1,e_2)$. [pcc:unverified]

The inequality $e-1\le(e/e_1)(e_1-1)+(e/e_2)(e_2-1)$ bounds its ramification by the two pulled back divisors, of combined degree at most $4m(a-1)b$. For the set $S$ of zeros and poles of $u,v$ on $Y$ we get
$$\chi=|S|+2g_Y-2\le4mb+4m(a-1)b-2ma=2ma(2b-1).$$

### Apply the common-zero estimate

Use the functions $-u^{2h},-v^{2h}$, each of degree $d=2hmb$. Their differentials are nonzero since $p\nmid d$. They are multiplicatively independent by the preceding argument. The cited theorem bounds the sum of the minimum vanishing orders after subtracting one, outside $S$, by
$$\max\left\{3(2\chi d^2)^{1/3},\,12d^2/p\right\}.$$
Every pair of good lifts contributes at least one. Substituting, bounding $m^2\le am$ in the second term and summing $\sum m=a$ bounds the number of pairs for this shift by
$$K(a,b)=\max\left\{3a\big(16a(2b-1)b^2 h^2\big)^{1/3},\,48a^2b^2 h^2/p\right\}.$$

For $H\le p$ consecutive labels let $M$ count distinct pairs $(t,u)$ on this relation satisfying $u^{2h}=-1$. At the same label there are at most $a$ choices for a partner. At different labels use at most $2(H-1)$ nonzero integer shifts, allowing overcount if shifts coincide in the field. Consequently
$$M^2\le aM+2(H-1)K(a,b),\qquad M\le a+\sqrt{2(H-1)K(a,b)}.$$
This counts every allowed output of an algebraic branch, even if several are present at one label. [pcc:unverified]

## Implications for a growing family

Let $h=\Theta(p^{1/7})$, $H=O(h)$. Suppose a nonzero relation $F(t,x)=0$ with label degree $B$ and coordinate degree $A$ describes the desired outputs. Exclude fibers on the input interval where the equation vanishes for every $x$. Such a fiber supplies no restriction at all. Constant-output components contribute at most $A$ distinct values. Remove any vertical components outside the interval. [pcc:unverified]

Substitute $x=u+u^{-1}$ and clear denominators. Discard $u=0$ and take the distinct nonconstant components over the algebraic closure. Their map degrees satisfy $\sum a_i\le 2A$ and $\sum b_i\le B$. Assume $2A,B<p$ since larger degrees already exceed the lower bounds of interest. Every desired root outside the constant-output components has two reciprocal lifts in this union. An upper bound can ignore the factor of two. [pcc:unverified]

For one component, the estimate on page 7 gives
$$M_i=O\left(a_i+a_i^{2/3}b_i^{1/2}h^{5/6}
                 +a_i b_i h^{3/2}p^{-1/2}\right).$$
Hölder gives $\sum a_i^{2/3} b_i^{1/2}\le(\sum a_i)^{2/3}(\sum b_i^{3/2})^{1/3}\le(2A)^{2/3}B^{1/2}$. The other mixed sum is at most $2AB$. The number of distinct outputs is therefore
$$O\left(A+A^{2/3}B^{1/2}h^{5/6}+ABh^{-2}\right).$$

### Required degree for a positive fraction

- For a rational expression of degree $d$, take $A=1,B\le d$ after cancellation. If $d=o(h^{1/3})$ the bound is $o(h)$. Thus $\Omega(h)$ outputs require $d=\Omega(h^{1/3})$. [pcc:unverified]
- With both degrees at most $d$, the middle term is $O(d^{7/6}h^{5/6})$. Thus $\Omega(h)$ outputs require $d=\Omega(h^{1/7})$. A union of finitely many relations can be charged by adding degrees, via their product. [pcc:unverified]

For a single expression using $q$ binary field operations on the label and constants, both rational degrees are at most $2^q$ by induction. Thus $q\ge(\log_2 h)/3-O(1)$ for a positive fraction. With $n=\lceil\log_2 p\rceil$, routing a full $n$-bit result separately from every gate costs $\Omega(n^2)$ incident bits. This literal wiring exceeds the linear budget of [#8369](../p61_fixed_exponent_20261215/REPORT.md). Other ways to group operations are possible. [pcc:unverified]

The conclusion applies even to a large subset of the roots. It rules out a fixed-degree interval substitution for the original selector at growing sizes. It has no such implication for the [independently sampled polynomial alphabet](../p61_polynomial_labels_20261215/REPORT.md), an arbitrary bit predicate, or a network with existential variables whose projection is dense. [pcc:unverified]

## A finite consequence and the scope of the test

For a nonconstant fractional linear function $x=f(t)$, the lifted relation is irreducible with $a=2,b=1$. Indeed $t=f^{-1}(u+u^{-1})$ is a degree-two rational function of $u$. Each hit has exactly two reciprocal lifts on this same relation, so each pair of hits gives four lifted pairs. At $h=1024$ the shift bound on pairs of labels is
$$\left\lfloor K(2,1)/4\right\rfloor=\left\lfloor(108h^2)^{1/3}\right\rfloor=483,$$
since $48h^2/p<1$. [pcc:unverified]

Take $w\le H$ integer translates by $0,\ldots,w-1$ of the hit positions, of original size $s$. The translates lie in $H+w-1$ positions. Their occupancy counts sum to $ws$ and have sum of squares at most $ws+483w(w-1)$. Cauchy–Schwarz gives
$$ws^2\le (H+w-1)\big(s+483(w-1)\big).$$
At $(H,w)=(1024,17)$ this gives $s\le718$. At $(486,2)$ it gives $s\le485$. Thus no fractional linear map realizes either full list even in arbitrary order. For affine maps the exact spacing test is much sharper. [pcc:unverified]

### Reproduction

Run **sha256sum -c SHA256SUMS** and **./replay.sh** in this directory. The script uses Bash, GNU utilities, recent Rust, g++ with C++20, OpenSSL development files and the undefined-behavior sanitizer. Each of the six programs runs separately under a 2 GiB address-space cap and a 180-second timeout in each of two builds. Only deterministic public field calculations are involved. No S3, external input, benchmark or network service is needed. The [PDF build](render.sh) uses Inkscape, ImageMagick, Pandoc and pdfLaTeX with txfonts. [pcc:unverified]

The finite obstruction narrows one proposed route to evaluating seven-sum coefficients. It gives no lower bound on all possible algorithms. No endpoint, dependency system or cold discrete logarithm was timed here. The mathematical argument is proposed for review, with no formal certification. [pcc:unverified]
