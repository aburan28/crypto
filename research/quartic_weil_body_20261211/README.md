# Two prime orders over the full genus-three Weil region with Φ₉ parity

[Protocol](MODEL.md) · [Prime-counting proof](COUNT.md) · [Verification](CHECKS.md) · [Exact counts](finite.txt)

Removing the rounded-order constraint of [#7849](https://github.com/isogeny-labs/crypto/pull/7849) multiplies its asymptotic count by **$16384/45$** on the same field block. The factor is $32768/45$ relative to its same-bin subset. This measures how many more polynomial classes the enlarged region contains. It makes no claim of a computational speedup. [pcc:unverified]

## What is counted

For an odd prime $p$, count each integer triple once, using
$$
 F(T)=T^6+aT^5+bT^4+cT^3+pbT^2+p^2aT+p^3,\qquad
 h(z)=z^3+az^2+(b-3p)z+c-2pa.
$$
Require $a>0$ even, $b$ even, $c$ odd, $p\nmid c$, and three distinct roots of $h$ strictly in $(-2\sqrt p,2\sqrt p)$. Require both $r=F(1)$ and $t=F(-1)$ prime. Write $N_p$ for this count, without other order restrictions. Here $a$ is the coefficient of $T^5$, so the Frobenius trace is $-a$. Fields are counted separately.

## Theorem

Put $P=R^{1/3}$, $D=\log R$. Define
$$
 V=\frac{512}{45},\quad L_p=\frac{p+1}{\varphi(p+1)},\quad
 \mathfrak S=\prod_{\ell\ {\rm prime}}\left(1+\frac1{(\ell-1)^2}\right),
 \qquad M_p=\frac{V p^3 L_p}{36\log^2 p}.
$$
For any fixed $1\le u<v\le 2^{1/3}$ and $A>0$,
$$
 \sum_{uP\le p<vP}|N_p-M_p|\ll_A P^4D^{-A}. \tag{1}
$$
In particular, for every fixed $E,B>0$, $|N_p/M_p-1|\le D^{-B}$ except for $O_{B,E}(P D^{-E})$ prime fields. Each failure costs $\gg P^3D^{-2-B}$ in (1). Choose $A>E+B+2$. There are $\asymp P/D$ fields by the prime number theorem.

The block count is
$$
 \sum_{uP\le p<vP}N_p
 =\frac{V\mathfrak S}{36}\int_{uP}^{vP}\frac{s^3}{\log^3s}\,ds+O_A(P^4D^{-A})
 =\frac{128\mathfrak S}{15}\frac{v^4-u^4}{4}
  \frac{R^{4/3}}{\log^3 R}
 +O\left(\frac{R^{4/3}}{\log^4 R}\right). \tag{2}
$$
The expansion uses $A\ge4$. Including a closed upper endpoint costs $O(P^3)$. Taking $u=(5/4)^{1/3}$ and $v=(7/4)^{1/3}$ gives exactly the earlier field block. The ratio of the two integral coefficients is $1152V/36=32V$. The earlier positive-$a$ box lies inside this region by its alternating-sign test. Multiple admissible coefficients for a given first order are essential here.

**Dyadic order version.** Count all qualifying triples over **all** prime fields with $R\le r,t<2R$. Both equalities in (2) hold for this count with $u=1$, $v=2^{1/3}$. Its leading coefficient is $(32/15)(2^{4/3}-1)\mathfrak S$. No choice of a preferred order between $r,t$ enters.

The [counting argument](COUNT.md) is unconditional given the cited published or preprint theorems as stated. It uses a marginal variance estimate for individual primes with an explicit packing check. No random-sign or independence assumption is used. This is a written proof for review, with no formal certification.

## The coefficient volume

Set $A_0=a/\sqrt p$, $B_0=b/p$, $C_0=c/p^{3/2}$. The normalized cubic is
$$
 z^3+A_0z^2+(B_0-3)z+C_0-2A_0.
$$
Let $\mathcal W$ be its open region of three ordered roots $-2<x<y<z<2$ and $A_0>0$. The root-to-coefficient map is
$$
 A_0=-x-y-z,\qquad B_0=3+xy+xz+yz,\qquad C_0=2A_0-xyz .
$$
It is one-to-one on ordered triples. Differentiating and subtracting twice the first row from the third gives absolute determinant $(y-x)(z-x)(z-y)$. The involution $(x,y,z)\mapsto(-z,-y,-x)$ exchanges the two signs of $A_0$ and preserves volume. Trace zero is a plane of measure zero. With $s=z-x$ and $w=y-x$, integrating over the available interval for $x$ gives
$$
 |\mathcal W|=\frac12\int_0^4(4-s)\int_0^s ws(s-w)\,dw\,ds
 =\frac1{12}\int_0^4(4-s)s^4\,ds=\frac{512}{45}.
$$
As an independent check, take an $n$-point midpoint grid in each coordinate. The sum of $(j-i)(k-i)(k-j)$ for $0\le i<j<k<n$ is a polynomial in $n$ of degree at most six by three successive polynomial sums. Its sixth forward difference from the direct grid computation is 4, giving leading coefficient $4/6!$. Scaling three lengths and the determinant and halving by reflection gives $4^6(4/6!)/2=512/45$. Even grids have no trace-zero midpoint triple. The [Rust check](check.rs) obtains the determinant independently by exact coordinate differences since the map is affine in each variable separately.

**Boundary estimate.** The closed ordered-root simplex cut by $x+y+z\le0$ is compact. Its map is polynomial with bounded derivative, and is locally invertible in the interior by the determinant. The boundary of $\mathcal W$ is therefore contained in the images of finitely many bounded plane faces, including repeated roots, endpoint roots and trace zero. Covering each face by $O(\epsilon^{-2})$ squares of side $\epsilon$ puts the $\epsilon$-neighborhood of the image in that many balls of radius $O(\epsilon)$. Its volume is $O(\epsilon)$ for $0<\epsilon<1$. This avoids any uniform lower bound on root spacing.

The root formula gives $|a|\le6\sqrt p$, $|b|\le15p$, $|c|\le20p^{3/2}$. The parity lattice in normalized coordinates has cell volume $8/p^3$ and diameter $O(p^{-1/2})$. The boundary estimate gives $Vp^3/8+O(p^{5/2})$ triples before ordinarity and primality. Requiring positive $a$ excludes the trace-zero slice, which alone could contain $O(p^{5/2})$ triples. No absolute-simplicity assertion about that slice is needed.

## What the theorem implies geometrically

Here $F(T)=T^3 h(T+p/T)$. The root condition gives six nonreal Weil roots of absolute value $\sqrt p$. The reduction $T^6+T^3+1=\Phi_9(T)$ is separable and irreducible over $\mathbf F_2$ because 2 has order six modulo nine. This also rules out repeated roots and real endpoints for a Weil polynomial with this parity. The middle coefficient is a $p$-unit, so the Newton slopes are ordinary. As in [L8](https://github.com/isogeny-labs/crypto/blob/aa2026b73867915348cfce37a2408ecad1f1c78c/research/quartic_weil_family_20261211/README.md), the Honda–Tate local invariants vanish and the irreducible degree-six polynomial occurs with exponent one.

The [absolute-simplicity and descent argument](https://github.com/isogeny-labs/crypto/blob/aa2026b73867915348cfce37a2408ecad1f1c78c/research/quartic_weil_family_20261211/DESCENT.md) uses ordinarity, inertness at two, degree six and nonzero trace. None requires L8 rounding. Thus each class is absolutely simple. Howe's theorem for odd-dimensional ordinary classes supplies a principally polarized representative over the field. Geometric indecomposability and the dimension-three Jacobian theorem give a smooth genus-three curve over the algebraic closure. Arithmetic Torelli descends the curve over the original field with Jacobian polynomial either $F(T)$ or $F(-T)$. The sign acts trivially on two-torsion. Frobenius there has order nine, impossible for the action induced by a permutation of eight hyperelliptic branch points. The canonical model is therefore a smooth plane quartic.

For fixed $p$ the sets $\{F(T),F(-T)\}$ are disjoint across counted triples since $a>0$. Both possible orders are prime. Selecting one descended class per triple gives **at least** the count in (2) with its stated error as a lower bound on distinct realized field and Jacobian-polynomial pairs, on the interior field block or with both orders cut to the full dyadic block. The asymptotic equality is for the polynomial family with one positive-$a$ representative per sign orbit. No equation is selected, there is no assertion that both choices are realized, and no uniform weighting of curves or equations follows.

At a given $p$, fixing both ordered orders fixes $b$ by their sum and $(p^2+1)a+c$ by their difference. For $p>400$, the $c$ range has width at most $40p^{3/2}<2(p^2+1)$, hence fixes the even $a$ as well. At smaller fields the definition still counts triples. For a fixed **single** order of either sign, $p=s^{1/3}+O(\sqrt P)$ by Weil, then $a$ has $O(1)$ possibilities since the other terms are $O(P^2)$. The $c$ bound leaves $O(\sqrt P)$ possible $b$, each fixing $c$. The multiplicity per order over fields is $O(P)$ for each sign.

Consequently removing triples where either sign meets the common $O(R^{11/12})$ exceptional set of [#7841](https://github.com/isogeny-labs/crypto/blob/081330d80600fe92021db9722835f6e230e4fcda/research/quartic_prime_blocks_20261211/README.md) costs $O(R^{5/4})$, preserving the integral formula with every fixed log saving. The exceptional fraction for uniform triples is $O(R^{-1/12}\log^3R)$. Applications of that restricted result retain [all its model conditions](https://github.com/isogeny-labs/crypto/blob/db87ce7f48e95cb4d5586da5991858e5ac89cf70/research/quartic_two_prime_20261211/README.md#5-scope-of-the-lower-bound). This is an order-counting statement. It supplies no computational recovery result.
