# Small auxiliary primes from a sparse Fourier spectrum

This lemma is about a coefficient box. It does not require a prime-values conjecture or a bound for least splitting primes in individual number fields. [pcc:unverified]

**Lemma.** Fix $\eta>0$. Among the integral triples in
$$
 |a|\le 6\sqrt p,\qquad |d|\le18p,\qquad |e|\le32p^{3/2}
$$
with $h(X)=X^3+aX^2+dX+e$ and $F(T)=T^3h(T+p/T)$ separable, at most $O_{\eta,\epsilon}(p^{2+\epsilon})$ lack a prime $\ell\le p^\eta$, $\ell\equiv1\bmod4$, $\ell\ne p$, for which $F$ has a simple nonzero root $t$ with $t^2\ne p\bmod\ell$. In fact a fixed log power in place of $p^\epsilon$ suffices for fixed $\eta$. The change from reciprocal coefficients is $d=b-3p,\ e=c-2pa$. This integral shear is essential to the simple frequency formula.

## 1. Amplifier

Fix an integer $k\ge2$ with $1/k<\eta$. Put $X=(p/10)^{1/k}$. Let $\mathcal L$ be the primes in $[X/2,X]$ congruent to one modulo four. The prime number theorem for the fixed progression gives $M=|\mathcal L|\asymp_k X/\log p$. Work at sufficiently large $p$. Use all squarefree products $q$ of exactly $k$ members, a set $\mathcal Q$ of size $\asymp_k p/(\log p)^k$, each satisfying $p/(10\cdot 2^k)\le q\le p/10$.

Let $T_\ell$ be all nonzero residues $t$ with $t^2\ne p$, put $w_t=t+p/t$ in the residue field, and set
$$
 f_\ell(a,d,e)=\sum_{t\in T_\ell}
 \left({\bf1}_{h(w_t)=0}-\frac1\ell\right),\qquad
 S=\sum_{q\in\mathcal Q}\prod_{\ell\mid q} f_\ell.
$$
On an exceptional triple every $\ell$ not dividing $\operatorname{disc}(F)$ contributes exactly $-|T_\ell|/\ell$. There are $O_k(1)$ discriminant primes in the interval, since the discriminant is a nonzero integer polynomially bounded in $p$. Always $|f_\ell|\le 7$ by the monic sextic. Products avoiding those primes have the same sign and magnitude at least $2^{-k}$ for large $p$. The remaining products number $O_k(M^{k-1})$. Hence $|S|\gg_k|\mathcal Q|$ on the entire exceptional set.

Write $e_\ell(x)=\exp(2\pi i x/\ell)$. Orthogonality gives
$$
 f_\ell=\ell^{-1}\sum_{t\in T_\ell}\sum_{u\ne0}
 e_\ell(uw_t^3)\,e_\ell(u(w_t^2 a+w_t d+e)).
$$
A given frequency fixes $u$ and $w_t$, hence has at most two contributing roots. By CRT each product has coefficients bounded by $2^k/q$ and support contained in
$$
 \mathcal C_q=\{(x,y,z)/q\bmod1:\ z\in(\mathbf Z/q)^\times,\ xz=y^2\bmod q\}.
$$
CRT rescales the local triples by units, preserving both conditions. The last coordinate is reduced, so different denominators give disjoint supports.

## 2. Close pairs on the cone

Count ordered pairs of frequencies in the union of these cones with distances modulo one coordinatewise at most
$$
 p^{-1/2},\quad p^{-1},\quad p^{-3/2}.
$$
We claim there are $O(p^3\log^2 p)$, with an absolute constant if all denominators up to $p/10$ are allowed.

Fix denominators $q,r$, write $g=(q,r)$ and $m=qr/g$. Represent the difference by $(A,B,C)/m$ using centered residues. Reducing modulo $q/g$ leaves a multiple of the first cone vector. Modulo $r/g$ it leaves a multiple of the second. These moduli are coprime, so
$$
 AC-B^2\equiv0\bmod qr/g^2,\qquad
 |AC-B^2|\le 2m^2/p^2 < qr/g^2.
$$
This forces **integer equality**. If $C=0$, equality of reduced last coordinates gives $q=r$ and identical $z$. The middle distance then forces identical $y$ since $q<p$. The cone determines $x$. These diagonal pairs contribute at most $\sum_{q\le p/10}q^2=O(p^3)$.

For $C\ne0$ put $U=p^{3/2}/g$ and $V=p^{1/2}/g$. These bound $|A|,|C|$ respectively. If $V<1$ there are no such pairs. For $A=0$ we have $B=0$ and $O(V)$ choices. Otherwise $|A|$ and $|C|$ have a common squarefree part $s$, hence there are at most
$$
 4\sum_{s\le V}\sqrt{U/s}\sqrt{V/s}\ll (p/g)\log(2p)
$$
choices, including signs. For each fixed difference the last coordinates have at most $g$ lifts to a pair modulo $q,r$, since the difference map on the two cyclic groups has kernel of size $g$. Likewise for the middle coordinates. Each first coordinate is determined by its own cone relation and the invertible last coordinate. Thus there are at most $g^2$ lifts. Summing over at most $(p/g)^2$ denominator pairs for each $g$ proves the claim, including repeated factors between denominators.

## 3. Second moment

For clarity a positive majorant is enough. For a coordinate of scale $L$ use the square of $\sin(\pi x/(100L))/(\pi x/(100L))$ with continuous value at zero. On $|x|\le32L$ this is bounded below by a positive constant. Its Fourier transform is triangular, bounded by $100L$ and supported in $[-1/(100L),1/(100L)]$. Take the product for $L=\sqrt p,p,p^{3/2}$ and multiply by a fixed constant. Expanding the square and applying Poisson summation coordinatewise (or periodizing the triangular Fourier transform) bounds the box sum by
$$
 \sum_{\rm box}|S|^2
 \ll_k p^3\,p^{-2}\,\#\{\text{close pairs}\}
 \ll_k p^4\log^2 p.
$$
Here $p^3$ is the product of the three scales and $p^{-2}$ bounds the product of two coefficient magnitudes up to a $k$-dependent constant. Dividing by the squared lower bound on $|S|$ gives $O_k(p^2(\log p)^{2k+2})$. The lemma follows. ∎

## Finite controls

[frequencies.rs](frequencies.rs) compares every histogram of character exponents with the predicted coefficients at 5 and 13 for every nonzero field residue. For prime modulus equality modulo the cyclotomic polynomial is equality of all coefficient differences to a common constant. It then counts pairs both by slopes and by solving the last and middle difference congruences. The [transcript](frequencies.txt) includes the original grids, [extra off-diagonal cases](PAIRS.md) and a deliberately too-wide window. These test arithmetic identities only.
