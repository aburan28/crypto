# A shorter radius inside the displacement count

Let $G=\mathrm{Sp}_4(\mathbf R)$, $K=U(2)$ and $\Gamma=\mathrm{Sp}_4(\mathbf Z)$, with the [metric of #7957](https://github.com/isogeny-labs/crypto/blob/12518584035422c982cd13371a59e8ba2e3a9382/research/quartic_siegel_20261212/HODGE.md). Write $x=gK$ and use the truncated Siegel charts of [#7961](https://github.com/isogeny-labs/crypto/blob/ff4e4027fc29a687998943ec7eab71839613d490/research/quartic_angular_20261212/HARMONIC.md) with both simple root logs bounded above by $L\ge1$. Integrals below are summed over the fixed finite family of charts, with invariant measure. Let $I_c(R)$ integrate the number of **nonunipotent** elements of the principal subgroup $\Gamma(c)$ with $d(x,\gamma x)\le2R$. For $R\ge1$ we use
$$
\begin{aligned}
 I_1(R)&\ll (1+L)^2(1+R)^{1/2} e^{2\sqrt5 R},\\
 I_c(R)&\ll (1+L+R)^6 e^{2\sqrt5 R}c^{-\sqrt5}.
\end{aligned}
\tag{1}
$$
The first bound also counts all elements. In the second, the restriction to nonunipotents is important at very large $c$. [pcc:unverified]

## Ball volumes and unit returns

In Cartan coordinates $(s,t)$ with $s\ge t\ge0$ the distance is $2\sqrt{s^2+t^2}$ and the density is at most a constant times $\exp(4s+2t)$. Rotate the Euclidean variables so the linear form is $2\sqrt5$ times the first coordinate. At depth $v$ from the supporting line of the radius-$T/2$ disk a chord has length at most $2\sqrt{Tv}$. Integration in $v$ bounds the volume of the metric $T$-ball by
$$
 \ll (1+T)^{1/2} e^{\sqrt5 T}.
$$
A maximal one-separated net thus covers that ball by at most this many unit balls, by disjoint half-balls and homogeneity.

Within each unit ball, compare the orbit points to one of them by group differences. By [the local packing argument](https://github.com/isogeny-labs/crypto/blob/12518584035422c982cd13371a59e8ba2e3a9382/research/quartic_siegel_20261212/RETURNS.md) the displacement-two count is $O(\exp(4s'+2t'))$ in the Iwasawa coordinates $s',t'$ of the chart point. The positive root widths of the disjoint identity neighborhoods are shrunk by their expanding factors. The resulting reciprocal volume cancels the chart density. Integrating the two simple logs costs $O((1+L)^2)$. This proves the first bound.

## Arithmetic at a smaller displacement

For $\gamma\in\Gamma(c)$ set $A=\gamma-I$. The integer $\operatorname{tr} A$ is divisible by $c^2$, by expanding $\det(I+A)=1$, and $\det A$ by $c^4$. At displacement $\le2r$ the bounds on the first and second exterior powers give
$$
 |\operatorname{tr} A|\ll e^r,\qquad |\det A|\ll e^{\sqrt2 r}.
$$
Indeed these quantities can be computed on $g^{-1}\gamma g$, with the remaining exterior powers bounded by reciprocity. At $r=\log c$ and $c$ sufficiently large, both vanish. Reciprocity gives the polynomial $(X-1)^4$ since the trace is four and one is a root. Thus every such return is unipotent. Conversely any nonunipotent in the original count has $c\ll e^{R/2}$, by one of the two divisibilities. Bounded $c$ can use the first bound of (1).

For clarity, on these charts the integrated nonidentity unipotent counts at radius parameter $r$ are bounded as follows, with ranks taken on $\gamma-I$ over the rationals.

| Rank | Bound apart from $O((1+L+r)^4)$ |
|---|---|
| One | $c^{-2} e^{2r}$ |
| Two | $c^{-3} e^{(2+1/\sqrt2)r}$ |
| Three | $c^{-4} e^{(\sqrt5+1/10)r}$ |

These are the separate estimates **before** the common weakening in [#7957's unipotent proof](https://github.com/isogeny-labs/crypto/blob/12518584035422c982cd13371a59e8ba2e3a9382/research/quartic_siegel_20261212/UNIPOTENT.md). The first can be used without any polynomial loss. The charts map with bounded multiplicity into the shortest-vector truncation there with cutoff parameter $O(1+L)$. Integral conjugation preserves principal congruences. In rank two the plane unfolding has $E^2\sqrt D/c^3$ and $ED/c^3$ with $E=e^r$, $D=e^{\sqrt2 r}$. In rank three the two continuous variables and two simple-root sums give four reciprocal factors of $c$. Thus at $r=\log c$ all three entries are bounded, including the critical line term. Using only a common $c^{-1}$ estimate would fail here.

## Cover the outer ball

For large $c$ in the nonempty range take $r=\log c$, so $1\le r\le 2R$. Cover the ball of radius $2R-r+1$ about $x$ by a unit net. Its balls enlarged to radius $r$ cover the whole $2R$-ball. Indeed move any point on a radial geodesic toward $x$ by up to $r-1$ to reach the inner ball. The number of centers is
$$
 O\left((1+R)^{1/2}e^{2\sqrt5 R} c^{-\sqrt5}\right).
$$
For each center with an orbit point choose one representative $\gamma_0$. Every other representative in the same enlarged ball gives a distinct element $\gamma_0^{-1}\gamma\in\Gamma(c)$ moving the **original** point $x$ by at most $2r$. Thus the pointwise count is bounded by the number of centers times one plus the small nonidentity unipotent count, with the latter sum inside the multiplier. Integrate this inequality on the original charts. The preceding table proves the second inequality of (1). This argument needs no estimate on the cusp heights of the displaced net centers. ∎
