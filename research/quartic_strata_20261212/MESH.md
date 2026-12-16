# Keeping the modulus for one isolated short root

Use the depths and the cluster definition of [ANGLES.md](ANGLES.md). At each $t=\alpha,\theta,\gamma$ cover a subset of $W\le p^{-t}$, with floor $\rho=p^{-2t}$. The [two-center construction](https://github.com/isogeny-labs/crypto/blob/cd65937373ca854e17b34294647069f8dbbf64ff/research/quartic_slots_20261212/BOX.md) and the [layer bound](https://github.com/isogeny-labs/crypto/blob/a69e4a48e8f29b1fe32931eb8ff1cd2342fc2fd7/research/quartic_layers_20261212/LAYERS.md) use the following notation. [pcc:unverified]

After reflection to put the short gap first, let $j,s,l,r$ denote the short gap, span and distances to the left and right endpoints, floored then rounded up dyadically. The reflection preserves the mass and existence of a hit. Define
$$
 A=\max(l,j),\quad B_1=\max(r,s),\quad C_1=\max(l,s),
 \quad M=\min(A,B_1),\quad d=\min(l,j),\quad e=\min(r,s),
$$
$$
 x=\sqrt{djse},\quad K=Msx,\quad Q=cpx,\quad
 R=Q^{3/(3-u)},\quad \delta=\frac{2u}{3-u}.
$$
Here $c>0$ is a sufficiently small fixed constant. Recall the [cancellation](https://github.com/isogeny-labs/crypto/blob/a69e4a48e8f29b1fe32931eb8ff1cd2342fc2fd7/research/quartic_layers_20261212/MESH.md)
$$
 W_*=js^2 B_1\sqrt{l A C_1 r}\ll p^{-t},
 \qquad K/W_*=\frac{1}{\max(A,B_1)\sqrt{B_1 C_1}}.
$$
With no floor active the gap product is comparable to $js^2$ and the six endpoint distances to $l,A,C_1,B_1,B_1,r$. A floored gap contributes $O(\rho)$ or a floored endpoint $O(\sqrt\rho)$ to the product. Both $\max(A,B_1)$ and $\max(B_1,C_1)$ are comparable to one. The bound $W_*\ll\min(B_1,C_1)^{9/2}$ follows by using $r,s,j\le B_1$ or $l,s,j,A\le C_1$. Consequently
$$
 x^2\le K\ll p^{-8t/9},
$$
where $x\le js\le Ms$. For nonclustered triples we also have $\min(B_1,C_1)\ge p^{-w}$, so $K\ll p^{-t+w/2}$.

## Validity down to the new floor

For each tuple there are $O(M/j)$ [centers](https://github.com/isogeny-labs/crypto/blob/cd65937373ca854e17b34294647069f8dbbf64ff/research/quartic_slots_20261212/BOX.md) with the trace interval retaining its offset. The endpoint rounding error $O(p^{-1/2})$ is $o(\rho)$ since $1/2-2\gamma=.0404$. In particular the integral step at the short gap is available. Let the three widths $L_i$ be the following normalized widths times $\sqrt p,p,p^{3/2}$ respectively. For the shear coefficients $a,b'$ the determinant condition is
$$
 Q^2\left(\frac1{L_1L_3}+\frac{|a|}{L_2L_3}+\frac{|b'|}{L_3^2}+\frac1{L_2^2}\right)\le 1.
$$

* For $r\ge j$ use $(e,js,djs)$ with no shear. The product of the outer normalized widths is $x^2$, and $(js)^2\ge x^2$ by $de\le js$. This gives the determinant bound and $L_2\ge Q$. Also $L_3^2/Q^2\gg p\,djs/e\ge p\rho^2$.
* For $r<j$ write $D_1\le D_2$ for the two values $djs,rs^2$. The floored span cannot be minimal in this case. Use the translation to the smaller evaluation and the integral divided difference between centers separated by $\asymp s\sqrt p$. Then $|a|\asymp s\sqrt p$, $b'=0$ and the widths are $(j,D_2/s,D_1)$. Here $D_1D_2=s^2 x^2$ and $D_2\le js^2$. Thus $x^2\le jD_1$, $x^2s^2=D_1D_2\le D_2^2$, giving all determinant terms and $L_2\ge Q$. We also have $L_3^2/Q^2\gg ps^2D_1/D_2\ge pD_1/j\ge p\rho^2$ since both evaluations are at least $\rho js$ in scale.

Uniformly $Q\ge cp\rho^2\ge cp^{.0808}>p^{.08}$ eventually. Also $Q\ll p^{1-4\alpha/9}$, so $R\le p$ since $(1-4\alpha/9)3/(3-u)<1$ throughout. For horizontal differences
$$
 R/Q\le p^{10/251}<p^{.0404}\le\sqrt p\,\rho\le L_1,
 \qquad R\le L_1 L_2.
$$
The numerical lower cutoff on $Q$ in the linked layer proof can be reduced here. It uses sampling at $R$, with $p^{1/70000}\le R\le p$ as required in [COUNT.md](COUNT.md), and divisor bounds for nonzero integers of polynomial height. More explicitly, for moduli $q_1,q_2\in[R/2,R]$, $d_0=(q_1,q_2)$, $m=q_1 q_2/d_0$, the determinant layers have $|n|\le(R/Q)^2$. On a nonzero layer the common lift divisor $f$ satisfies $f^2\mid n$, hence $f\le R/Q\le 2m/Q$. The middle-entry count $O(m/(f Q))$ therefore includes zero. The signed factorization or the zero-product alternative then costs at most $\mathcal E R^2/Q$ per layer after lifts, as does the homogeneous nonhorizontal layer. The equal-denominator horizontal term uses precisely $R\le L_1L_2$ above. No comparison to $p^{.15}$ remains.

## Three applications

Summing $L_1 L_2 L_3/Q$ over the centers gives $O(p^2K)$ in both branches since the product of normalized widths is $jsx^2$. Apply the two layer terms $(R/Q)^2/Q$ and $R^{-1+u}$, both equal to $Q^{-1+\delta}$. Thus each tuple costs at most $\mathcal E p^2 K Q^\delta$.

1. At $t=\alpha$ count only nonclustered triples outside the first angular cover in its band. By the isolated-root conclusion $l,r,s\gg p^{-2b}$ with $b=.005$. Thus $Ms\gg p^{-4b}$ and $x=K/(Ms)\ll p^{4b}K$. For $k=\alpha-w/2$ the resulting saving is
$$
 S_I=k-\delta(1-k+4b).
$$
2. At $t=\theta$ count nonclustered triples down to $p^{-\gamma}$. Using $x^2\le K$ gives saving $S(\theta-w/2)$ where $S(d_0)=d_0(1+\delta/2)-\delta$.
3. At $t=\gamma$ count every shape with $W\le p^{-\gamma}$, giving $S(8\gamma/9)$.

We only use a box for a tuple admitting a relevant triple, then enlarge to the whole box. Thus no statistical independence between the angular conditions and the box sieve is required. These direct polynomial bounds incur no further class division. The four dyadic sums are absorbed in $\mathcal E$.

At nine using $S(\alpha)$ even without the cluster loss would miss $B$. The isolated estimate instead clears the affine upper bound for $B$ by more than $.0015$ there. At eight the deep estimate falls short of $B$ by over $.00488$ and the coarse sufficient comparison $u/(3-u)<1/2-2\gamma$ also fails. This diagnoses the present bounds only. ∎
