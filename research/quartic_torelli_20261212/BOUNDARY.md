# Two changes at the small-mass boundary

The interior argument gains $1/11$ in the exponent. Two earlier boundary ranges require attention. We keep the tilted sieve itself. For very small mass we replace a worst-slice moment by a sum over traces. [pcc:unverified]

## 1. An averaged moment

Write the real cubic as $h(w)=w^3+a w^2+d w+e$ and its normalized roots as $x_i\in(-2,2)$. Put $A=a/\sqrt p$, $U=d/p$, $V=e/p^{3/2}$ and
$$
 J=\prod_{i<j}|x_i-x_j|,\qquad W=J\prod_i\sqrt{4-x_i^2}.
$$
The number of strict integral triples with $W\le t$, $0<t\le1$, is at most
$$
 O\left(p^3 t^{123/100}+p^{5/2}t^{277/250}
           +p^2\sqrt t+p^{3/2}\right).
 \tag{1}
$$
No parity or trace condition is imposed.

At fixed $A$, $x_3=-A-x_1-x_2$ and the coefficient area element is $J\,dx_1dx_2$ on the ordered root domain. Put $\rho=23/100$ and $s=11/4$ with conjugate $s'=11/7$. Applying Hölder to the integral of $W^{-1-\rho}$ in coefficient area gives factors from
$$
 \int J^{-s\rho}\,dx_1dx_2,\qquad
 \int\prod_i(4-x_i^2)^{-b}\,dx_1dx_2,\qquad
 b=(1+\rho)s'/2=1353/1400.
$$
The first integral is uniformly bounded. Translation by the all-equal point gives three distinct linear factors on a bounded disk. The radial exponent $3s\rho<2$ and each angular exponent $s\rho<1$.

For the second integral put $D(A)=\min_{v\in\{-6,-2,2,6\}}|A-v|$. Partition each root by its nearest endpoint and let $r_i$ be its distance to that endpoint. The constraint on the sum of the roots is a signed sum of the $r_i$ equal to a quantity of absolute value at least $D(A)$. At dyadic maximum distance of size $R$, solve for a maximizing coordinate. The Jacobian is one, its factor is $O(R^{-b})$, and the other two integrations cost $O(R^{2-2b})$ since $b<1$. Such a scale has $R\gg D(A)$. As $3b>2$, summation for $D(A)>0$ gives $O(1+D(A)^{-(3b-2)})$. Taking the Hölder root, the resulting slice area is at most
$$
 C t^{123/100}\big(1+D(A)^{-\kappa}\big),\qquad
 \kappa=(3b-2)7/11<1.
$$

Remove the nearest integer trace to each of the four singular values in trace units, including both choices in a tie. Among the other traces the displayed parenthesis sums to $O(\sqrt p)$ by comparison with $\sum_{j\ll\sqrt p}(j/\sqrt p)^{-\kappa}$. This avoids any Diophantine lower bound for the closest distance. On the boundedly many removed slices use the uniform $O(t^{277/250})$ area bound from [the earlier moment](https://github.com/isogeny-labs/crypto/blob/bc966e44f991ceff5504cb4a8fadc78ff56439d7/research/quartic_sieve_20261212/BOUNDARY.md) with excess $27/250$ and Hölder exponent six. Indeed $18(27/250)<2$, and Young's triple convolution with three $L^{3/2}$ norms requires $9(277/250)/10<1$.

For clarity the lattice rounding remains uniform. As a polynomial in $V$,
$$
 W^2=\operatorname{disc}(X^3+AX^2+UX+V)
       \big(4(U+4)^2-(V+4A)^2\big)
$$
has leading coefficient 27 and degree four. A vertical section has length $O(\sqrt t)$ by the four complex root disks. It has boundedly many intervals. Superlevel sets of this length as a function of $U$ have boundedly many intervals as well by fixed-format real quantifier elimination, expressing a length threshold via disjoint intervals. Layer cake in $U$ and interval counting in $V$ give at each trace $p^{5/2}$ times the area plus $O(p^{3/2}\sqrt t+p)$. Summing proves (1). At $t=p^{-89/100}$ the largest exponent is $3-(89/100)(123/100)=1.9053<2-1/11$. The earlier uniform estimate alone gives $3-(89/100)(277/250)>2-1/11$.

## 2. The two-center range

For fixed $\eta>0$ and $p^{-11/100}\le t\le1$, the count of strict triples with separable integral sextic, $W\le t$ and no hit through $p^\eta$ is
$$
 O_\eta\left(p^2t^{8/9}\log p\,(1+\log(1/t))^4\right).
 \tag{2}
$$
It suffices to test absence on the earlier progression. We use the [tilted box lemma](https://github.com/isogeny-labs/crypto/blob/9139e930614c5f2c6f11aadd15a3863b3ac7e99d/research/quartic_tilt_20261212/BOX.md), which permits $Q\ge p^{1/2}$. The [two-center proof](https://github.com/isogeny-labs/crypto/blob/9139e930614c5f2c6f11aadd15a3863b3ac7e99d/research/quartic_tilt_20261212/COVER.md) states only $t\ge p^{-1/12}$. We check the extension explicitly.

Use its notation after reflection to put the smaller gap first. Floor the gap, span and two endpoint distances at $r=t^2$, then round up dyadically to $g,s,L,R$. Write $A_0=\max(L,g)$, $B=\max(R,s)$, $C=\max(L,s)$, $M=\min(A_0,B)$, $d_0=\min(L,g)$ and $e_0=\min(R,s)$. The enlarged mass $W_*=g s^2 B\sqrt{L A_0 C R}$ is $O(t)$ even after flooring since any floored factor gives at least one factor $\sqrt r$. The original center count $O(M/g)$ is valid since $\sqrt p\,r\gg p^{0.28}$. Rounding the centers perturbs the normalized positions by $O(p^{-1/2})=o(r)$.

Take $Q=c p\sqrt{d_0gse_0}$ for a sufficiently small constant. Then $Q\gg p t^4\ge p^{0.56}$, enough for the box lemma. In units $\sqrt p,p,p^{3/2}$ the two cases are as follows.

* For $R\ge g$ translate to the first center and use widths $(e_0,gs,d_0gs)$. The middle width is adequate since $d_0 e_0\le gs$. The last-width squared ratio to $Q$ is $\gg p\,d_0gs/e_0\gg p r^3$. The determinant terms from the first times last and the middle squared are bounded after the small choice of $c$.
* For $R<g$ order $d_0gs,Rs^2$ as $D_1\le D_2$. Use the divided-difference shear between the two centers at separation comparable to $s\sqrt p$, with widths $(g,D_2/s,D_1)$. The middle width works by ordering. The last-width squared ratio is $\gg p s^2D_1/D_2\gg p r^3$ since $D_2\le gs^2$. The three determinant terms after removal of $p^{-2}$ are bounded by constants times $1/(gD_1),s^2/(D_1D_2),s^2/D_2^2$, each $O(s^2/(D_1D_2))$. Here $Q=c p\sqrt{D_1D_2}/s$.

In both cases $p r^3\ge p^{0.34}$ and the trace width is at least a constant times $\sqrt p\,r$. The cost per dyadic tuple after the center count and removal of $p^2\log p$ is $O(K)$ for $K=M s\sqrt{d_0gse_0}$. The exact ratio is
$$
 K/W_* = 1/(\max(A_0,B)\sqrt{BC}).
$$
Both $\max(A_0,B)$ and $\max(B,C)$ are comparable to one. Also $W_*\ll\min(B,C)^{9/2}$ by grouping the factors at the nearer endpoint. Hence $K\ll W_*^{8/9}$. Summing the four dyadic parameters proves (2). At $t=p^{-11/100}$, the saving $8(11/100)/9$ exceeds $1/11$. ∎
