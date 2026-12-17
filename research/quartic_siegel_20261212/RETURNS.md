# Averaging harmonic evaluations over the labels

For each squarefree $M$ with at most thirty prime factors $q>5$ let
$$
 \Omega=\prod_{q\mid M}\mathbf P(\mathbf F_q^2\oplus\mathbf F_q^4)^{e_q},
 \quad e_q\in\{1,2\},\quad d=|\Omega|.
$$
The group $\Gamma=\mathrm{Sp}_4(\mathbf Z)$ acts on the second block only. On the possibly disconnected $d$-sheeted cover of $\Gamma(4)\backslash G/K$ associated to this action, the dimension of square-integrable harmonic two-forms is
$$
 \ll_\delta d M^{-\delta},\qquad
 0<\delta<\frac{2}{\sqrt2(1+2\sqrt5)}.
 \tag{1}
$$
In particular take $\delta=1/4$. The empty level and bounded levels can be absorbed. [pcc:unverified]

## Local count and the integral

By [the analytic estimates](HODGE.md) each form has at least half its squared norm on finitely many translates of a standard Siegel set truncated at simple root logs $u,v\le C\log(2M)$. The sets have bounded overlap on the fixed base. In these charts the shortest vector of $g^{-1}\mathbf Z^4$ is at least $e^{-L}$ with $L=C'\log(2M)$, by the bounds on $n,a$ and integrality of the translating matrices.

At the lift of $gK$ labelled by $i\in\Omega$, the squared evaluation norm for a global unit form is at most
$$
 C e^{-R/\sqrt2}
 \sum_{\gamma\in\Gamma(4),\,\gamma i=i}
 \mathbf1_{d(gK,\gamma gK)\le2R},\quad R\ge1.
$$
Indeed integrate the lifted norm over the radius-$R$ ball as in [HODGE.md](HODGE.md). In a fiber above any point of the cover, differences from one representative in that ball give distinct stabilizer elements moving the center by at most $2R$. For any orthonormal family the sum of squared evaluations costs at most fifteen times this bound by the dimension of the evaluation space. Integrate and sum over sheets. After division by $d$ the identity costs bounded volume. For the rest use the fixed fraction of labels of each returning matrix. We may enlarge to $\Gamma$ and integrate over the truncated base there with bounded multiplicity, since fixed fractions are conjugation invariant under $\Gamma$.

## All returns before the label weight

In the coordinates of [UNIPOTENT.md](UNIPOTENT.md) put $\Delta=e^{4s+2t}$, where the simple root logs $u,v$ are bounded below by a fixed negative constant. At $g=na k$ with $n$ bounded, the number of integral matrices in the group moving $gK$ by at most two is $O(\Delta)$. Here are details of the packing. For the conjugated lattice $g^{-1}\Gamma g$ take a small identity neighborhood $V$ with $gVg^{-1}$ contained in a fixed neighborhood whose quotient by itself meets $\Gamma$ only in $1$. After removing $k$, take the product of negative root, diagonal and positive root coordinates in a local product chart. All widths are a fixed small constant except that each positive root width is multiplied by $\min(1,e^{-\alpha(\log a)})$. Both the original and conjugated coordinates remain small by the root action and bounded $n$. Thus $V$ has volume $\gg\Delta^{-1}$ and its lattice translates are disjoint. The displacement-two region times $V$ is contained in a fixed compact set.

Cover the ball of radius $2R$ by $O((1+R)^2 e^{2\sqrt5 R})$ unit balls using a separated net and Cartan density (distance $2\sqrt{s^2+t^2}$ in the chamber). Within each, compare to one orbit point and apply the preceding count. Integrating over the truncated charts cancels $\Delta$ against Haar density. Thus the unweighted integral is
$$
 \ll (1+L+R)^4 e^{2\sqrt5 R}.
$$

## Trace, determinant and three exceptional cases

For $\gamma\ne1$ write $A=\gamma-1$ on the four-space and
$$
 m=\prod_{\operatorname{rank}_q A=0}q,\qquad
 b=\prod_{\operatorname{rank}_q A\le1}q
$$
over $q\mid M$. The fraction fixed is at most $C mb/M^2$. The eigenvalue one on the six-space has multiplicity in the eigenspace equal to $6-\operatorname{rank}_q A$, every other eigenspace has dimension at most four and only rational eigenlines count. Ordered repetition only decreases the fraction. All constants raised to the number of primes stay bounded.

1. If $\operatorname{tr} A\ne0$, then $mb\mid\operatorname{tr} A$. At a rank-one prime the reciprocal characteristic polynomial forces all eigenvalues of $\gamma$ to equal one. At a rank-zero prime expand $\det(1+A)=1$ modulo $q^2$. Hence $mb\ll e^R$ by the Cartan bound on the real conjugate.
2. If $\operatorname{tr} A=0$ and $\det A\ne0$, then $(mb)^2\mid\det A$ by the local ranks. The exterior powers of the conjugated $\gamma$ have norms at most $1,E,D,E,1$ in order as in [UNIPOTENT.md](UNIPOTENT.md). Expanding the determinant gives $mb\ll e^{R/\sqrt2}$.
3. If both vanish, the reciprocal quartic of trace four with a root one is $(X-1)^4$. Use the weaker fraction $Cm/M$ for these nontrivial unipotents. Sum (1) of [UNIPOTENT.md](UNIPOTENT.md) over $m\mid M$, allowing all elements congruent to the identity modulo that divisor. The factor $m$ cancels and the divisor count is bounded.

It follows that the harmonic dimension divided by $d$ is at most
$$
 C e^{-R/\sqrt2}\left\{1+(1+L+R)^4
 \left(\frac{e^{(2\sqrt5+1)R}}{M^2}
       +\frac{e^{(2+1/\sqrt2)R}}{M}\right)\right\}.
$$
Set $R=\sqrt2\,\delta\log M$. Both errors inside braces are bounded since $2+1/\sqrt2<(1+2\sqrt5)/2$. For $1/4$ the choice is $(\log M)/\sqrt8$. This proves (1). A single fixed-line power on all nonidentity returns would leave $e^{2\sqrt5 R}/M$ growing at this radius. ∎
