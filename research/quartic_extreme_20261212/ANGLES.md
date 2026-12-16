# A sharper angular estimate near the finite range

For a normalized Frobenius class on $\mathrm{USp}(6)$ write $x_i=2\cos(2\pi u_i)$ and let $W$ be as in [README.md](README.md). Put $H=\log p$. We show for $p^{-1/25}\le\tau\le1$ that the number of missed ground-field genus-three hyperelliptic curve classes with separable integral sextic and $W\le\tau$ is
$$
 \ll p^{5-1/7}H\,\tau^{11/9}.
 \tag{1}
$$
A miss refers to either full odd-prime list. [pcc:unverified]

## Kernel at the critical mean

Use [#7950's two-part construction](https://github.com/isogeny-labs/crypto/blob/711dd63d1876ed7369e5df58c75fd753626cd335/research/quartic_inertia_20261212/ANGLES.md) with
$$
 \delta_0=\tau^{7/9},\qquad \sigma=\tau^{17/27}.
$$
For the nine positive $C_3$ roots put $d_\alpha=\|\alpha\cdot u\|$, distance modulo one. The Weyl density is $W^2/48$ in the torus variables. The coefficient Jacobian of the normalized monic real cubic is $(2\pi)^3 W$ with bounded generic multiplicity. Therefore the [sharp continuous volume estimate of #7961](https://github.com/isogeny-labs/crypto/blob/ff4e4027fc29a687998943ec7eab71839613d490/research/quartic_angular_20261212/SMALL.md) gives
$$
 \mu(W\le C\tau)\ll \tau\cdot\tau^{4/3}=\tau^{7/3}
$$
for Haar probability $\mu$ and fixed $C$. This argument does not require a finite negative moment at its critical exponent.

For clarity we give the smoothing details. At width $v$ take the circle probability density
$$
 K_n(z)=\frac{|\sum_{j=0}^{n-1}e^{2\pi i jz}|^4}{(2n^3+n)/3},
 \qquad n=\lceil10/v\rceil .
$$
Use independent copies for a vector. For maximum circle distance $r$ from zero in one or three coordinates, $\Pr(r>v)\le9/1600$ and $\Pr(r>h)\ll v^2/h^2$ by the chordal second moment in the cited construction.

* For strips use the sum over roots of $2\Pr(\|\alpha\cdot u-Z\|\le2\delta_0)^2$ with one-coordinate width $\delta_0$. It is at least one when any $d_\alpha\le\delta_0$. Beyond $4\delta_0$ each summand is $O((\delta_0/d_\alpha)^4)$. The root pushes flat torus measure to flat circle measure, and $W^2\ll d_\alpha^2$. The Haar cost is $O(\delta_0^3)$.
* Put $S=\{W\le\tau,\ \min d_\alpha\ge\delta_0\}$ and let $S_h$ denote its max-distance $h$ neighborhood. Use $2\Pr(u-Z\in S_\sigma)^3$ with three-coordinate width $\sigma$. This dominates one on $S$. For $u$ within $h$ of $y\in S$, factors with $d_\alpha(y)>4h$ increase by at most a constant ratio. With no closer factors use the critical Haar bound. With exactly one, $W(u)\ll\tau h/\delta_0$. With two or more, $W(u)\ll h^2$. In the latter two cases the point is in strips of flat volume $O(h)$. Thus
$$
 \mu(S_h)\ll\tau^{7/3}+\tau^2 h^3/\delta_0^2+h^5.
$$
On the inner neighborhood use boundedness. Summing dyadic bands with the cubed probability tail $O((\sigma/h)^6)$ costs $O(\tau^{7/3}+\tau^2\sigma^3/\delta_0^2+\sigma^5)=O(\tau^{7/3})$. The central term has exactly the required exponent.

Both polynomials are bounded by absolute constants and Weyl invariant. Sum and average over the common sign to obtain a nonnegative central-even majorant. The sign preserves $W$. Write $c_\lambda$ for character coefficients, $D_\lambda$ for dimension, and $N_\lambda=1+|\lambda|$ as in [#7961](https://github.com/isogeny-labs/crypto/blob/ff4e4027fc29a687998943ec7eab71839613d490/research/quartic_angular_20261212/SUPPORT.md).

## Character costs

The coefficient Euclidean norm for either part is $O(\tau^{7/6})$ by boundedness and character orthogonality. For the strips the Weyl denominator puts the possible shifted indices on lines $w(3,2,1)+j\alpha$ with $|j|\ll\delta_0^{-1}$. At most seven dimension factors grow along any such line since each root is perpendicular to at least two positive roots. Thus the sum of squared dimensions is $O(\delta_0^{-15})$. For the core there are $O(\sigma^{-3})$ shifted indices and at most nine growing factors each, giving $O(\sigma^{-21})$. Cauchy and the corresponding highest-weight bounds give the following exponents $e$ for costs $O(\tau^{-e})$.

| Sum | Strips | Core | Joint bound |
|---|---:|---:|---:|
| $\sum \lvert c_\lambda\rvert D_\lambda$ | $14/3$ | $49/9$ | $49/9$ |
| $\sum \lvert c_\lambda\rvert D_\lambda N_\lambda^6$ | $28/3$ | $83/9$ | $28/3$ |

In particular the two maxima come from different parts.

## The near sieve

Use [#7961's angular trace and fifteen-prime square](https://github.com/isogeny-labs/crypto/blob/ff4e4027fc29a687998943ec7eab71839613d490/research/quartic_angular_20261212/SIEVE.md) with
$$
 Y=p^{1/7}\tau^{10/9}.
$$
The exponent in $p$ lies between $1/7-10/225>0$ and $1/7$. The entire band $[0.064,0.069]$ in powers of $Y$ fits both lists. The family has size $\asymp Y/H$ and the nonnegative square dominates misses with nonzero integral discriminant up to a constant. Its mean is $5^{15}$ divided by the family size. For ordered products $m,n$ the three error multipliers before angular summation are bounded respectively by
$$
 (mn)^3(m,n),\quad (mn)^{19/4}(m,n)^{1/4},\quad (mn)^5 .
$$
The first gcd has mean $O(H)$ including the diagonal, and the fourth-root gcd has bounded mean. We use only the uniform algebraic trace of #7961 here, retaining the sixth power solely on normalized weight seven. In particular no finite-only improvement from #7964 is transferred to a growing representation.

Taking the exact mean before absolute error bounds gives
$$
 \ll p^5 H\tau^{7/3}/Y
 +p^4 H\tau^{-49/9}Y^6
 +p^{7/2}\tau^{-28/3}Y^{19/2}
 +p^3\tau^{-49/9}Y^{10}.
$$
At the displayed choice of $Y$, the first three terms have the same power $p^{5-1/7}$ and factor $\tau^{11/9}$. The last has smaller power and factor $\tau^{17/3}$. This proves (1). The common slope after division by class mass is $2/9$. Larger or smaller exponents of $\tau$ in $Y$ worsen the mean or the weight-eight cost respectively for these estimates. ∎
