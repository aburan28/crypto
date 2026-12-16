# A short-list tilted box

Use the [transformed Fourier argument](https://github.com/isogeny-labs/crypto/blob/9139e930614c5f2c6f11aadd15a3863b3ac7e99d/research/quartic_tilt_20261212/BOX.md) with the [two-center widths](https://github.com/isogeny-labs/crypto/blob/89df5f36dde68c901e4eec0f2d4a162281f2a31e/research/quartic_strips_20261212/BOX.md). For $p^{1/3}\le Q\le p$ take the monic cubic after integral translation, coefficients $(A',B',C')$ below the leading term and shear to $(A',B'+aA',C'+b'A')$. Assume $L_1\ge1$, $L_2',L_3'\ge Q$ and
$$
 Q^2\left(\frac1{L_1L_3'}+\frac{|a|}{L_2'L_3'}+\frac{|b'|}{(L_3')^2}+\frac1{(L_2')^2}\right)\le1 .
$$
Here the primes on the width symbols distinguish them from iterated logs. In a translated box of these widths the number of separable misses inside the Weil region for the [new list](README.md) is
$$
 \ll L_1 L_2' L_3' Q^{-1} H^{O(1)} .
$$
This is used only on a strict power gap. [pcc:unverified]

## Moduli

Use [the prime construction](PRODUCTS.md) at $Y=Q/10$, $d=1$ with $b$ in the upper bound for $\log Y/H$ replaced by one. Thus use $k_B=\lceil c_0^{-1}(L_2/L_3)(1+3/L_3)\rceil$. All primes fit, and we have $M=Q H^{-1-1/c_0+o(1)}$ squarefree moduli in $[Q/20,Q/10]$. The crude probability for any divisor $e$ is $\le H^{O(1)}/e$, giving $\sum_{q\ne r}(q,r)\le M^2 H^{O(1)}$ by the first moment.

At each prime $\ell$ sum the centered indicators of $h(t+p/t)=0$ over allowed $t$, subtracting $1/\ell$ per indicator. These sums are bounded by seven. On a miss they equal $-1+O(1/\ell)$ outside the prime divisors of the discriminant. Only $O(k_B)$ such divisors lie in the band. With $R=(Q/10)^{.9/k_B}$ the affected fraction times the maximum product is bounded by
$$
 7^{k_B} O(k_B)H^{O(1)}/R=o(1).
$$
The other products have common sign and magnitude $1+o(1)$ uniformly. The sum over moduli therefore has absolute value $\gg M$.

## Frequencies

The nonzero coefficients of a product at modulus $q$ have absolute value at most $2^{k_B}/q$ by the two preimages of each slope. Their numerators obey $(x+ay+b'z)z=y^2\bmod q$ with $z$ a unit. For a close pair at $q,r$ put $d=(q,r)$, $m=qr/d$ and write the centered difference as $(U,V,W)/m$ in the three reciprocal width windows. The determinant $(U+aV+b'W)W-V^2$ vanishes modulo $qr/d^2$ by reduction at $q/d,r/d$. Its absolute value is at most $m^2/Q^2<qr/d^2$, hence zero.

For equal denominators $V=W=0$ and the cone fixes the first numerator. Conversely $W=0$ implies equal denominators. These pairs cost $O(MQ^2)$. Otherwise $U'=U+aV+b'W$ and $W$ have bounds
$$
 X=(Q^2/d)(1/L_1+|a|/L_2'+|b'|/L_3'),\qquad Z=Q^2/(dL_3')
$$
with $\sqrt{XZ},Z\le Q/d$. If $U'=0$ there are $O(Z)$ triples. Otherwise the absolute values have a common squarefree part $s$ by $U'W=V^2$. Summing $4\sqrt{XZ}/s$ up to $Z$ gives $O((Q/d)\log Q)$ triples. The last two differences allow at most $d^2$ lifts by the cyclic difference map, then both first residues are forced. This gives $O(Q M^2 H^{O(1)})$ off the diagonal.

Apply the translated squared-sinc majorant of the linked proof. Divide by $M^2$ and multiply the pair count by $O(L_1 L_2'L_3' 4^{k_B}/Q^2)$. Since $1/M=Q^{-1}H^{O(1)}$ both terms give the asserted estimate.

## Mesh

At $T=p^{-.16656}$ take $\rho_0=T^2$. The exponents of $\sqrt p\,\rho_0$, $p\rho_0^3$ and $pT^4$ are $.16688,.00064,.33376$. The first two ensure rounding and final width in both branches of the two-center proof. The last gives $Q\gg pT^4>p^{1/3}$ eventually. That proof chooses $Q$ a small constant times $p\sqrt{dgse}$ in its gap variables and checks the determinant condition including the integral divided difference when $R<g$ in its notation. Its cost per scale divided by $p^2 H^{O(1)}$ is bounded by $W_*/(\max(A,B)\sqrt{BC})$. Since $\max(A,B),\max(B,C)\asymp1$ and $W_*\ll\min(T,\min(B,C)^{9/2})$, this is $O(T^{8/9})$. Summing four dyadic variables leaves $O(p^2 T^{8/9}H^{O(1)})$. ∎
