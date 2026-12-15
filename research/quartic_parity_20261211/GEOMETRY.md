# Exactly two whole parity cases exclude the hyperelliptic locus

Take an ordinary absolutely simple two-prime orbit as in the [main statement](README.md). Its parity label is $ij=(a\bmod2,b\bmod2)$ with $c$ odd. The conclusion here is maximality for **ruling out hyperelliptic representatives using the mod-two characteristic polynomial**. It does not classify all polarizations in any isogeny class. [pcc:unverified]

## Branch points, including even cycles

For a hyperelliptic genus-three curve in odd characteristic the eight geometric branch points give the Galois module
$$
 J[2]=\ker\big(\mathbf F_2^8\xrightarrow{\sum}\mathbf F_2\big)/
             \langle(1,\ldots,1)\rangle .
$$
Indeed even subsets represent sums of the corresponding ramification points minus half the subset size times a hyperelliptic fiber. Complements give the same two-torsion class. This is the usual even-subset description of hyperelliptic two-torsion. Both one-dimensional factors removed from the permutation module are trivial. For cycle lengths $d_1,\ldots,d_s$ the quotient polynomial is therefore
$$
 \frac{\prod_i(T^{d_i}-1)}{(T-1)^2}
 \quad\text{in }\mathbf F_2[T].
$$
Multiplicativity along invariant subspaces suffices even when the permutation module is not semisimple. For $d=2^e m$, $m$ odd, the numerator factor contributes multiplicity $2^e$ at one. Since $F(1)$ is odd, $\sum_i 2^{v_2(d_i)}=2$. A single cycle contributing two cannot have length eight. Thus the only options are two odd cycles summing to eight.

| Parity | $F$ modulo two | Compatible cycle types | Conclusion |
|---|---|---|---|
|00|$\Phi_9=T^6+T^3+1$|none|Hyperelliptic descent impossible|
|01|$\Phi_3\Phi_5=T^6+T^4+T^3+T^2+1$|3 and 5|Compatible|
|10|$\Phi_3^3=T^6+T^5+T^3+T+1$|none|Hyperelliptic descent impossible|
|11|$\Phi_7=T^6+T^5+T^4+T^3+T^2+T+1$|1 and 7|Compatible|

In particular the exclusion of 10 requires no inference of the matrix order from the repeated factor. A semisimple action with characteristic polynomial $\Phi_3^3$ would also be excluded.

[branch.rs](branch.rs) represents the quotient by the images of $e_i+e_7$, $0\le i<6$. Adding the all-ones vector clears coordinate six. For each of the 40320 permutations it forms the induced matrix, expands $\det(TI+M)$ by subsets, and checks the cycle formula. It finds the first linear dependence among matrix powers and checks the exact action order. In characteristic two an invertible finite-order matrix is semisimple over the algebraic closure exactly when its order is odd. The [complete table](branch.txt) lists all 22 types, their multiplicities, characteristic and minimal polynomials (binary coefficients from degree six down to zero), orders and semisimplicity. The two compatible spectra are squarefree. There the characteristic polynomial determines the rational canonical form.

## From an orbit to a plane quartic

The [degree-drop test](SIMPLE.md) ensures absolute simplicity. Howe's theorem on ordinary isogeny classes in odd dimension gives a principally polarized member over the original finite field. It is geometrically indecomposable. The dimension-three Jacobian theorem over the algebraic closure gives a smooth genus-three curve with this polarized Jacobian. By arithmetic Torelli the curve descends to the field, with Jacobian equal to the chosen polarized variety up to a quadratic sign. See [L8's argument](https://github.com/isogeny-labs/crypto/blob/aa2026b73867915348cfce37a2408ecad1f1c78c/research/quartic_weil_family_20261211/DESCENT.md#2-principal-polarization-and-exclusion-of-the-hyperelliptic-locus) for the descent datum.

The sign does not change two-torsion, and reduction of the integral Tate characteristic polynomial gives the same polynomial for every representative, even across isogenies of even degree. Thus 00 and 10 force the descended curve to be nonhyperelliptic. Its canonical model is a smooth plane quartic over the ground field. Both possible Jacobian orders are prime. Different orbits have disjoint sets of possible Frobenius polynomials. Hence the certified orbit count is a lower bound for distinct realized field and plane-quartic Jacobian-polynomial pairs.

## Geometric controls for the other two parities

The [frozen search](witness.rs) found both of the following over $\mathbf F_5$. The table uses the actual curve sign. All checks use exact finite-field arithmetic. [pcc:unverified]

| Parity | Curve | $(N_1,N_2,N_3)$ | $(a,b,c)$ | $(F(1),F(-1))$ |
|---|---|---|---|---|
|11|$y^2=x^7+4x^3+x^2+2x+3$|$(5,19,137)$|$(-1,-3,7)$|$(89,127)$|
|01|$y^2=x^8+x^4+x^3+4x+1$|$(6,36,147)$|$(0,5,7)$|$(163,149)$|

The degree-seven polynomial has no monic factor of degree one through three, so is irreducible and infinity supplies the fixed branch point. The degree-eight polynomial has a cubic factor $x^3+4x^2+x+1$ and no linear or quadratic factor. The remaining quintic must therefore be irreducible. Both are squarefree and have the stated cycle types. The check counts points by square fibers, including one or two points at infinity, in degrees one through three using $X^2+2$ and $X^3+X+1$ for the extensions. Newton identities give the displayed coefficients. For each curve and its twist the independent order check uses
$$
 \#J(\mathbf F_p)=
 \binom{N_1+2}3+N_1(N_2-N_1)/2+(N_3-N_1)/3-pN_1 .
$$
The first three terms count effective degree-three divisors by closed point degrees. By Riemann–Roch exactly the $N_1$ classes $K_C-P$ have a projective line of sections instead of a single effective divisor. The twist replaces $N_j$ by $2(p^j+1)-N_j$ at odd $j$. Trial division verifies the orders. Both middle coefficients are units, and neither power test gives a degree drop.

In the 01 example the coefficient $a$ vanishes. This demonstrates why the nonzero-trace assumption must be handled explicitly. Both examples satisfy the arithmetic hypotheses and have hyperelliptic realizations. Thus neither remaining parity forces every realization to be nonhyperelliptic. These examples leave open whether a **different** principally polarized representative of the same sign orbit has a plane-quartic realization.

## A further point-count test

For a hyperelliptic double cover with $j$ rational branch points, $j\le N_1\le2(p+1)-j$ by counting fibers. Over a finite field the genus-zero quotient has a rational point and is a projective line. In the two compatible cases $j=0,1$ respectively. Since $N_1=p+1\pm a$, either sign requires $|a|\le p+1-j$. The [additional check](extra.txt) excludes zero extra orbits at 17. For $p\ge37$, $6\sqrt p\le p$ already, so this size test alone cannot improve the limiting constant. The same size constraint over higher extensions is eventually automatic even with eight branch points. Compatibility at two and these inequalities give no sufficiency criterion.
