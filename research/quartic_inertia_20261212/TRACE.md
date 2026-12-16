# Finite trace and the fourteen-prime sieve

For a ground-field genus-three hyperelliptic curve let $X_q$ count the fixed projective lines of Frobenius on $q$-torsion. For $Z=\prod X_q^{e_q}$ with at most 28 distinct primes, $5<q\le p^{1/22}$ and $e_q=1,2$, write $\nu(Z)$ for the average over independent multiplier-$p$ cosets. Include the empty product. For every label twist $X_\sigma$ of $M_{0,8}$,
$$
 \sum_{x\in X_\sigma(\mathbf F_p)}Z(x)
 =p^5\nu(Z)+O\left(p^4\prod_q q^{4e_q-1}
                 +p^{7/2}\prod_q q^{5e_q}\right).
 \tag{1}
$$
The new exponents for the first error are three for a single line and seven for an ordered pair. [pcc:unverified]

## Trace review

Use [#7949's trace argument](https://github.com/isogeny-labs/crypto/blob/b8189f1a94029dfab28a5b3ae5511204334f063f/research/quartic_faces_20261212/README.md) in trivial angular type with [the weight bound](WEIGHTS.md). The top-degree term is unchanged. In the complex ordered model the integral level-two group gives independent finite symplectic images by choosing even transvection parameters by Chinese remaindering. In the finite-field model the invariant space contains the full-product invariants and dimensions agree by comparison. Thus the top projector is the uniform coset projector. The multiplier on arithmetic torsion is $p$ and the line character is unchanged by inversion.

The ordering twists do not require splitting the branch polynomial over the ground field. The projective transition on the labelled line is unique, the two lifts differ by central sign, and the finite-field genus-zero form splits. A rational branch orbit occurs on some permutation twist, and each twisted point determines at most one rational orbit. For a nonnegative sign-invariant function, twice the sum over all $8!$ twists bounds the sum over curve classes, allowing the two constant square classes. Over a finite extension each permutation twist splits, so weights and dimensions in the error estimate persist.

Now ordinary $H^1$ is pure of weight two, and its dimension and the weight-two part of $H^2$ cost $O(\prod q^{4e_q-1})$. By duality these are exactly the weight-eight contributions in compact degrees nine and eight. In compact degree eight all lower weights are at most seven, by integrality of the weights of these finite systems. Compact degrees at most seven already satisfy that bound by Deligne. Total Betti numbers are bounded by a constant times rank via [the fixed-open comparison](https://github.com/isogeny-labs/crypto/blob/749e80298a3b70a5a5404e7edaaa1eeddbc6b4df/research/quartic_torelli_20261212/COMPARISON.md). The normalized group order factors are all prime to $p$ in this range and $\prod n_6(q)^{e_q}\ll\prod q^{5e_q}$ for our fixed maximum number of primes. This proves (1) by the trace formula.

## Unweighted estimate

Set $H=\log p$, $Y=p^{3/22}$. For either [list](README.md) the number of ground-field hyperelliptic genus-three curve classes with separable integral sextic and no hit is
$$
 \boxed{\ll p^{5-3/22}H}.
 \tag{2}
$$
Use all squarefree $N\in[Y/2,Y]$ with fourteen factors in $[Y^{0.069},Y^{0.073}]$. Their largest possible prime exponent in $p$ is $219/22000<1/100$. All factors exceed five eventually. Thirteen factors at the shorter cutoff cannot reach the chosen power.

Write $M$ for the number of products. As in [the primary construction](https://github.com/isogeny-labs/crypto/blob/b8189f1a94029dfab28a5b3ae5511204334f063f/research/quartic_faces_20261212/README.md), $M\asymp Y/H$. Indeed choose thirteen distinct primes with exponents in $Y$ within $1/10000$ of $1/14$. At product $u$ their completing prime has exponent within $13/10000+O(1/\log Y)$ of $1/14$. It fits the full band and the prime number theorem gives $\gg Y/(uH)$ choices after excluding repetitions. The inner reciprocal sum is bounded below by a positive constant, repetitions have vanishing weight and multiplicities are bounded by $14!$. Leaving one prime for last and using the bounded reciprocal sum on the full band gives $O(Y/(dH))$ multiples of each proper divisor $d$, including one.

Since distinct members do not divide one another, the gcd sum over distinct ordered pairs is at most
$$
 \sum_{d\ \mathrm{proper}} d\,O(M/d)^2\ll M^2.
$$
Here the reciprocal sum over possible proper divisors is bounded by summing powers zero through thirteen of the full prime reciprocal sum. Adding the diagonal costs $\asymp MY\asymp M^2H$.

Identify products with prime sets. Extend $s_q=1-X_q$ and $X_q$ multiplicatively and take the nonnegative square
$$
 P=M^{-2}\sum_I X_I^2\left(\sum_{N\supseteq I}s_{N\setminus I}\right)^2
$$
over all subsets of members, including the empty set. Summing the unsquared terms with one $X_I$ gives $M$ by $s_q+X_q=1$. On a miss every band prime with positive line count divides the nonzero discriminant. A self-paired eigenvalue has even multiplicity by the symplectic pairing on generalized eigenspaces, and a simple rational eigenvalue otherwise yields a hit. The discriminant is $O(p^{15})$ and the lower band endpoint is a fixed positive power. Thus only boundedly many terms can contribute to the restored sum. Cauchy gives $P\gg1$.

The line moments on the multiplier coset are one and three by the orbits on lines and ordered pairs (equal, distinct orthogonal, nonorthogonal). Each orbit is preserved by similitudes. Unequal products in a square leave a centered singleton. For equal products each prime contributes either three or two. Therefore $\nu(P)=5^{14}/M$.

For each ordered pair the expanded absolute coefficient sum is bounded by a constant, including all shared subsets. Dropping prime occurrences only reduces the upper bounds. The first cost of (1) now multiplies to
$$
 \prod_{q\mid NN'}q^{4v_q(NN')-1}=(NN')^3 (N,N').
$$
The second costs at most $(NN')^5$. Applying (1) with exact mean before bounding the errors and summing over orderings gives
$$
 \ll p^5 H/Y + p^4Y^6H + p^{7/2}Y^{10}.
$$
The first and third powers in $p$ are $5-3/22$ and the middle one is smaller by $1/22$. This proves (2). At $Y=p^b$ the saving from this expression is $\min(b,1-6b,3/2-10b)$ up to logs, maximal at $3/22$. The old squared-gcd diagonal would give $1-7b$ for the middle saving. Further improvement at this stage needs an estimate below full rank in the lower-degree term or cancellation elsewhere. ∎
