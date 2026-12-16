# Ten primary primes on the unchanged lists

Set $H=\log p$ and $p^{-11/100}\le\tau\le1$. For either [prime list](README.md) the number of ground-field genus-three hyperelliptic curve classes with separable integral Frobenius polynomial, no hit and $W\le\tau$ is
$$
 \ll p^{5-1/11}\tau^{14/11} H^{5/11}.
 \tag{1}
$$
At $\tau=1$ the mass restriction may be omitted. We use the [descending upper-tail sum of #7939](https://github.com/isogeny-labs/crypto/blob/393ffd52be872b8430b682c1fa319bbc8f45e33c/research/quartic_rotations_20261212/SIEVE.md), with a different product size, twice the number of primary primes, and [the full-family trace estimate](TRACE.md). [pcc:unverified]

## Ranges and number of terms

Take
$$
 Y=p^{1/11}\tau^{8/11}H^{1/22},\qquad
 Z=p^{1/100000},\qquad R=p^{1/10000}.
$$
For $q_0\le x\le Z$ with fixed $q_0>5$ use all primes in $(x,Z]$, denoted $\mathcal Q_x$. Take squarefree $d\le R$ on this set, including one, and $a_d=2^{-\omega(d)}$. Then
$$
 \sum_d a_d/d\asymp G_x=\prod_{q\in\mathcal Q_x}(1+1/(2q))
 \asymp(H/\log x)^{1/2}.
$$
This follows by Mertens and truncation. Under the full product measure the mean of $\log d$ is $\sum_{q\in\mathcal Q_x}\log q/(2q+1)\le(1/2+o(1))\log Z$, so Markov retains a bounded proportion below $R$.

Allow $Y/Z^{9/10}\le B\le Y$. For each $d$, put $J=\lfloor\log_2(B/d)\rfloor$. Choose nine integer indices within $J/10000$ of
$$
 (91,93,95,97,99,101,103,105,107)J/1000
$$
respectively, with a tenth making their sum $J$. The tenth lies between $0.1081J$ and $0.1099J$. These are strictly increasing. For each choice form $T$ by taking one prime from each dyadic interval $(2^{j-1},2^j]$. Write $\mathcal T_d$ for the collection of these sets. The following checks are uniform in $B,d,\tau$.

* The exponent of $B/d$ is at least $h=1/11-(8/11)(11/100)-1/10000-9/1000000$. Thus every primary prime exceeds $p^{0.09h}>Z$ eventually.
* The highest prime is at most $Y^{0.1099}<p^{1/100}$ eventually since $1/100-0.1099/11=1/110000$. In particular the extra power of $H$ fits. Nine factors at the shorter cutoff cannot even reach $p^{1/11}$.
* The prime product is at most $B/d$. Each index tuple gives $\asymp (B/d)/H^{10}$ choices by prime counting on dyadic intervals. There are $\asymp H^9$ distinct index tuples. Prime sets determine their ordered indices uniquely at fixed $d$. Thus $M_d=|\mathcal T_d|\asymp B/(dH)$ and $M=\sum_d a_d M_d\asymp B G_x/H$.

## A nonnegative function on the finite groups

Let $X_q$ count fixed lines and $s_q=1-X_q$, extending subscripts multiplicatively over sets or squarefree integers. Form
$$
 L_I=\sum_d a_d s_d\sum_{T\in\mathcal T_d,\ T\supseteq I}s_{T\setminus I},
 \qquad P(B,x)=M^{-2}\sum_I X_I^2 L_I^2,
$$
where $I$ ranges over all subsets of primary sets, including the empty set. We verify the facts needed for (1).

**Response.** The exact restoration $\sum_I X_I L_I=\sum_d a_d M_d s_d$ follows by expanding $s_\ell+X_\ell=1$. On a separable miss the number of positive primary line counts is bounded by a constant: each corresponding prime divides the nonzero discriminant of size $O(p^{15})$, as self-paired eigenvalues have even multiplicity. The primary lower bound is a fixed power of $p$. Thus only boundedly many restored terms can be nonzero. Under weights $a_d M_d/M$, inclusion of a prescribed nonempty subset $U$ of the auxiliary primes has probability at most $C\prod_{q\in U}(2q)^{-1}$ by extending the numerator to the full Euler product. The constant occurs just once. Hence
$$
 |M^{-1}\sum_d a_d M_d s_d-1|
 \le C(\exp(\tfrac12\sum_{q\in\mathcal Q_x}X_q/q)-1).
$$
For some sufficiently small fixed $\epsilon>0$, $P(B,x)\gg1$ on a miss whenever the displayed reciprocal sum is at most $\epsilon$, by Cauchy. No numerical guess for $\epsilon$ is needed.

**Mean.** In the product of uniform multiplier cosets $\mathbf E X_q=1$ and $\mathbf E X_q^2=3$ by the symplectic orbits on lines and ordered pairs (equal, distinct perpendicular, nonperpendicular). In $L_I^2$ unequal $d$ leave a centered auxiliary variable appearing once. Equal $d$ but different $T$ leave a centered primary variable outside $I$ appearing once. This remains true with overlapping prime ranges for different $d$. The surviving terms give
$$
 \mathbf E P=5^{10}M^{-2}\sum_d a_d^2\,2^{\omega(d)}M_d=5^{10}/M .
$$
The two possibilities at each primary coordinate contribute three and two.

**Cost.** Use the sum of absolute character coefficients times dimensions. One line or centered line costs at most $1+(q^6-1)/(q-1)\le q^5(1+c/q)$. Given a pair of terms there are at most $2^{10}$ shared corrections. On each side the product including one copy of $X_I$ costs at most $O(B^5)\prod_{q\mid d}(1+c/q)$. Averaging the last product under $a_d M_d/M$ costs a bounded factor by relative Euler factors $1+O(1/q^2)$. Thus $P(B,x)$ costs $O(B^{10})$, independent of the number of auxiliary primes.

## The downward scan

Use the [flag lemma](https://github.com/isogeny-labs/crypto/blob/0cce5e1c3b6ecd8d4649ac8cfdb9b8d6efcd77b4/research/quartic_flags_20261212/FLAGS.md). The count $D_q$ of self-paired lines plus stable totally isotropic flags of dimensions one and two with equal diagonal scalars satisfies $X_q\le D_q$ on a miss. Indeed a nonself eigenline has a generalized eigenspace of dimension at least two, totally isotropic by the adjoint identity. A quotient eigenline gives a flag even in a single Jordan block. Stabilizer scalar averaging gives $\mathbf E D_q\le3/(q-1)$. Inducing the diagonal ratio characters costs $O(q^8)$ and the squared line scalar divided by multiplier costs $O(q^5)$.

Define
$$
 J_* = P(Y,q_0)+\sum_{q\in\mathcal Q_{q_0}}(D_q/q)P(Y/q^{9/10},q).
$$
On every separable miss $J_*\gg1$. If the initial sum of $X_q/q$ is small use the first term. Otherwise visit the primes in descending order through the first crossing of $\epsilon$. Each visited prime has a strict upper tail with sum at most $\epsilon$, so the corresponding squares are bounded below. The contributions through the crossing therefore total at least a constant times $\epsilon$. The statistic includes all primes, with no conditioning in the trace calculation.

The prime $q$ is absent from its own strict upper tail and every primary term. Consequently
$$
 \mathbf E J_*\ll\frac{H^{1/2}}{Y}\left(1+\sum_q(\log q)^{1/2}q^{-11/10}\right)
 \ll H^{1/2}/Y,\qquad
 \mathrm{cost}(J_*)\ll Y^{10}\left(1+\sum_q q^{8-9-1}\right)\ll Y^{10}.
$$

## Full-family summation

Multiply by the central-even angular majorant. Summing [the trace estimate](TRACE.md) over the finitely many ordering twists, taking exact averages before bounding the errors and accounting for the two constant twists, gives
$$
 \ll p^5\tau^2 H^{1/2}/Y+p^4\tau^{-6}Y^{10}
 \ll p^{5-1/11}\tau^{14/11} H^{5/11}.
$$
This proves (1). The unrestricted version at $\tau=1$ uses only finite representations. The power balance comes from $Y^{-1}$ versus $Y^{10}/p$. For a pure-power choice $Y=p^b$ in the unrestricted calculation the saving delivered by these estimates is $\min(b,1-10b)$, maximized at $1/11$. This describes a limitation of the estimates and does not imply a lower bound for the true exceptional population. ∎
