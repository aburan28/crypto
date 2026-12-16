# Seven-sum coverage from fourteen independent coordinates

15 December 2026 · [PR #8366](https://github.com/isogeny-labs/crypto/pull/8366) · [Exact bounds](bounds.csv) · [Small groups](tiny.csv) · [Replay](replay.sh) · [Manifest](SHA256SUMS)

**Proposed result.** A random polynomial gives an exact mean collision formula for a different P-61 factor base. It uses only the pairing of nonzero group elements by their abscissae. For 1,003 labels the resulting upper bounds on expectations are **2,096 setup label tests, 6,886 draws and 46,105 total count calls** for one target, including retries. A separate argument under the paper's counting engine hypothesis gives an asymptotic cost. The finite price of a call remains unknown. [pcc:unverified]

![The label count that minimizes draws differs from the one that minimizes total count calls.](pipeline.png)

[Diagram source](pipeline.dot) · [Vector copy](pipeline.svg)

## Which cost is being minimized?

Each setup trial draws 14 field coefficients. Charge $h$ polynomial evaluations and lift tests per trial, including rejected trials. A draw is a fresh uniform point. A miss includes the identity, which costs no count. Each affine draw uses one empty-prefix count. On success, budget one additional child count per bit to recover a witness. The columns below round **separate upper bounds on expectations** upward. The total already includes prefix calls. Rows include later discarded blocks. [pcc:unverified]

| Labels $h$ | Setup tests | Rows | Misses | Draws | Bits | Prefix calls | Total calls |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 420 | 938 | 219 | 1,388,453 | 1,388,671 | 70 | 15,287 | 1,403,958 |
| **1,003** | 2,096 | 510 | 6,376 | 6,886 | 77 | 39,219 | **46,105** |
| 1,024 | 2,138 | 520 | 5,618 | 6,138 | 77 | 40,027 | 46,165 |
| 1,536 | 3,160 | 776 | 476 | 1,252 | 84 | 65,161 | 66,412 |
| 1,792 | 3,672 | 904 | 187 | 1,091 | 84 | 75,910 | 77,000 |
| **1,852** | 3,792 | 934 | 153 | **1,087** | 84 | 78,429 | 79,516 |
| 2,048 | 4,183 | 1,032 | 84 | 1,115 | 84 | 86,660 | 87,775 |
| 2,100 | 4,287 | 1,058 | 72 | 1,130 | 91 | 96,247 | 97,376 |
| 2,304 | 4,695 | 1,160 | 41 | 1,201 | 91 | 105,528 | 106,728 |
| 4,096 | 8,278 | 2,056 | 2 | 2,057 | 91 | 187,058 | 189,115 |

The highlighted rows minimize the respective **unrounded bounds** on the integer range 420 through 4,096. The call minimum was examined after choosing the draw sweep. The [earlier interval study](../p61_chord_support_20261215/REPORT.md) gave 55,463,294 draws as its ceiling at 420 labels. Each query here has an extra polynomial condition, so the two numbers alone imply no time ratio. The [original Dickson selector](../p61_dickson_m7_20261127/PROOF_NOTE.md) remains a separate question. [pcc:unverified]

## The model and the exact collision identity

Let $E$ be a nonsingular short Weierstrass curve over $\mathbb F_p$, $p>3$ prime, with known odd prime order $r$ and identity $O$. P-61 is the [public fixture](../p61_interval_m7_20261215/REPORT.md) at $p=2^{61}-1$, $r=2305843010027268529$, with $A=-3$ and $B=$ `0x54aa66b458b77ec`. We use its supplied order. Exactly $(r-1)/2$ abscissae have two lifts, all other abscissae have none.

For $7\le h\le p$, set $X_i=F(i)$ for $0\le i<h$, with all 14 coefficients of $F$ in degrees 0 through 13 independent uniform field elements. Any $k\le14$ distinct evaluations are independent uniform by the invertible first $k$ Vandermonde columns. This is [Vadhan, Construction 3.32 and Proposition 3.33](https://people.seas.harvard.edu/~salil/pseudorandomness/pseudorandomness-Aug12.pdf). Write $b$ for the number of lifting **labels**, even when their coordinates repeat. With $\theta=(r-1)/(2p)$, we have $\mu=\mathbb E b=h\theta$ and $\sigma^2=\operatorname{Var}(b)=h\theta(1-\theta)$. [pcc:unverified]

Before rejecting any seed, count every seven-element subset of lifting labels with one of the two signs at each. Let $N_y$ be its multiplicity at sum $y$, including $O$. Define

$$W=\sum_y N_y=2^7\binom b7,\qquad V=r\sum_y N_y^2-W^2\ge0.$$

The following expression is exact under the unconditioned seed law. Binomial coefficients with an impossible selection are zero. [pcc:unverified]

$$\overline V=\mathbb E V=
\frac{(r-1)\binom h7}{p^{14}}
\sum_{j=0}^7 \binom7j\binom{h-7}{7-j}\big[p(r-2)\big]^j.$$

**Proof.** An ordered pair of label subsets sharing $j$ labels has $u=14-j$ distinct indices. For each of the $\binom h7\binom7j\binom{h-7}{7-j}$ choices, classify the shared signs by the $d$ positions of disagreement. There are $\binom jd$ choices. For each pattern, summing over free signs and requiring all lifts gives expected mass $(2\theta)^u$. Indeed, conditional on lifting and with a uniform free sign for each distinct label, the resulting points are independent uniform elements of $G\setminus\{O\}$, $G=E(\mathbb F_p)$. Coincident coordinates are included. [pcc:unverified]

In the difference, equal signs cancel and opposite signs double. Since doubling permutes the nonzero points, the probability of equality is $q_k$ for $k=2(7-j)+d$ independent nonzero summands. With $\rho=-1/(r-1)$,

$$q_0=1,\qquad q_{k+1}=(1-q_k)/(r-1),\qquad rq_k-1=(r-1)\rho^k.$$

The recurrence conditions on the previous sum. To compute $V$ give each pair score $r$ times its equality indicator minus one. Summing over disagreements contributes $\rho^{2(7-j)}(1+\rho)^j$ times $(r-1)(2\theta)^u$. Substitution gives the displayed formula, including the diagonal. This uses no estimate on geometric components and no independence on more than 14 labels. [pcc:unverified]

## From the centered moment to successful draws

Discard any seed with **any** repeated abscissa, including a nonlifting repeat. Its probability is at most $\delta=\binom h2/p$. For distinct abscissae and $b\ge7$, at most $2^6\binom b6/7$ signed subsets sum to $O$. Each such subset can be shortened in seven ways and a signed six-subset determines its only possible completing point. Thus the nonidentity mass is at least

$$J(b)=2^7\binom b7-\frac{2^6}7\binom b6=
\frac{128}{5040}(b-6.5)\prod_{i=0}^5(b-i).$$

Every distinct-abscissa subset with nonzero sum $R$ has a legal chord ordering. For two points the abscissae differ. For three or more, choose a last point $P$ different from $R$ and $R/2$. Then $R-P$ is nonzero and distinct from both signs of $P$, so induction works. This suffices here without the general replacement step of [#8359](../p61_chord_support_20261215/REPORT.md). Queries may allow additional legal words. [pcc:unverified]

Write $S$ for the number of successful nonidentity targets. The variance of the nonidentity bins about their own mean is at most $V/r$, since deleting one bin and recentering can only reduce squared error. Cauchy–Schwarz on the remaining support gives

$$\frac1S\le\frac1{r-1}+\frac{V}{rJ(b)^2}.$$

This separates the unavoidable identity miss from the collision term. We now need a bound on the mean of a reciprocal under the **accepted** distribution. [pcc:unverified]

### An observable selection rule

Extend $J(x)$ by the factored formula above for $x>6.5$ and by zero otherwise. Set $B(x)=J(x)^2/(x+1)$ on $x\ge0$. This is convex increasing. Above the cutoff it is a product of nonnegative increasing convex factors, including $x^2/(x+1)$, and the right derivative at the cutoff is zero. For $\mu>6.5$ put

$$\lambda=\frac{B'(\mu)}{B(\mu)}
=2\sum_{i=0}^5\frac1{\mu-i}+\frac2{\mu-6.5}-\frac1{\mu+1},
\qquad c(b)=\min(2,\max(0,1+\lambda(b-\mu))).$$

Let $w$ be $c(b)$ on injective seeds and zero otherwise. Accept with probability $w/2$. The tangent bound gives $w\le B(b)/B(\mu)$, hence accepted seeds have $b\ge7$. Since the clipping of $1+t$ lies above $1+t-t^2/4$,

$$\mathbb E w\ge a=1-\lambda^2\sigma^2/4-2\delta.$$

Require $a>0$. Setup uses at most $2/a$ expected seeds and $2h/a$ expected label tests. The accepted density is $w/\mathbb E w$. For $n=b+1$ rows per block, $(b-\mu)(c(b)-1)\le\lambda(b-\mu)^2$. Dropping the duplicate seeds can increase the centered expectation by at most $2\mu\delta$. Therefore

$$\mathbb E_{\rm acc}n\le N=\mu+1+\frac{\lambda\sigma^2+2\mu\delta}{a}.$$

For fixed support, $n$ successes take $nr/S$ expected uniform draws. The mean misses in a block are at most

$$M=\frac{N}{r-1}+\frac{\overline V}{a B(\mu)}.$$

Indeed the second term follows from $w n V/J(b)^2\le V/B(\mu)$ on accepted seeds and $V\ge0$ everywhere else. This is why the **unconditional** moment can be used despite seed rejection. [pcc:unverified]

### Setup, block retries and witness charges

Evaluate each polynomial by 13 field multiply-add steps per label. Charge duplicate checks by sorting, quadratic character tests, square roots for the lift table, coefficient draws and the exact rational acceptance coin. All are included in $O(h\operatorname{polylog}p)$ expected bit work for the growing regime below. Store both signs once per lifting abscissa. Keep the same accepted seed across block retries. [pcc:unverified]

As in [#8357](../p61_interval_m7_20261215/REPORT.md#recovery-and-total-cost), draw fresh independent uniform coefficient pairs for the public generator and target. Choose witnesses and a nonzero left dependency using only the resulting points and independent randomness. Conditional on those points, the target coefficients remain independent uniform, including at the retained rows. Thus the zero-denominator probability is $1/r$. The dependency can be retried on the same matrix until its direct check passes. The earlier sparse argument assumes $r\ge4n+1$, satisfied throughout this grid. Recovery is checked on the original curve. [pcc:unverified]

Count ordered legal words with labels in $[0,h)$, allowing repeats. The query string uses $\lceil\log_2 h\rceil$ bits per label and one upper-half sign bit, hence $s=7(\lceil\log_2 h\rceil+1)$ bits. Count at the empty prefix to detect failure. A positive parent requires at most one child count per next bit, since the two child counts sum to the parent. Verify the final labels, lifts, chords and total. For $\gamma=r/(r-1)$, the table uses

$$\mathrm{rows}\le\gamma N,\quad\mathrm{misses}\le\gamma M,\quad
\mathrm{draws}\le\gamma(N+M),\quad\mathrm{calls}\le\gamma((s+1)N+M)$$

in expectation. A bit prefix at $h=1024$ uses ten label bits here. This convention is part of the new specification. [pcc:unverified]

## A conditional extension of the counting argument

The [Kaarelson v2 paper](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/paper.pdf) states the interval theorem for a different predicate. We use **Hypothesis (E)** in §2.3, specifically the general network Engine Lemma case (i) and Engine Theorem, as assumptions. The new reduction below follows the construction in §§3–4. Its correctness and size have no Lean certificate. [pcc:unverified]

### Exact witness equations

Let $L=\lceil\log_2 p\rceil$. Use the two curve checks and four checks per addition of §3.1. For each $x$, use $u\equiv x^2$ and $y^2\equiv ux+Ax+B$ with canonical residues, since $x$ may now be full width. For each chord from $(X,Y)$ to $(x,y)$ with output $(X',Y')$, require

$$v(x-X)\equiv1,\quad l(x-X)\equiv y-Y,\quad
 l^2\equiv X+x+X',\quad l(X-X')\equiv Y+Y'\pmod p.$$

Pin the last output to the affine target. For each label $i$, start at the leading coefficient and impose 13 successive Horner congruences $z'\equiv zi+c_j$, ending at $x$. Check label bounds, residue ranges, prefix bits and comparisons $y>(p-1)/2$. The inverse check forces a chord. All intermediate residues are unique for a valid string, including the $y$ values. This adds 91 congruences to 38, for **129** per full network. This number counts constraints in a description and has no time unit. [pcc:unverified]

For each congruence $E\equiv0$ above, $|E|<4p^2$. Use $E+4p^2=qp$, $0\le q<8p$. Such a quotient is unique whenever it exists. All variables and constants have $O(L)$ bits, and large multipliers such as $p$ or $A$ are digit-expanded as factors. Each identity has a bounded number of quadratic, linear and constant terms with bounded signed integer coefficients. [pcc:unverified]

### Linear communication, including the polynomial checks

Here are details needed to use (E) without assuming that an arbitrary arithmetic circuit qualifies. Choose a power of two $D=\Theta(\sqrt L)$ large enough to hold all operands as $D$ digits in base $2^d$ with $d=\lceil\sqrt L\rceil$. Regard them as polynomials of degree below $D$. The identity polynomial has degree below $T=2D$, with coefficients bounded in magnitude by $C D 2^{2d}$ for a fixed $C$. Take $M_0=\Theta(\sqrt L)$ a multiple of $D$ large enough that $2^{M_0}>2 C D 2^{2d}$. Work modulo $2^{M_0}+1$ with $\omega=2^{M_0/D}$. [pcc:unverified]

The length-$T$ transform is invertible. For each nonzero frequency $k$ modulo $T$, shifting the summation index by $T/(2\gcd(k,T))$ multiplies its geometric sum by $-1$. Two and $T$ are units, so orthogonality follows even in this composite ring. Pointwise polynomial evaluation followed by the inverse transform recovers every coefficient exactly by signed lifting. A chain starts with zero carry, adds each coefficient, requires divisibility by $2^d$, passes the quotient and requires final zero. This is precisely vanishing at $2^d$. Carries have $O(\sqrt L)$ bits by the coefficient bound and the recurrence. [pcc:unverified]

For clarity, write $T=AB$ here with power-of-two radices of size $\Theta(L^{1/4})$, unrelated to the curve coefficients. For input digits $v_{s+At}$, $0\le s<A$, $0\le t<B$, the first node at $s$ sends $\sum_t v_{s+At}\omega^{Atj}$ to node $j$ for $0\le j<B$. For each $k=j+Bu$ the middle node combines these with factors $\omega^{sk}$ and evaluates the identity at that frequency. It sends $\sum_u\widehat E_{j+Bu}\omega^{-s(j+Bu)}$ to inverse node $s$. Summing those messages with factors $\omega^{-Atj}/T$ gives coefficient $s+At$. Thus each stage uses $O(T)$ messages of width $O(\sqrt L)$ and each node touches at most $O(L^{3/4})$ bits. [pcc:unverified]

Source digits connect to a fixed number of identities. Range and sign comparisons use digit chains and a prefix fixes the requested bits. Pad canonically. A node holds its free digits and copies of incoming messages. Edge tests enforce equality with the sender's computed message and factor through the message width. Every internal value is forced. The sum of products of these Boolean checks counts the strings exactly, including zero on misses. Local functions and construction take polynomial bit work in $L$. Total held plus incident bits are $O(L)$ and maximum node weight is $O(L^{3/4})$. Group nodes by intervals of cumulative weight as in §3.2, preserving internal tests in the cluster weight. For $g^4\le L$, total shared bits $U\le a_0 L$ and $gP\le b_0 L$ for absolute constants, since each cluster holds and shares at most the average weight plus one maximum. Cross-cluster messages concatenate and the engine value bound uses one bit. [pcc:unverified]

### What follows from the hypothesis

For fixed engine level $\ell$, let $K=K_\ell$, $g=3K^8$, $\zeta=1/(2K)$. For sufficiently large $L$, the preceding clustering applies. Substitution into §2.3 gives a log-base-two cost bound per count of

$$[e_\ell(a_0+b_0/K)+2b_0/K]L+O_\ell(\log L).$$

The clique width is $\lceil(U+2\zeta gP)/K^2\rceil$ and the table value bit bound is $O_\ell(L)$. This keeps the $e_\ell b_0/K$ term. Under (E), $e_\ell\to0$ and $K_\ell\to\infty$, so one fixed level makes the bracket strictly less than $1/7$. A finite initial range can use enumeration with its cost absorbed into a constant. The resulting conditional bound is $O(p^{1/7})$ per count up to bit overhead polynomial in $L$. [pcc:unverified]

For $h=\Theta(p^{1/7})$ and $r=\Theta(p)$, $a\to1$, $B(\mu)=\Theta(h^{13})$ and $\overline V=O(r h^7)$ by the displayed sum. Hence $M,N=O(h)$. Including all count calls, setup, fresh draws, witness replay, the [sparse dependency calculation](../p61_interval_m7_20261215/REPORT.md) in expected $O(h^2)$ field operations, retries and final verification gives conditional expected $O(p^{2/7}\operatorname{polylog}p)$ bit work, within $O(p^{1/3})$. This assumes the paper's engine and word model. It gives neither an executable finite counter nor a cold timing or matched comparison. [pcc:unverified]

## Why this still gives no P-61 clock time

Even the smallest level allowed by §2.3 has $K_0=2^{x_0}$ with $x_0\ge18$. The clustering condition used here requires

$$L\ge g^4=81K^{32}\ge81\cdot 2^{576}.$$

P-61 has $L=61$. The direct argument above therefore uses its finite exception at P-61. Enumerating candidate words is enough to define that exception. No bound on other algorithms follows from this failure of the size condition. In particular, the upper bound of 46,105 count calls does not authorize assigning a small constant time to any one of them. [pcc:unverified]

At 1,003 labels, the upper bound of 2,096 expected setup label tests includes at most 27,248 expected field multiply-add steps for Horner evaluation. Sorting, testing lifts and storing the table are additional operations. A cold comparison must separately record the following work on a shared machine and public target. [pcc:unverified]

| Stage | What must be charged |
|:---|:---|
| Setup | Seed draws, field evaluation, sorting, lifts, rejected seeds, counter construction |
| Draws | Randomness, group arithmetic, identity tests and empty-prefix counts on all affine failures and hits |
| Witnesses | Prefix descent, decoding, chord and target checks, row assembly |
| Dependency | Matrix applications, recurrence work, retries and direct checks |
| Recovery | Block restarts, scalar operations and verification on the original curve |

These costs may depend on the seed, target and prefix. Multiplying a mean call count by a timing for a selected successful input need not bound the total. No matched rho result or speed ratio was measured. [pcc:unverified]

## Reproduction and proof status

Run `sha256sum -c SHA256SUMS` and `./replay.sh` in this directory with Bash, GNU utilities, recent Rust, g++ and GMP development headers. The [rational ledger](bounds.cpp) compares the overlap formula, the disagreement recurrence and the cleared-denominator integer formula. At the grid and minimizing sizes it checks every lifting count. The [cyclic controls](tiny.rs) use $m=2,3$ with $x<(r-1)/2$ lifting to $\pm(x+1)$. They cover 355,973 full coefficient vectors, including repeated coordinates, and 28,176 injective cases. All five centered sums match. Lowering the degree by one breaks four identities. The remaining case observes only five labels with five coefficients. These checks exercise the proof on small groups. [pcc:unverified]

An independent exact integer comparison confirmed both unique minima before rounding. The written collision, conditioning and network arguments are proposed proofs. The formal obligations include matching the new identity network to the engine interface and proving the accepted-law bounds. No Lean declarations or PCC certification are claimed. The [earlier finite audit](../p61_interval_cost_20261215/REPORT.md) concerns the interval implementation. It supplies no P-61 price for this changed network. [pcc:unverified]
