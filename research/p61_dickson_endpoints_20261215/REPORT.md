# What changes when every choice shares an endpoint?

15 December 2026 · [PR #8396](https://github.com/isogeny-labs/crypto/pull/8396) · [Plan](PLAN.md) · [Prices](budget.csv) · [Replay](replay.sh) · [pcc:unverified]

**P-61.** Even if the table can change for free before each draw, the proposed expected cost floor with two offsets per record rises from **1,773,365 to 1,841,585** items. The chance of a first possible dependence by the integer cube-root budget is at most **23.98%**. Both bounds use the same assumptions as [#8395](../p61_dickson_adaptive_20261215/REPORT.md). They do not require random alphabet entries. [pcc:unverified]

![Upper bounds for the same adaptive rules. An item is one record at peak capacity or one draw. Both series round up.](chance.png)

**Family comparison.** Under the size assumptions on page 2, including $b^7/r\le3$, independent uniform alphabet weights and one common endpoint per draw restore the proposed $\Omega(p^{5/14})$ expected cost bound with high probability over the alphabet. This allows all earlier choices to be revised. We give explicit sufficient conditions on a fixed alphabet. They remain unchecked for the structured P-61 alphabet. [pcc:unverified]

These are bounds for one relation model, before witness checking or linear algebra. There is no elapsed-time measurement here. [pcc:unverified]

## The two sources of randomness

Let $r$ be prime and $D=r-1$. Fix a linear functional $w$ on $\mathbb F_r^b$. Its coefficients are the alphabet weights. In a cyclic group of prime order, choosing a generator gives such a description abstractly. No weights need to be computed for the structured fixture. Use signed integer vectors reduced modulo $r>28$ and write $|v|$ for the integer sum of absolute coordinates. [pcc:unverified]

A triple $x$ has norm one or three. There are $A=4(b^3+2b)/3$ such vectors. Offsets $v$ have even norm at most four. The label $(v,x)$ gives the row $v+x$ and has endpoint $w(v+x)$. [pcc:unverified]

1. From the entire previous history choose height $H_i$ and at most $fH_i$ offsets. Freeze them for that draw. Edits and all lookup work are free.
2. Draw an independent uniform nonzero field element. Reveal all labels with this endpoint. The menu is permanent. Later tables may change future menus only.
3. Stop at the first position $T$ admitting a nonempty dependent selection of rows with at most one per position. Revisions to row choices are free. Charge $X=T+\max_{i\le T}H_i$, infinite on failure. [pcc:unverified]

### Proposed family result

Take $b=\Theta(p^{1/7})$, $r=\Theta(p)$, $b^7/r\le3$ and fixed $f$. Draw the $b$ coefficients of $w$ independently and uniformly once, including zero. With probability tending to one, **every** strategy, even one knowing $w$, satisfies
$$\mathbb E[X\mid w]=\Omega(p^{5/14}),\qquad
\Pr(X\le c p^{1/3}\mid w)=O_c(p^{-1/21})$$
for each fixed $c$. Conditioning the alphabet to be nonzero and distinct up to sign changes the high-probability assertion by $o(1)$, by a union bound. The result concerns this distribution of alphabets. It provides no distributional claim for Dickson roots. [pcc:unverified]

## Project out the short relations

Let $L$ be the span of all nonzero integer vectors of even norm at most eight killed by $w$, reduced modulo $r$. All rows in a menu still have the same nonzero endpoint after quotienting by $L$. Any original dependence survives. We use two sufficient conditions on the fixed alphabet. [pcc:unverified]

- **Rank.** Every subset $U$ of the coordinate axes has rank at least $2|U|/3$ in the quotient.
- **Ambiguity.** For any table of $m\le b^3$ distinct offsets, at most $O(mb^2)$ labels have a partner at the same endpoint with a different projected row. The constant is uniform over tables. [pcc:unverified]

If no such label is seen, a menu offers at most one projected row. This is why the immediate-choice argument can apply even to a retrospective selection. Pages 4 to 6 verify the conditions for typical independent weights. Page 7 gives the implication for any fixed alphabet satisfying them. [pcc:unverified]

### Split a collision by cancellation

For partners $(v,x),(u,y)$ write $z=x-y$, $|z|=2d\le6$ and $\delta=v-u+z$. If $|\delta|\le8$ then the two projections agree. Otherwise both $|u-z|$ and $|v+z|$ are at least six. Consider either direction, fixing $v$ and putting $t=u-z$. Then $w(t)=w(v)$. [pcc:unverified]

For a fixed net $t$ of norm $j$, splitting it into $u$ and $-z$ costs at most $O(b^{(4+2d-j)/2})$ choices. Each cancelled pair uses one freely chosen axis and sign, and there are only constantly many ways to split the remaining tokens. Padding a shorter offset by cancelling pairs also gives this upper bound. Splitting $z$ into $x,-y$ costs $O(b^{3-d})$ by the same argument. Thus each net contributes at most $O(b^{5-j/2})$ label pairs. [pcc:unverified]

## Uniform counts for the shorter nets

Let $N_j(a)$ count integer norm-$j$ vectors $t$ with $w(t)=a$. If $\max_a N_6(a)=O(1)$ and $\max_a N_8(a)=O(b)$ then the previous count gives $O(mb^2)$ pairs when either direction has norm six or eight. We verify these bounds for the independent alphabet. [pcc:unverified]

### Norm six

Eight affinely independent vectors in one fiber give seven independent equations. At most $O(b^{48})$ ordered choices each cost $r^{-7}$ in probability, hence the event has probability $O(b^{-1})$. Otherwise every nonempty fiber has affine dimension at most six. Projection onto pivot coordinates is injective and gives at most $13^6$ choices. [pcc:unverified]

### Norm eight

For a fixed $a$, center each indicator by subtracting $1/r$. In any product of $s$ centered indicators on nonzero forms of rank $h$, the expectation vanishes if one form is independent of all the others together. Such a form is called a coloop. In every case the absolute expectation is at most $2^s r^{-h}$. Expanding the product, omitting $j$ equations incurs $r^{-j}$ and leaves rank at least $h-j$, also valid for inconsistent systems. [pcc:unverified]

Use $s=16$. In a term with no coloop, every axis appears in at least two forms. The union of supports has size at most 64 and also at most $8h$ by taking a basis. For a fixed number of bounded-length forms there are only constantly many patterns of signs and repeated indices. A pattern with $N$ axes has $O(b^N)$ assignments. Thus the centered moment is
$$O\left(\sum_{h=0}^{16} b^{\min(8h,64)-7h}\right)=O(b^8).$$
A deviation above $b$ has probability $O(b^{-8})$. Union over $r$ values costs $O(b^{-1})$ and the mean count is $O(b^8/r)=O(b)$. [pcc:unverified]

## A matrix for the remaining collisions

Only $|v+z|=|u-z|=10$ remains. Then $|v|=|u|=4$, $|z|=6$, and $x,-y$ split $z$ without cancellations, in constantly many ways. Define a symmetric matrix on all norm-four offsets by
$$K_{vu}=\sum_{\substack{|z|=6\\|v+z|=|u-z|=10}}
  \left({\bf1}_{w(v-u+z)=0}-1/r\right).$$
Interchanging $u,v$ negates $z$. Every coordinate of $z$ survives with its sign in $v-u+z$, so each form is nonzero. If the spectral norm is at most $b^2$, the quadratic form on a table indicator bounds the relevant count by $O(m b^2 + m^2 b^6/r)=O(m b^2)$. This is simultaneous over all tables, including those chosen using the weights. [pcc:unverified]

### Why the 48th moment suffices

Expand $\mathbb E\,{\rm tr}(K^{48})$ over closed walks and choices of $z$. Use the centered-product bound of page 4. For a term of rank $h$ without a coloop, first expose the initial vertex, with $a\le4$ axes. On each step expose the six signed units of $z$ then the four of the next vertex $u$. A step dependent on previous forms cannot introduce an axis. Every new axis would survive in $v-u+z$ since $|u-z|=10$. [pcc:unverified]

If the whole walk uses $N$ axes, set $J=10h-(N-a)$. Exactly $J$ slots on independent steps repeat earlier axes. At least $6h-J$ fresh axes first appear in a $z$ slot. Each must occur in another form, or that first form would be a coloop. This consumes a distinct repeat slot per axis. If the other occurrence uses the departing vertex, its slot was counted upon arrival, possibly on the very step introducing the axis. The initial vertex contains none of these fresh axes. [pcc:unverified]

Thus $6h-J\le J+10(48-h)$, giving
$$N-7h\le4+\min(3h,240-5h)\le94.$$
There are finitely many patterns, so the expected trace is $O(b^{94})$. The trace dominates the 48th power of the norm. Markov gives failure probability $O(b^{-2})$. Together with the shorter counts this proves the ambiguity condition. [pcc:unverified]

## Why the projected axes keep enough rank

Up to sign, let $R(s)$ count nonzero vectors of even norm at most eight on $s$ axes. Counting signs, supports and positive compositions gives
$$R(s)=\sum_{n=2,4,6,8}\sum_{j=1}^{n} 2^{j-1}\binom sj\binom{n-1}{j-1}
=\frac{s^8+42s^6+399s^4+818s^2}{315}.$$
The mean number killed by $w$ is $R(b)/r\le(1/105+o(1))b$. Its variance is $O(b)$. Distinct nonproportional forms give independent events, and at most constantly many candidate forms lie on one line, by projection on one nonzero coordinate. Chebyshev therefore puts the number below $b/100$ with probability tending to one. [pcc:unverified]

### Expansion of independent subfamilies

For $k\le b/100$ put $s=\lfloor 11k/2\rfloor$. The probability of some $k$ independent killed classes using at most $s$ axes is bounded by
$$\binom bs\frac{R(s)^k}{k!\,r^k}.$$
For fixed $k$ this tends to zero. For $s\ge30$ use $R(s)\le s^8/300$, the bound on $b^7/r$, and monotonicity of $(eb/s)^s$ up to $b$. The result is at most
$$\left[\frac{e^{13/2}(11/2)^{5/2}}{100}(k/b)^{3/2}\right]^k\le 0.49^k.$$
The summable majorant shows that with high probability every such subfamily uses more than $11k/2$ axes. The [exact check](expansion.rs) verifies the polynomial and constants. [pcc:unverified]

Take a basis of $L$ from the killed classes. For a fixed $U$, mark the $k$ basis rows used with nonzero coefficient in at least one vector of $L$ supported inside $U$. For $k>0$ these rows use more than $11k/2$ axes with at most $8k$ incidences. More than $3k$ axes occur just once, and every one must lie in $U$. The dimension lost on $U$ is at most $k\le |U|/3$. This proves the rank condition. [pcc:unverified]

## Turning the conditions into a cost

Truncate at $X\le n$ by stopping before a draw that would exceed the budget. Assume $fn\le b^3$. Set $\alpha=fAn^2/(Db)$. By ambiguity, over at most $n$ draws the probability of ever seeing different projections in one menu is $O(n\cdot fn b^2/D)=O(\alpha)$. Until this happens retain the unique projection whenever present. [pcc:unverified]

Project further by the span of previously retained rows. Call the state regular while every axis subset $U$ has remaining rank at least $|U|/6$. Initially the rank is at least $2|U|/3$. At a regular state, choose an auxiliary independent set of $\ell=\lfloor b/6\rfloor$ projected axes with each marginal $z=\ell/b$ and each triple inclusion probability at most $z^3$. This applies [Chekuri, Vondrák and Zenklusen, Theorem 1.1](https://arxiv.org/abs/0909.4348) to the rank truncated at $\ell$. The constant vector $z$ satisfies every subset constraint and total mass $\ell$. See also the [direct rounding proof](../p61_dickson_adaptive_20261215/REPORT.md). [pcc:unverified]

The total inclusion deficit is $\binom b3 z^3-\binom\ell3=O(b^2)$. Since $z$ stays bounded below, only $O(b^2)$ triples have fewer than three axes or inclusion probability below $z^3/2$. For all others, at most $O(k^3)$ map into a fixed affine $k$-space for $k\ge1$, and $O(1)$ to a point. Indeed on the chosen independent axes projection to at most $k$ pivots distinguishes the vectors, giving at most $\sum_{j\le3}2^j\binom kj$ choices. Average and divide by the minimum inclusion probability. [pcc:unverified]

Exceptional triples and a row entering the earlier span cost $O(\alpha)$ in probability over the run. Otherwise losing regularity on $k$ axes needs $h=\lfloor k/2\rfloor+1$ drops. At each drop the retained row must lie in the span of those projected axes. Conditioning successively up to the first failure gives for some constant $C$
$$\binom bk\binom nh\left[\frac{Cfn k^3}{D}\right]^h
\le (eb/k)^k[C'\alpha(k/b)^2]^h.$$
For small $\alpha$, the $k=1$ term is $O(\alpha/b)$ and the terms from $k=2$ sum to $O(\alpha)$ by a geometric series in $e\sqrt{C'\alpha}$. Thus $\Pr(X\le n)=O(\alpha)$. Take $n$ a small multiple of $\sqrt{Db/(fA)}$ for the mean, or a fixed multiple of $p^{1/3}$ for the probability on page 2. [pcc:unverified]

## A separate certificate for P-61

For the [structured fixture](../p61_dickson_multiplicity_20261215/REPORT.md), $p=2^{61}-1$, $b=486$, $A=153056304$ and $D=2305843010027268528$. The [census](../p61_dickson_multiplicity_20261215/spectrum.csv) excludes nontrivial relations through norm six. It gives neither the quotient rank through eight nor the larger counts and spectral estimate needed above. We now use only the general [#8395](../p61_dickson_adaptive_20261215/REPORT.md) model. Even arbitrary assignments of each label to at most one possible endpoint before a draw are allowed. All offered rows must be nonzero. [pcc:unverified]

### How much charge is left?

Before success let $d$ be the dimension spanned by **all** previous offers. For a proposed table put $q=fAH_i/D$. Write $h$ for the conditional probability of success now and $p_k$ for the conditional probability of no success and a rank jump of $k>0$. Then
$$h\le q a_d,\qquad h+\sum k p_k\le q,$$
where $a_0=0$ and for $d>0$
$$a_d=\min\left(1,\frac{(2d+1)(2d^2+2d+3)}{3A}\right).$$
The last row in a first dependence must lie in the earlier span. For each offset, projecting the corresponding translated space onto $d$ pivots bounds the triples by the entire radius-three ball in those coordinates. A rank jump of $k$ consumes at least $k$ labels. [pcc:unverified]

At total budget $x$, truncate before the next draw would exceed it. Total charge satisfies $\sum q\le fA x^2/(4D)$ by the product bound for peak height and draw count. Start with this amount $s$ and deduct $q$ per draw. Each $q\le fA x/D$. We only need $q\le1/16$, checked for both the cube-root budget and the mean calculation below. [pcc:unverified]

## A grid of upper probabilities

Let $V_d(s)$ start from zero at zero charge and take values in $[0,1]$. The aim is to bound the success probability with $s$ left. When $V_d(s)=1$ this is automatic. Otherwise put $u=s-q$, $v=V_d(u)$, and
$$M=\max\left(\{0\}\cup\{(V_{d+k}(u)-v)/k:1\le k\le b-d\}\right).$$
Using the preceding inequalities, the expected gain above $v$ in a step, paying one on success, is at most
$$h(1-v)+(q-h)M\le q[a_d(1-v)+(1-a_d)M].$$
Here $M\le1-v$. If $V_d(s)-v$ dominates this last expression, induction on the remaining draw limit proves the bound. Empty menus and rank-preserving draws are included. [pcc:unverified]

### Checking every possible step length

Use knots $j/16$ for $0\le j\le2127$. The [Rust generator](budget.rs) stores nondecreasing raw values $R_{j,d}$ at scale $10^{12}$. Interpolate linearly and then cap at one. Use $U_{j,d}=\min(1,R_{j,d})$ in unscaled units. On interval $j$ from knot $j$ to knot $j+1$, put $l=U_{\max(0,j-1),d}$. Whenever $R_{j,d}<1$, require
$$16(R_{j+1,d}-R_{j,d})\ \ge\
a_d(1-l)+(1-a_d)\max_{k\ge1}\frac{(U_{j+1,d+k}-l)_+}{k},$$
with valid jumps only and zero maximum for no jumps. Compute in descending rank, rounding increments up. The [C++ checker](check.cpp) separately verifies all inequalities by integer products. [pcc:unverified]

For each interval crossed from $u$ to $s$, its preceding knot is no later than $u$ since $q\le1/16$. Its end is at least $u$. Consequently $l\le v$ and $U_{j+1,d+k}\ge V_{d+k}(u)$. The slope dominates the required gain per unit charge throughout. Capping only after interpolation preserves the slope up to a crossing of one. [pcc:unverified]

## Improving the expected cost

Use $G_b=1$, $G_d=1+(1-a_d)G_{d+1}$ and $B=2\sqrt{DG_0/(fA)}$. The [earlier proof](../p61_dickson_adaptive_20261215/REPORT.md) gives for $S(t)=\Pr(X>Bt)$
$$S(t)+\int_0^t 2u S(u)\,du\ge1.$$
In brief, the expected decrease of $G_d$ per step, with zero at success, is at most $q$. The rank increments of the potential decrease in size, so $G_d-G_{d+k}\le k(G_d-G_{d+1})$. The checker computes $G_0$ exactly. Truncation at $Bt$ bounds total charge by $fA\min(X,Bt)^2/(4D)$ pathwise, yielding the displayed inequality. [pcc:unverified]

### Use the earlier inequality only on the tail

Let $F(t)=e^{t^2}\int_t^\infty e^{-u^2}du$. Multiply by $-F'(t)=1-2tF(t)\ge0$ and integrate from one to infinity. The coefficient of $S(t)$ above one is $-F'(t)+2tF(t)=1$. Below one the inner integral contributes $2tF(1)$. Therefore
$$\mathbb E X/B\ge F(1)+\int_0^1 (1-2tF(1))S(t)\,dt.$$
Replace $F(1)$ by $0.378$ since its net coefficient is nonnegative. The checker bounds $e$, $\sqrt\pi/2$ and $\int_0^1 e^{-u^2}du$ by rational series to verify this lower rounding. [pcc:unverified]

At budget $Bt$ the starting charge is $G_0t^2$, where $G_0<132.892$. Divide $[0,1]$ into 1,000 equal intervals. For right endpoint $t$, lower bound survival throughout by one minus the rank-zero entry at knot $\lceil16\cdot132.892t^2\rceil$. Integrate the linear weight exactly. The [certificate](budget.csv) gives $\mathbb E X/B\ge0.920319205493$. Multiply by the rounded-down $B$. Probabilities below round up. [pcc:unverified]

| Offsets | Previous floor | New floor | Probability by 1,321,122 |
|---:|---:|---:|---:|
| 1 | 2,507,918 | 2,604,394 | at most 9.693% |
| 2 | 1,773,365 | 1,841,585 | at most 23.980% |
| 4 | 1,253,959 | 1,302,197 | at most 58.475% |

At four offsets the mean comparison with the cube root remains inconclusive. [pcc:unverified]

## Reproduction and limitations

Run from this directory with the [pinned sibling files](sources.sha256) present. [pcc:unverified]

~~~sh
sha256sum -c SHA256SUMS
./replay.sh
~~~

The [replay](replay.sh) builds the Rust programs, the earlier rounding test and the independent C++ checker with GMP, in optimized and checked modes. It compares output bytes and creates the 8,286,792-byte grid only in temporary storage. The checker visits 251,711,307 interval and rank-jump combinations, including saturated states. A separate local check zeroed the first interval of a disposable grid. The checker rejected it. [pcc:unverified]

- [Menus](menus.rs) enumerate all $44\cdot85$ labels on three axes per fixture. Independent inverse lookups reproduce each nonzero menu. For weights $(1,5,61)$ modulo 1009, 200 of 216 longer pairs collapse after projection. Sixteen survive. See [counts](menus.csv). [pcc:unverified]
- [Trace](trace.rs) compares three fourth moments over all $17^4$ weights with exact expansion by subset ranks. Of 67,592 matrix terms, 55,312 contain a coloop. All [sums](trace.csv) match. Dropping the second norm-ten test lets $v=4e_1,u=4e_2,z=2e_1+4e_2$ introduce axis two while repeating the form $6e_1$. [pcc:unverified]
- [Expansion](expansion.rs) checks signed incidence examples over the field of 17 elements. All 17,059,840 subset tests with the support condition pass. The [control](expansion.csv) finds 98 failures without it. [pcc:unverified]

Reference tools were Rust 1.100.1, g++ 14.2, GMP 6.3, Bash and GNU core utilities on Debian 13. No network or S3 is required. Each test runs with at most 1 GiB and 120 seconds. The [render script](render.sh) uses Inkscape, ImageMagick, Pandoc and pdfLaTeX with txfonts. [pcc:unverified]

[Bordenave, section 2.1](https://arxiv.org/abs/1502.04482) illustrates trace estimates with dependent edges for a different matrix. The counting arguments here are explicit. The small examples over the field of 17 elements test identities outside the $r>28$ convention of page 2. The general proofs have no Lean formalization or external sign-off. [pcc:unverified]

The model omits correlated draws, unpriced implicit offsets and retroactive additions. Even an actual dependence might be useless. A cold timing would still require construction, edits, misses, witness checks, relation collection, linear algebra, retries, final verification and matched Pollard rho. No timing or general index-calculus lower bound follows. [pcc:unverified]
