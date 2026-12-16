# What if selecting from a shared table were free?

15 December 2026 · [PR #8394](https://github.com/isogeny-labs/crypto/pull/8394) · [Plan](PLAN.md) · [Prices](price.csv) · [Proof checks](audit.csv) · [Replay](replay.sh) · [pcc:unverified]

**Proposed result for review.** Consider one fixed table used across all independent draws. Allow free selection from every stored offset and every signed triple. If a record gives both orientations of one offset, the expected cost of reaching any possible row dependence on P-61 is at least **2,384,555 items** in table records plus draws. Within a budget of 1,321,122 such items, the probability of any dependence is at most **0.353%**. [pcc:unverified]

![Lower bounds under two separate price rules. The vertical line is the integer cube root of the field size. More offsets per record grant more free choices.](costs.png)

Even if draws are free, a second model charging only the table and distinct shifted keys gives a mean floor of **1,356,786 items**. It requires one recorded key per processed position, including misses. A key may be used at any number of positions. [pcc:unverified]

### Why the family matters

For a family with $b=\Theta(p^{1/7})$ axes and a bounded number of offsets per record, both prices have an expected lower bound of $\Omega(p^{5/14})$. This is a restricted-model obstruction. A single finite comparison to $p^{1/3}$ would say nothing about the exponent. Items count logical work. No P-61 timing, solve or speed comparison is claimed. [pcc:unverified]

## The table and its free choices

Use the prime order field $\mathbb F_r$, $r>14$, for rank. Let $\mathcal A$ consist of all signed integer vectors on $b$ coordinates with $\ell_1$ norm one or three. Cancellations are included. Its size is
$$A=A(b)=4b^2+8\binom b3=\tfrac43(b^3+2b).$$
Here $4b^2$ counts norm one, pure threes and supports of shape two plus one. For P-61 use $p=2^{61}-1$, $b=486$, $A=153056304$ and $D=r-1=2305843010027268528$ nonidentity points. The [triple census](../p61_dickson_multiplicity_20261215/bounds.csv) and [population ledger](../p61_dickson_yield_20261215/ledger.csv) supply these inputs. [pcc:unverified]

### What a record grants

Fix $M\ge1$ records, each with at most $f$ explicit offsets, before the draws. A label pairs one offset $v$ with one triple $x\in\mathcal A$. Its row is $x+v$. Each label may be available at one endpoint or nowhere. Labels may share endpoints, offsets or rows. Pad to $fM$ offsets with zero offsets whose pairs are unavailable. This does not require every formal pair to be a legal word. [pcc:unverified]

The intended offsets have even norm at most four. They permit no zero row because parity differs and all entries are small. Two signs of one stored vector count as two offsets. The proofs also cover arbitrary fixed, possibly dense, vectors for which no triple cancels the offset. An index that exposes more choices must charge them in $f$. [pcc:unverified]

### What must happen before a stop

Draw independently with replacement, uniformly among the $D$ endpoints. At each draw reveal every available label for free. Let $T$ be the first prefix admitting a nonempty dependent selection with at most one row per position. Allow any subset and any revisions to earlier choices. A dependence is only necessary in this model. It can fail a subsequent target check. A run that never finds one has infinite draw cost. [pcc:unverified]

In the draw model charge $M+T$. Give away selection, membership tests, indexing beyond the record charge, all witness work and linear algebra. This removes the full miss-scan hypothesis of [#8392](../p61_dickson_circuits_20261215/REPORT.md) and the limit on the number of tests selectable at one step in [#8360](../p61_split_cost_20261215/REPORT.md). [pcc:unverified]

## Replacing menus by uniform product labels

Suppose $fMA\le D$. Introduce an artificial draw with $D$ equally likely outcomes. One outcome for each of the $fMA$ formal pairs reveals just its row, including pairs unavailable in the real problem. The others are blank. The active probability is $q=fMA/D$. Conditional on activity, the triple and offset index are independent and uniform on their respective catalogs. [pcc:unverified]

### Why this favors early dependence

Fix a prefix length and all positions but one. If the others already permit dependence, nothing changes. Otherwise let $G$ be all labels that would complete some dependent selection at this position. A real endpoint succeeds if at least one member of $G$ is available. Each label points to at most one endpoint, so the probability is at most $|G|/D$. The artificial draw attains this value. Replace one position at a time. The comparison works even when later observations are used to revise earlier choices. [pcc:unverified]

Let $\tau$ count active artificial labels through their first dependence and let $J_n\sim\mathrm{Bin}(n,q)$ count active positions. The active sequence and positions are independent. Thus
$$\Pr(T\le n)\le\Pr(\tau\le J_n),\qquad
\mathbb E T\ge \mathbb E\tau/q.$$
The mean follows by summing survival probabilities, or by independent geometric waits between active labels. If $fMA>D$, use the setup price alone. [pcc:unverified]

### What independence is needed

For the artificial calculation, condition on all offset indices before exposing the triples. They then remain independent and uniform. Independence only within each single pair would be insufficient. For example, for two independent triples $X_1,X_2$, setting the offsets to $X_2,X_1$ makes the two sums identical. Each offset is independent of the triple paired with it. The example illustrates the issue only, outside the fixed-table experiment. [pcc:unverified]

This comparison does not assume a uniform choice among the actual witnesses. It cannot justify a table chosen after inspecting the sampled endpoints. In particular a cache of previously revealed choices must not introduce new offsets into the initial product. [pcc:unverified]

## How many supports can a dependence occupy?

The family proof needs a delay proportional to $b$ in active labels. The argument below uses the structure of a triple plus a fixed offset. Counting arbitrary sparse rows without this structure, as in [#8374](../p61_early_dependency_20261215/REPORT.md), gives a weaker bound here. [pcc:unverified]

### A dimension bound even for dense offsets

Every dependent set contains a minimal dependent subset, or circuit. All its relation coefficients $\lambda_i$ are nonzero. Consider $t$ specified active positions. Fix their offsets $v_i$ and set $W=\mathrm{span}(v_1,\ldots,v_t)$. Dependence on these positions with all coefficients nonzero requires
$$Y=\sum_{i=1}^t\lambda_i X_i=-\sum_{i=1}^t\lambda_i v_i\in W.$$
Write $S$ for the support of $Y$ and $w=|S|\le3t$. The number of possible supports of size $w$ of vectors in $W$ is at most $\binom{t+w-1}w$. [pcc:unverified]

To see this, for each realized support choose one witness. For support $S$ restrict the coordinate product $\prod_{i\in S}y_i$ to a linear parametrization of $W$ by $t$ variables, allowing redundant parameters. On the chosen witnesses of weight $w$ the evaluation matrix is diagonal with nonzero diagonal. Hence these homogeneous polynomials are independent. Count degree-$w$ monomials in $t$ variables. The empty support uses the constant polynomial. [pcc:unverified]

### Counting the remaining coordinates

Each of the $w$ axes consumes at least one incidence among the triples. Any other occupied axis occurs at least twice. A single occurrence with a nonzero coefficient could not vanish in the field. Consequently at most $k=\lfloor(3t-w)/2\rfloor$ additional axes are needed. Pad them arbitrarily to size $k$ when $3t\le b$. [pcc:unverified]

For each fixed support and extra set the probability all triples fit is at most $(A(w+k)/A(b))^t$. For a prefix with $n$ draws and mean $\mu=nq$ active positions, the contribution of size $t$ to the union bound is at most
$$\binom nt q^t\sum_{w=0}^{3t}\binom{t+w-1}w
\binom bk\left(\frac{A(w+k)}{A(b)}\right)^t.$$
This also applies to active labels alone by setting $q=1$. No bound on the support size of an offset was used. [pcc:unverified]

## Consequences for the family

For $2\le t\le b/512$, use $w+k\le3t$ and $k\le(3t-w)/2$. Then
$$\frac{A(w+k)}{A(b)}\le33(t/b)^3,\quad
\binom bk\le e^t(b/t)^k,\quad
\binom nt q^t\le(e\mu/t)^t.$$
The middle inequality uses $t^k/k!\le e^t$. Retain the factor $(t/b)^{w/2}$ and sum over $w$ using the series for $(1-x)^{-t}$ at $x=\sqrt{t/b}$. The bound for size $t$ becomes
$$\left[\frac{33e^2}{1-\sqrt{t/b}}\frac{\mu\sqrt t}{b^{3/2}}\right]^t
\le \left[\frac{256\mu\sqrt t}{b^{3/2}}\right]^t.$$
There is no size-one circuit. For $\mu\le b/512$ the bracket is below $1/45$. Summing from two gives a probability at most $1/1980$. [pcc:unverified]

### Expected cold price

For $m=\lfloor b/512\rfloor$ active labels this covers every possible size. Therefore $\mathbb E\tau\ge(m+1)(1-1/1980)$. With $D=\Theta(p)$ and $b=\Theta(p^{1/7})$, putting the positions back in gives
$$M+\mathbb E T\ \ge\ M+\Omega\left(\frac{D b}{fMA}\right)
\ =\ \Omega\left(\frac{p^{5/14}}{\sqrt f}\right).$$
Use this statement for $1\le f\le p^{1/21}$, where the case $fMA>D$ already satisfies the bound by setup alone. In particular $f=o(p^{1/21})$ precludes cube-root expected cost in this model. The finite estimate on the following pages uses a different argument since $486<512$. [pcc:unverified]

### Probability inside a fixed budget

For fixed $f$ and $M+n=O(p^{1/3})$, $\mu=O(p^{2/21})$. Extract the first two factors of each term above. Summing $t(1/45)^{t-2}$ gives $O(\mu^2/b^3)=O(p^{-5/21})$. A larger circuit needs more than $b/512$ active positions. Its binomial tail is exponentially small by $\Pr(J_n\ge h)\le(e\mu/h)^h$ at $h=\lfloor b/512\rfloor+1$. Thus even the chance of any dependence tends to zero within any fixed multiple of a cube-root budget. [pcc:unverified]

## A finite bound from affine sections

Consider only the active artificial sequence at $b=486$. If $d$ rows have survived independently, a new shifted triple can end independence only if the triple lies in a translate of their span. A $d$-dimensional affine space projects injectively onto $d$ pivot coordinates of its direction space. Projection may change parity and can give zero. Use the full integer balls
$$B_h(d)=\sum_{i=0}^h 2^i\binom di\binom hi,\qquad h\in\{2,3\}.$$
Integer entries between $-3$ and $3$ remain distinguishable. The conditional probability of a first failure at the next step is at most $\alpha_d=\min(1,B_3(d)/A)$, taking $\alpha_0=0$ since all rows are nonzero. [pcc:unverified]

### Refining with two projections

Split the columns into two halves of size 243. After $d$ rows let $a,c$ be the projected ranks. Given independence, extend $a$ independent columns of the first half to a pivot set $I$ of size $d$. Outside $I$ the remaining columns have rank at least $c-(d-a)$. [pcc:unverified]

- A triple extending outside $I$ projects to norm at most two on $I$. There are at most $B_2(d)$ such triples in the translate.
- The intersection of the translate with vectors supported on $I$ is empty or an affine space of dimension at most $2d-a-c$. It supplies at most $B_3(2d-a-c)$ triples.

As in [#8392](../p61_dickson_circuits_20261215/REPORT.md), use a lower comparison chain $R_0=0$. At $j$ it stays with probability $\min(1,B_3(243+j)/A)$ and otherwise rises by one. Each projected rank stochastically dominates this chain. At equal ranks the preimage of a stall is a translated space of dimension $243+j$, so a common uniform random step can preserve the order. Different ranks cannot cross in one step. [pcc:unverified]

By discrete convexity of the binomial polynomial $B_3$ on nonnegative integers, $B_3(2d-a-c)$ is at most the average at $2(d-a)$ and $2(d-c)$. Multiply the conditional failure bound by the indicator of prior independence, then drop that indicator on the nonnegative bound. This permits unconditional comparison of the two ranks, with no independence needed between them. [pcc:unverified]

## Pricing all draws and a fixed budget

Let $u_d$ bound $\Pr(\tau\le d)$ from above, with $u_0=0$. The preceding estimates give
$$L_d=\frac{B_2(d)+\mathbb E B_3(2d-2R_d)}{A},\quad
u_{d+1}=\min\{u_d+(1-u_d)\alpha_d,\ u_d+L_d\}.$$
Set $u_{487}=1$. A sum of survival floors gives $s=\sum_{d=0}^{486}(1-u_d)$. [pcc:unverified]

| Method | Mean at least | Last prefix at most 1% | Last below 50% |
|:---|---:|---:|---:|
| One span | 132.891847285 | 46 | 133 |
| Two blocks | 188.714906251 | 87 | 195 |

These [values](exact.csv) count active artificial labels. The draw model gives $M+\mathbb E T\ge M+sD/(fAM)$. We minimize the expression over integers $M\ge1$. For $M+c/M$ the first difference changes sign when $M(M+1)\ge c$. For $q>1$ the table alone exceeds every applicable reported floor. [pcc:unverified]

### Could a few runs finish much earlier?

Give the table and draws together $C=\lfloor p^{1/3}\rfloor=1321122$ items. If $M>C$, success is impossible at this price. Otherwise $J=J_{C-M}$ has mean at most $\nu=fAC^2/(4D)$ by $M(C-M)\le C^2/4$. For $J\sim\mathrm{Bin}(n,q)$ and $n>0$,
$$k\Pr(J\ge k)\le\mathbb E[J\,1_{J\ge k}]
=nq\Pr(\mathrm{Bin}(n-1,q)\ge k-1)\le\nu\Pr(J\ge k-1).$$
Use $w_0=1$ and $w_k=\min(1,w_{k-1}\nu/k)$. Then $\mathbb E u_J\le\sum_{k=1}^{487}(u_k-u_{k-1})w_k$, extending $u_j=1$ past 487. For $n=0$ the assertion holds directly. [pcc:unverified]

| Choices per record | Mean cost at least | Chance by $C$ at most |
|---:|---:|---:|
| 1 | 3,372,270 | 0.03547% |
| 2 | 2,384,555 | 0.35266% |
| 4 | 1,686,135 | 5.92785% |
| 8 | 1,192,277 | 99.43226% |
| 16 | 843,067 | 100% |

## A second model that charges only distinct keys

Keep the same fixed table and draw process. Drop the item charge for a draw. Require each reached position, including every rejection, to record at least one shifted key. A draw $t$ allows at most $A$ keys. Each key can appear for at most $2A$ of the $D$ endpoints. For example, a key representing the two signs of $t-a$ for a triple image $a$ has this property. Count a distinct key only once across all positions. Allow unlimited reuse and choose all keys with hindsight. They need not be the keys that produced a witness. [pcc:unverified]

### Controlling multiple use

In a fixed horizon $N$ call position $i$ exceptional if some key it allows can serve at least three other positions. Conditional on the draw at $i$, apply a union bound over its possible keys and triples of other positions. The probability is at most
$$\epsilon_N=A\binom{N-1}3(2A/D)^3\le A(2AN/D)^3/6.$$
For $n\le N$, at least $\min(T,n)$ positions must be covered before a successful stop, counting the whole prefix if the stop is later. Each nonexceptional position can use only a key serving at most three positions. If $K$ is the total number of distinct keys charged, then
$$3\mathbb E K\ \ge\ \mathbb E\min(T,n)-n\epsilon_N.$$
This uses exceptions in the first $n$ positions under the larger horizon. It needs no independence between stopping and key reuse. [pcc:unverified]

### Family costs with caching

Take $B=\lfloor c p^{5/14}/\sqrt f\rfloor$ and $N=4B$. A price $M+K\le B$ needs $M\le B$. For sufficiently small fixed $c$, $Nq\le b/1024$ uniformly for $1\le f\le p^{1/21}$. As in the family proof, dependence within $N$ has probability $O(1/b)$ plus an exponentially small tail. If the stop occurs later yet $K\le B$, at least $B$ positions in the prefix are exceptional. By Markov's inequality this has probability at most $4\epsilon_N=O(p^{-3/14} f^{-3/2})$. Thus the same expected lower bound holds. [pcc:unverified]

For fixed $f$ and $B=O(p^{1/3})$, the exception term is $O(p^{-2/7})$ and the earlier $O(p^{-5/21})$ bound still holds. Removing the per-position requirement would invalidate this reasoning. [pcc:unverified]

## Finite cache prices with arbitrary stopping

The active time has a lower mean but might take many draws to realize. To price a truncated prefix choose integers $0<k<\lambda<N$. Put
$$q'=\max(q,\lambda/N),\quad n=\lceil\lambda/q'\rceil\le N,\quad
s_k=\sum_{j=0}^{k-1}(1-u_j).$$
Use the artificial process at the larger rate $q'$. It can only reach dependence earlier. With $X\sim\mathrm{Bin}(n,q')$ independent of the active sequence, its active count up to the earlier of dependence and draw $n$ is $\min(\tau,X)$. Its expectation is $q'$ times the expected number of draws used, since reaching each position depends only on the past. Thus
$$q'\mathbb E\min(T,n)\ge\mathbb E\min(\tau,X)
\ge s_k-\mathbb E(k-X)_+.$$
Here $x_+=\max(x,0)$. Write $m=\mathbb E X\in[\lambda,\lambda+1)$. Pointwise $(k-X)_+\le(X-m)^2/(4(m-k))$ by completing the square. The variance is at most $m$, so the loss is at most $\lambda/(4(\lambda-k))$. [pcc:unverified]

Define $R=s_k-\lambda/(4(\lambda-k))-(\lambda+1)\epsilon_N$. The preceding page gives $\mathbb E K\ge R/(3q')$. Use $q'=\lambda/N$ for $M<\lceil\lambda D/(NfA)\rceil$, giving a cold floor of $1+RN/(3\lambda)$. In the other range minimize $M+RD/(3fAM)$ for integers above or at that threshold. Use the smaller floor. [pcc:unverified]

| $f$ | $N$ | $\lambda$ | $k$ | Small table | Large table | Overall |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 7,700,000 | 241 | 219 | 1,898,406 | 1,892,242 | 1,892,242 |
| 2 | 5,800,000 | 261 | 227 | 1,357,695 | 1,356,786 | 1,356,786 |
| 4 | 4,500,000 | 288 | 234 | 966,765 | 965,471 | 965,471 |
| 8 | 3,500,000 | 318 | 239 | 685,305 | 684,850 | 684,850 |
| 16 | 2,600,000 | 334 | 242 | 486,246 | 485,035 | 485,035 |

The [search](price.rs) tries horizons from one to ten million in steps of 100,000, $\lambda=190,\ldots,340$ and every $1\le k<\lambda$. Each choice is a deterministic valid certificate. No optimality outside the grid is claimed. A price floor below the reference budget is inconclusive. [pcc:unverified]

## Independent checks and failure cases

### What the small cases test

- [Support products](supports.csv) check all 45,255 subspaces of dimensions one through three in $\mathbb F_3^6$. The homogeneous support lemma works in every characteristic. This check does not use the signed-triple assumption on $r$.
- [Affine sections](affine.csv) check all 51,547,792 cosets of all 99,472 subspaces in $\mathbb F_{17}^4$ against 96 signed triples. Of these, 7,922,863 cosets contain triples. Both pieces of the pivot bound held. Restricting projections to odd norms failed. For example the line $e_1+\mathrm{span}(e_1+e_3)$ contains one triple supported in the first pivot and three extending outside it. An odd-only count would allow zero and two respectively.
- [Menu replacement](../p61_dickson_circuits_20261215/menus.csv) reruns the earlier check on 7,776 maps with collisions, repeated rows and all choices of three independent positions.
- [Signed keys](cache.csv) check exact minimum key covers of stopped prefixes modulo 13. With two shifts and four draws, omitting the exception term failed on 342 of 20,736 sequences. With shifts 1 and 4, the draws $3,12,6,2$ all admit the same key up to sign. The corrected inequality passed at every tested prefix. [pcc:unverified]

### What the large calculations check

[Rust](chain.rs) rounds all upper probabilities and rank masses up on a $10^{-18}$ grid. A [separate GMP calculation](exact.cpp) counts balls recursively by adjoining coordinates and propagates integer masses over denominator $A^d$. It checks probability and loss rounding at all 487 steps within $10^{-9}$, the two threshold indices and the mean bounds. The [ledger](chain.csv) records the unclipped two-block loss even if it exceeds one. [pcc:unverified]

The [price program](price.rs) rounds survival sums and lower prices down, tail weights and exceptions up. The [independent checker](audit.cpp) uses exact rational inequalities for the reported parameters, checks the minimizing integer and its neighbors and sums the probability bound again by differences of the tail weights. The calculation needs no sampled estimate of the hit rate. [pcc:unverified]

## Scope and reproduction

### Where this changes the assessment

In [#8378](../p61_dickson_cover_20261215/REPORT.md), a complete formal cover must handle every admissible net. In [#8392](../p61_dickson_circuits_20261215/REPORT.md), the charge for a miss depends on the scan list. Here the table may omit arbitrary offsets and reject input positions without any lookup. The price comes from the number of fresh chances to form a dependency using the fixed table. In the separate cache model, skipping a recorded key on a rejected position is outside the assumptions. [pcc:unverified]

The support proof is related to [Rónyai, Babai and Ganapathy (2001)](https://doi.org/10.1090/S0894-0347-01-00367-8), who study zero patterns of polynomials. We use a direct diagonal evaluation argument for a single support size. The rank comparison extends the earlier two-block method to affine sections. These are proposed arguments for independent review. [pcc:unverified]

A growing or input-dependent table, implicit offsets outside the priced catalog, repeated use of one position for several rows, correlated draws or recovery without a row dependence require separate arguments. Both price models assume the procedure must continue until it can return a dependence. They do not charge unrelated setup, storage bytes, actual query latency, witness generation and checking, rejected relations beyond the stated units, matrix work, retries or final verification. A matched cold one-target comparison with Pollard rho remains open. [pcc:unverified]

### Running offline

From this directory with the pinned sibling files, Bash, GNU core utilities, a Rust compiler supporting integer square roots, a C++20 compiler and GMP, run

~~~sh
sha256sum -c SHA256SUMS
./replay.sh
~~~

The [script](replay.sh) compares every output byte under optimized and checked builds. It caps each executable at 1 GiB and 180 seconds or less. The reference environment used Debian 13, Xeon Platinum 8573C, a four-CPU quota and 16 GiB of memory, Rust 1.100.1, g++ 14.2.0 and GMP 6.3.0. [Input hashes](sources.sha256) pin every reused file. No network or S3 is needed. The [render script](render.sh) uses Inkscape, ImageMagick, Pandoc and pdfLaTeX with txfonts. [pcc:unverified]
