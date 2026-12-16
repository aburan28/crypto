# What does a literal split cost on P-61?

15 December 2026 · [PR #8360](https://github.com/isogeny-labs/crypto/pull/8360) · [Exact ledger](bounds.csv) · [Proof of the support criterion](../p61_chord_support_20261215/REPORT.md)

**Decision.** A complete scan of distinct signed triple sums against stored four-sums spends at least **14,748,139,530,623 expected probes on misses alone** in the fixed P-61 block below. Even a preselected list that can stop short of exhaustion faces a setup and query tradeoff. If the input itself controls rejection, a weaker bound still rules out the cube-root exponent under an explicit restriction on the tests. These are proposed lower bounds in three specified models. None gives seconds, a measured ratio or a general lower bound for index calculus. [pcc:unverified]

![Floors on expected work, rounded down. The orange branch changes both the allowed decisions and the units charged.](pipeline.png)

[Diagram source](pipeline.dot) · [Vector figure](pipeline.svg) · [Replay](replay.sh) · [Checksums](SHA256SUMS)

## The block and the units

Take the public [fixed interval control](../p61_interval_m7_20261215/REPORT.md#what-those-costs-allow-at-p-61), with $r=2305843010027268529$, $p=2^{61}-1$, $u=1$ and $0\le x\le420$. Its $b=202$ lifting abscissae give $f=404$ signed points in $A=-A$. The first block needs $n=b+1=203$ hits. Give the collector fresh uniform **nonzero** group elements, skipping infinity for free. Thus the domain has size $N=r-1$. The weighted model of [#8359](../p61_chord_support_20261215/REPORT.md) randomizes the base. Its draw ceilings and this fixed-base calculation are separate. [pcc:unverified]

An explicit table of $M\ge1$ keys costs at least $M$ insertions once, before draws begin. A membership test costs one probe. The table stays fixed throughout the block. For a fixed test at most $M$ possible inputs return positive, as with a translate against $M$ stored group elements. A credited row requires at least one positive test on that draw. At most one row is credited per draw, and the block must finish almost surely. The support of possible credits has size at most $s\le N$. Permit false positives, unbounded auxiliary computation consistent with each model's rules and perfect hashing. Give away finding the base, producing and checking witnesses, matrix work, recovery, verification and all later blocks. The first two models also give away draws. These omissions can only decrease charged work. [pcc:unverified]

## Lists fixed before each draw

Condition on the entire past and the current random coins, independent of the fresh input. The sequence of tests on an all-negative path, including its length $L$, is fixed. It may differ between draws. Before a first positive there is no other exit except reaching the end of the list. A positive can trigger arbitrary handling. Let $a$ be the number of inputs producing a first positive, $h$ the number credited and $C$ the probes spent on this draw. Here $h\le\min(a,s)$ and $L\ge a/M$. [pcc:unverified]

Each position supplies at most $M$ first positives. Packing them as early as possible gives

$$N\,\mathbb E C \ \ge\ (N-a)L+\sum_{i=1}^a\lceil i/M\rceil
\ \ge\ (N-a)a/M+a^2/(2M)+a/2
\ \ge\ h\left((N-s/2)/M+1/2\right).$$

For the middle inequality, writing $a=qM+d$ gives slack $d(M-d)/(2M)$ in the sum. The middle expression increases in $a$ on $[0,N]$, so one can first reduce $a$ to $h$ and then use $h\le s$. This step allows false positives even outside the credit support. Sum conditional expectations over draws, setting costs and credits to zero after stopping. All terms are nonnegative and expected total credits are $n$. The bound therefore holds even for history-dependent lists. [pcc:unverified]

$$\mathbb E[\mathrm{cold}]\ \ge\ M+n\left((N-s/2)/M+1/2\right)
\ \ge\ 2\sqrt{n(N-s/2)}+n/2.$$

Even taking $s=N$ gives a floor of 21,635,298,366 units for 203 rows and 1,518,500,250 for one. With the signed capacity below the floors rise to **30,595,775,334** and **2,147,402,443**. If $M$ has a ceiling below $\sqrt{n(N-s/2)}$, use that ceiling in the first expression. A table consisting of distinct four-sums has $M\le1,110,113,625$, giving at least 422,734,279,501 units for this block even if the list may be incomplete. [pcc:unverified]

## Exhausting an entire split on misses

Write $kA$ for the set of unrestricted $k$-leaf sums. Opposite leaves cancel, so the number of possible signed rows before identifying any further group equalities is

$$D_k=[z^k]\frac{(1+z)^{b-1}}{(1-z)^{b+1}}.$$

Indeed, put every cancelling pair on the last label. Its two multiplicities are unrestricted. For each other label use zero or one sign with arbitrary positive multiplicity. This gives one normal form per net vector of norm at most $k$ and of the same parity. In particular $D_7=348768274955584$ is an upper bound for $s$ here. Counting by norm and occupied coordinates independently gives the same values in [signed.rs](signed.rs). [pcc:unverified]

### Why duplicate sums cannot spoil the ratio

For $0\le j\le k$ the proposed inequality is

$$\frac{|jA|}{D_j}\ \ge\ \frac{|kA|}{D_k}.$$

At each length choose the lexicographically least **unrestricted** vector of $2b$ nonnegative multiplicities for each group sum, with the last pair ordered last. A cancelling pair on an earlier label could move to the last pair and improve the vector. Hence every chosen vector is in normal form. Every subvector of it is chosen at its own length, since a lexicographically smaller replacement could be added to the untouched remainder. [pcc:unverified]

To see why the fraction chosen decreases, assign independent lengths to the $b-1$ signed coordinates and the two final counts. For a fixed $0<t<1$, give each coordinate mass proportional to $c_i t^i$ at length $i\ge0$, with $c=(1,2,2,\ldots)$ for a signed coordinate and $c=(1,1,1,\ldots)$ for either final count. Choose independent fair signs once, ignoring them at length zero. Conditional on total length $k$ the resulting normal form is uniform, since the signs cancel the factors of two. With signs fixed the indicator of being chosen is coordinatewise decreasing. The length laws are independent and log-concave, so discrete Efron monotonicity applied to the negative indicator proves the inequality after averaging over signs. See [Saumard and Wellner, Theorem 6.1 and Remark 6.2](https://arxiv.org/pdf/1404.5886#page=27). [pcc:unverified]

An elementary justification of this monotonicity is also available here. The convolution of two positive log-concave sequences on nonnegative indices is log-concave. Their lower triangular Toeplitz matrices have nonnegative two-by-two minors by decreasing successive ratios, and matrix multiplication preserves this property by Cauchy–Binet. For one coordinate with weights $c$ and the others with convolution $d$, its conditional mass at $i$ is proportional to $c_i d_{k-i}$. Increasing $k$ to $k+1$ changes the mass by a ratio increasing in $i$, with a new endpoint at $k+1$. Relative to the old law shifted up one it changes by a decreasing ratio, with a new endpoint at zero. The ordered ratios imply stochastic ordering by a single crossing. A shared uniform quantile therefore increases this coordinate by zero or one. Recurse on the remaining coordinates at equal or adjacent totals, down to one coordinate. This couples uniform normal forms at adjacent lengths by subvector inclusion. [pcc:unverified]

### Paying for the missed draws

Set $H=|7A\setminus\{0\}|$. Even crediting every unrestricted hit, the expected number of draws outside $7A$ before $n$ hits is $n(N-H)/H$ by the geometric waiting time. For a scan testing each distinct signed $j$-sum once on every such miss, the expected probes spent there alone satisfy

$$n(N-H)|jA|/H\ \ge\ n(N-D_7)D_j/D_7.$$

This leaves out the cost of rejecting targets with only a pure word and all work on hits. It only counts draws outside the unrestricted sumset. The ordinary multiset comparison uses the same argument without normalizing cancellations, replacing the ratio by $\binom{f+j-1}{j}/\binom{f+6}{7}$. [pcc:unverified]

| Split | Left capacity | Right capacity | Expected probes on misses, lower floor |
|---|---:|---:|---:|
| 1 + 6 | 404 | 6,041,460,315,569 | 542,131,286 |
| 2 + 5 | 81,609 | 89,708,171,316 | 109,511,861,876 |
| 3 + 4 | 10,990,416 | 1,110,113,625 | 14,748,139,530,623 |

For the reverse orientations the same inequality gives larger lower bounds. For 1 + 6 the right table itself has at least $H D_6/D_7$ keys. Adding the exact miss expression with $|A|=f$ gives a lower bound of $2\sqrt{nNfD_6/D_7}-nf$ by AM–GM, or **114,468,431,183** units rounded down. Hence every one of the six full orientations pays at least **109,511,861,876** units when charging setup. This does not say which split is fastest. [pcc:unverified]

## Allowing free rejection and input-dependent tests

Now let the input determine whether to stop, even before probing. Allow a choice of up to $F$ maps at each position across all inputs, each positive on at most $M$ inputs. Fix these menus conditional on past and coins. Charge **one unit for each fresh draw** as well as probes and insertions. Give away selecting the map, and allow perfect filtering of misses. The earlier fixed-list inequality need not hold. [pcc:unverified]

At most $FM$ credited inputs can have their first positive at one position. For $h$ credited inputs the probe total over the domain is at least $h^2/(2FM)+h/2$. Including the draw, the conditional mean is at least

$$1+\frac{h^2}{2FMN}+\frac{h}{2N}
\ \ge\ \frac{h}{N}\left(\sqrt{\frac{2N}{FM}}+\frac12\right).$$

Summing as before and minimizing over real $M>0$ gives

$$\mathbb E[\mathrm{cold}]\ \ge\ M+n\sqrt{2N/(FM)}+n/2
\ \ge\ 3\left(\frac{n^2 N}{2F}\right)^{1/3}+n/2.$$

The P-61 floors are 108,655,637 units at $F=1$ and 86,240,057 at $F=2$. For $N=\Theta(p)$ and $n=\Theta(p^{1/7})$, constant $F$ forces $\Omega(p^{3/7})$. Reaching $O(p^{1/3})$ in these units requires $F=\Omega(n^2)$, a necessary condition only. A new approach could instead leave this model by using shared work across draws, a different representation of a table, a different credit rule or a test covering more inputs per stored key. These bounds do not apply indiscriminately to such methods. [pcc:unverified]

## Reproduction and scope

Run `sha256sum -c SHA256SUMS` and `./replay.sh` with Bash, GNU utilities and a Rust compiler supporting integer square roots. Both builds check overflows. [bounds.rs](bounds.rs) uses exact integer arithmetic, rounding only lower bounds downward. No full table is allocated. [pcc:unverified]

- [Packing](packing.rs) covers [8,087,814 lists](packing.csv) of one to three tests on domains through seven, all capacities from one to domain size, every possible positive set within capacity and every positive support size. It includes 25,005 equality cases.
- [Sumsets](sumsets.rs) covers [1,993 bases](sumsets.csv), all symmetric nonzero bases with at least two pairs at odd orders 5 through 21 and four sparse fixtures each at 61, 101 and 257. There were 13,951 adjacent ratios and 225,912 split inputs including 6,756 misses. Composite orders test only the sumset and cost arguments.
- [Routing](routing.rs) checks [30,483,123 schedules](routing.csv) of up to three positions with two maps each on domains through four. Identical unions carry exact multiplicities. For each feasible positive credit count it uses the cheapest inputs. The draw inequality attained equality in 624 cases.

The earlier [triple-sum comparison](https://github.com/isogeny-labs/crypto/blob/d717322e6d7330796d6165703e1539d7b37e27f4/research/prime_3sum_graph_ic_20261208/SUMMARY.md) and [low-memory study](https://github.com/isogeny-labs/crypto/blob/d717322e6d7330796d6165703e1539d7b37e27f4/research/ic_3sum_lowmem_20261117/README.md) motivated separating table construction from queries. Their smaller instances give no P-61 timing here. The support argument and this cost analysis leave a practical evaluator, a verified complete target and a matched cold rho measurement open. No PCC or performance claim is made. [pcc:unverified]
