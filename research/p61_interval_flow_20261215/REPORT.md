# What changes when a P-61 matrix trial takes longer?

15 December 2026 · [PR #8405](https://github.com/isogeny-labs/crypto/pull/8405) · [Proof map](PROOF_MAP.md) · [Replay](replay.sh) · [pcc:unverified]

**Matrix retries can delay the next query without changing the mean number of queries.** In the interval model, the result holds even when successive matrix success probabilities change with the history. Each probability must stay above a fixed positive floor for that model. A matrix trial must make zero counting queries. The number of matrix trials and their elapsed cost can still change. [pcc:unverified]

The [previous proof](../p61_interval_tails_20261215/REPORT.md) required cost accounts covering every cutoff of a conserved execution law. Here we write down the event transitions themselves. We derive the expected cost of each phase at fixed rates and prove a separate bound for varying rates. This removes the need to supply those accounts for the event model. Relating the model to a timed program is still open. [pcc:unverified]

![A wrong retry rule looks cheaper at event five and costs more in the limit. Exact toy values from the forward and backward controls on page 4.](reversal.png)

[Vector figure](reversal.svg) · [Exact controls](Checks.lean) · [Independent recurrence](Forward.lean) · [pcc:unverified]

**P-61 consequence.** The earlier conditional interval range of 971,057 to 65,988,417 expected counting calls is unchanged. These are average call counts. The proof gives no elapsed time per call. The individual prices and the geometric inputs behind the range remain separate obligations. [pcc:unverified]

## Setup and online costs at fixed rates

Consider one target. Charge one-time work $F$ before setup. A setup attempt has expected cost $t$ and succeeds with probability $\alpha>0$. On success choose model $i$ from a finite law with probabilities $w_i$. These already condition on acceptance. For example, if $a_i$ is the unconditional chance of accepting model $i$ on one attempt, then $\alpha=\sum_i a_i$ and $w_i=a_i/\alpha$. On rejection repeat setup. [pcc:unverified]

On model $i$, collect $n_i$ hits. Each draw has hit probability $s_i$. A hit consumes one missing row and a miss leaves the counter unchanged. At zero missing rows, repeat a matrix trial until it succeeds, with probability $b_i$ per attempt. Then verification completes the run with probability $v_i$. A failed verification restarts collection on **the same model**. All three rates are positive. [pcc:unverified]

Let $d_i,m_i,q_i$ be the respective expected charges on entering a draw, a matrix trial and verification. Charge failures too. For example, the draw price includes the average witness work, even if that work occurs only on a hit. These prices and transition probabilities must hold conditional on the current history. Price and outcome on a single event may be correlated. [pcc:unverified]

The [fixed-rate formula](Flow.lean#L340) gives
$$
\begin{aligned}
D_i &= n_i d_i/s_i + m_i/b_i + q_i,\\
V_i &= D_i/v_i,\\
\mathbb E C_{\rm cold} &= F + t/\alpha + \sum_i w_i V_i .
\end{aligned}
$$
The first two terms in the last line are setup. Everything inside the sum is online. The verification multiplier applies to the entire block and leaves setup alone. [pcc:unverified]

**Why these values work.** With $k$ rows missing, the remaining price is
$$k d_i/s_i + m_i/b_i + q_i + (1-v_i)V_i.$$
At $k=n_i$ this is $V_i$. At $k=0$ the next event is a matrix trial. Removing its term gives the price at verification. Substitution gives the one-event identity in each state. The next page justifies passage to the infinite process. [pcc:unverified]

A common mistake is to replace a heterogeneous success rate by its average. If a fair coin chooses a fixed rate of $1$ or $1/2$ for all trials on a matrix, the mean number of trials is $3/2$. Using the reciprocal of $3/4$ would give $4/3$. [pcc:unverified]

## Why unfinished paths do not change the answer

Write $Q$ for [the continuation operator](Flow.lean#L34). It sums successor values with their transition probabilities, assigning zero to a stopped path. The reserve $V$ from page 2 satisfies $V=c+QV$, with $c$ the immediate conditional price. Let $U$ be the reserve for unit prices. Use only reachable row counters and the listed models. The reserve has a finite upper bound $B$ on these states because the mixture is finite and all rates are positive. No uniform lower bound across different input sizes is needed for this step. [pcc:unverified]

For fixed rates the probability of surviving $j$ events is $S_j=Q^j1$. The expected truncated cost starts at $C_0=0$ and satisfies $C_{j+1}=c+QC_j$. Iterating the identity gives
$$0\le V-C_j\le B S_j,\qquad j S_j\le U.$$
The latter inequality charges every surviving path for every elapsed event. Thus survival tends to zero and the truncated means tend to $V$. The [Lean statement](Flow.lean#L322) tests every positive rational tolerance. [pcc:unverified]

**When the matrix probability changes.** At a matrix node replace the success probability by any $b'\ge b_i$. The reserve at the matrix exceeds the reserve at verification by $m_i/b_i$. Increasing the chance of leaving can only lower the expected continuation reserve. This proves an upper bound on every [finite tree](Flow.lean#L396), even with lower local prices. The remaining transition probabilities must stay as specified. [pcc:unverified]

**Exact charges with $m_i=0$.** The two reserves now coincide. The balance remains an equality for the adjusted operator $Q'$. For any depth $j$ tree let $\delta_j$ denote the reserve minus its expected charge. Then
$$0\le\delta_j\le B,\qquad j\delta_j\le B U.$$
The second inequality holds at zero. At the next depth apply $Q'$ to the child inequalities. The exact equation gives $\delta_{j+1}=Q'\delta_j$. The clock comparison gives $Q'U\le U-1$. Adding the last error term costs at most $B$, hence
$$(j+1)\delta_{j+1}\le B(U-1)+B=B U.$$
This [uniform error bound](Adaptive.lean#L108) works even when different cutoffs use different allowed trees. The statement concerns exact prices for the chosen observable. Counting queries makes the matrix observable zero. Measuring time generally does not. [pcc:unverified]

## Two independent calculations on a small control

Each setup attempt costs three units. Rejection, acceptance of A and acceptance of B have probabilities $1/2,1/3,1/6$. Thus the accepted weights are $2/3,1/3$. Each draw costs two plus its query count. An identity miss makes no query, an ordinary miss makes one and a hit makes eight. A matrix trial costs five and verification costs four. [pcc:unverified]

| Model | Rows | Hit | Identity | Matrix success | Final exit |
|---|---:|---:|---:|---:|---:|
| A | 2 | $1/3$ | $1/6$ | $1/2$ | $3/4$ |
| B | 1 | $1/2$ | $1/4$ | $1$ | $1/2$ |

The toy deliberately uses different identity and exit rates. Its [exact means](Checks.lean#L38) are 6 for setup and $163/3$ online, totaling $181/3$ with no one-time charge. Expected events are $38/3$ and expected queries are $203/9$. The separate budget fixture adds a one-time unit to test that field. [pcc:unverified]

**Finite comparison.** A separate [forward calculation](Forward.lean) advances probability masses on eight states. The [backward calculation](Checks.lean) iterates continuation prices. At horizons 0 through 9 the [six columns](cutoffs.log) agree in order of stopped mass, event count, setup cost, online cost, total cost and queries. At horizon five only $7/72$ of the mass has finished. The mean cost incurred so far is $42335/1944$. [pcc:unverified]

**Changing a matrix rate.** Start at A's matrix. With three events left there can be a query only if the first matrix trial passes and verification fails. At rate $b'$ the expected queries are $b'(1/4)(19/6)$. The [two checked prefixes](Checks.lean#L79) give $19/48$ and $19/24$ at rates $1/2$ and $1$. Both have the same limiting value $19/3$ from this state. The mean $203/9$ above starts earlier, at setup. [pcc:unverified]

**Changing the restart rule.** Suppose instead that each failed verification redraws from the accepted law for free. The expected online price $Z$ solves
$$Z=\sum_i w_i D_i + (1-\sum_i w_i v_i)Z.$$
The mean total becomes $247/4$, up by $17/12$. Yet after five events the redraw costs $13/432$ less. The figure on page 1 shows this reversal. With the same $v_i$ on every model, free resampling leaves the infinite mean unchanged. The toy difference should not be applied to P-61. [pcc:unverified]

## The P-61 specialization and its limits

Use the [interval proposal](../p61_interval_m7_20261215/REPORT.md) for the public test curve with $p=2^{61}-1$ and supplied order $r=2305843010027268529$. Assume a uniform draw. Identity has probability $1/r$. For hit probability $s_i$, require $s_i+1/r\le1$. One root query is charged for each nonidentity draw and a hit adds 70 prefix queries. The [adaptive theorem](Adaptive.lean#L159) gives
$$
\mathbb E[\text{calls}]
=\sum_i w_i\frac{n_i}{v_i}\left(\frac{1-1/r}{s_i}+70\right).
$$
This includes misses, collection and fresh blocks after a failed verification. Substituting the separate hypothesis $v_i=(r-1)/r$ recovers the expression used in [#8400](../p61_interval_moments_20261215/REPORT.md) and [#8402](../p61_excluded_fibers_20261215/REPORT.md). The weights, support sizes and conditional rates for an actual run are external. [pcc:unverified]

**Conditional complexity.** Assume $v_i\ge1/2$. Suppose $F$, $t/\alpha$ and the three separate weighted terms in $D_i$ are each at most $X$. Then total cost is at most $8X$. The [uniform theorem](Flow.lean#L462) uses $X=C(h+1)^2(L+1)^k$ for fixed integers $C,k$, with $1\le h$, $h^7\le p$ and $2^L\le2p$. By the growth lemma in [#8397](../p61_interval_expectation_20261215/Interval.lean) there is one $K$ such that the cube of the integer ceiling $8X$ is at most $Kp$. These are five price obligations. They still require bounds on actual work. [pcc:unverified]

**What is missing.** Event prices require a faithful execution model, including all setup, failed attempts, witness checks, relation handling, linear algebra and final verification. The [literal count program](../p61_interval_cost_20261215/REPORT.md) alone has a lower bound above $3.77\cdot10^{30}$ source steps per call. There is no conversion here to a measured time. The original [Dickson query](https://github.com/isogeny-labs/crypto/pull/5289), the cold one-target run and a matched Pollard rho measurement remain open. [pcc:unverified]

**Reproduce.** With Lean 4.35.0, Bash, GNU tools and the [pinned inputs](sources.sha256), run the following in this directory. The checks require no network or S3. [pcc:unverified]

~~~sh
sha256sum -c SHA256SUMS
./replay.sh --fresh
~~~

[Proof map](PROOF_MAP.md) · [Axioms](axioms.log) · [Repository audit](audit.log) · [Source figure](reversal.svg) · [pcc:unverified]
