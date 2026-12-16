# What happens when retries have no deadline?

15 December 2026 · [PR #8404](https://github.com/isogeny-labs/crypto/pull/8404) · [Plan](PLAN.md) · [Proof map](PROOF_MAP.md) · [Lean](Tails.lean) · [Replay](replay.sh) · [pcc:unverified]

**Result.** The finite cost estimate in [#8397](../p61_interval_expectation_20261215/REPORT.md) extends to unbounded retries if every live step has a funded account at every cutoff, for the same process and the same price constants. Lean checks the passage to unlimited time, including convergence of the stopped probability to one. The proof allows arbitrarily long runs. [pcc:unverified]

![Expected charges through three steps. Half of the second population stops immediately. The rest stays live.](ticks.png)

**Why the cutoff matters.** A fair coin tossed until heads costs at most two steps in expectation. In the second example, all completed runs cost zero. Their contribution stays zero, while the expected cost through the cutoff grows without bound. A priced book can cover each finite cutoff if the price multiplier may change with that cutoff. [pcc:unverified]

**For P-61.** The new theorem preserves the conditional cube-root bound through the limit. It supplies no execution satisfying the hypotheses. The count estimate from [#8402](../p61_excluded_fibers_20261215/REPORT.md) remains 971,057 to 65,988,417 expected counting calls. An elapsed time requires actual costs for those calls and all remaining work. [pcc:unverified]

## What a clock must record

An elapsed step is one unit in the stated machine model. For each natural time $t$, let $d_t$ be the mass stopping after exactly $t$ steps. A finite list records the live states before step $t+1$. Each entry gives an owner and a nonnegative rational mass. Write $a_t$ for their sum. The [law](Tails.lean#L89) requires nonnegative $d_t$ and
$$d_0+a_0=1,\qquad a_t=d_{t+1}+a_{t+1}.$$
Initial completion has its own mass. Every unfinished path must continue to consume clock steps. A stalled operation still gets an entry. This last link between the law and a real run is a modeling obligation. The law checks conservation of aggregate mass. It does not define state transitions or inspect a machine. [pcc:unverified]

At cutoff $n$, write $F_n=\sum_{t=0}^n d_t$, $P_n=\sum_{t=0}^n t d_t$ and $T_n=\sum_{t=0}^{n-1}a_t$. The first two record finished probability and its contribution to cost. The [cutoff identities](Tails.lean#L127) give
$$F_n+a_n=1,\qquad T_n=P_n+n a_n.$$
Both hold at zero. From $n$ to $n+1$, add $a_n$ to $T_n$ and replace $a_n$ by $d_{n+1}+a_{n+1}$. This gives exactly the next paid term and the next unfinished term. In a faithful clock $T_n$ is the expected cost through $n$ steps, including time on paths still running. [pcc:unverified]

Use a single law for **all** cutoffs. One may observe prefixes of a fixed process. Restarting a different process with different behavior at each deadline does not supply such a law. The [round audit](https://github.com/isogeny-labs/crypto/blob/0800def83e84bb3bbd27895a4a24b667a2ac1633/research/prime_cube_threshold_20261207/ROUND_COST_AUDIT.md) discusses the corresponding need to charge unsuccessful work and possible nontermination. [pcc:unverified]

## How to pay for an unfinished trial

The [old book](../p61_interval_expectation_20261215/Interval.lean#L543) charges the one-time cost and lists setup trials, blocks, draws and matrix attempts. A trial has entry mass $a$, successful exit mass $e$, and separate charges $F,P$ on failure and success. Its contract includes
$$a\le m e,\qquad F+P\le u a+v e.$$
The full outcome probabilities for the entered trial matter. An exit observed by the current clock cutoff can be smaller than $e$. For example, a trial certain to finish on step two has entry mass one and no observed exit at step one. Its progress test with $m=1$ fails if one substitutes the observed exit. [pcc:unverified]

**Direct test.** Give each live entry one owner. [Accounts](Tails.lean#L24) use a phase, a model position where applicable and a trial position. The fixed cost has its own owner. Each trial account holds $F+P$. At a chosen cutoff, use a finite book satisfying the old conditions. For each account remove the entries it owns from the list of all elapsed steps and check that their mass fits. The list must be empty at the end. The [partition proof](Tails.lean#L67) gives $T_n\le\mathrm{work}(b_n)$. An unrelated account with spare money cannot cover a shortfall. [pcc:unverified]

**One step at a time.** Start each account with its capacity. In each layer check that the mass assigned to the account plus its next balance is at most its current balance. Keep the owner list fixed and require no unassigned states. Final balances must be nonnegative. The [induction](Tails.lean#L237) appends the future steps to the current layer. If the later balances can pay the future steps, the opening balances can pay both. This supplies the direct test from local inequalities. [pcc:unverified]

The law fixes the owner tags. Books and balance schedules can depend on the cutoff. Lean checks the numerical fit. An application must justify the event labels, local progress probabilities and capacities independently, for instance by bounding all truncated charges conditional on entry. Assuming the total expected cost to fund an account would be circular. [pcc:unverified]

## Passing to unlimited time

Fix $k,c,j$ in the natural numbers. Assume the [inputs of #8397](../p61_interval_expectation_20261215/Interval.lean#L661) for each book, with the same price multipliers, width $L$, size $h$ and order $r$. The law, order and parameters stay fixed when $n$ changes. The old phase estimate gives
$$T_n\le\mathrm{work}(b_n)\le U,\qquad
U=12c(j+1)(h+1)^2(L+1)^k.$$
The [growth theorem](../p61_interval_expectation_20261215/Interval.lean#L139) supplies one $K$ depending only on $k,c,j$. For every $1\le h$, $h^7\le p$ and $2^L\le2p$, the same $U$ satisfies $U^3\le Kp$. Both the [direct](Tails.lean#L299) and [one-step](Tails.lean#L321) versions conclude the following facts. [pcc:unverified]

**Termination.** Since $P_n\ge0$, the cutoff identity implies $n a_n\le U$. For any rational $\epsilon>0$ choose $N$ with $N\epsilon>U$. For every $n\ge N$, $1-F_n=a_n<\epsilon$. A second bound, $(n+1)a_n\le T_{n+1}$, gives $q a_n\le1$ for any positive integer $q$ with $qU\le n$, even when $U=0$. [pcc:unverified]

**Expected cost.** Lean expresses the upper bound on the infinite series by inequalities at every finite cutoff. It also [proves](Tails.lean#L211) that $P_n$ and $T_n$ have exactly the same rational upper bounds, given the common bound on $T_n$. One implication uses $P_n\le T_n$. Conversely, suppose $P_m\le b$ for all $m$. For $m\ge n$ every newly finished path has paid at least $n$, so
$$T_n\le P_m+n a_m\le b+n a_m.$$
If $T_n>b$, choose $m\ge n$ with $m(T_n-b)>nU$. This contradicts $m a_m\le U$. [pcc:unverified]

In real probability language, these nonnegative series have the same supremum by density of rational numbers. They give the expected time of a faithfully represented process. The real supremum interpretation is outside Lean. The cubic inequality concerns the upper estimate for the mean. It says nothing about the third moment. [pcc:unverified]

## What the controls establish

**Fair coin.** Use $d_0=0$, $a_i=2^{-i}$ and $d_{i+1}=2^{-i-1}$. At each step a balance of $2a_i$ pays $a_i$ and leaves $2a_{i+1}$. This proves the two-unit upper bound directly from local payments. A separate induction gives $T_n=2-2(1/2)^n$. The [control](Tails.lean#L429) checks a nonempty synthetic model against all fields of the old input contract. All ticks here belong to one initial computation. This example exercises the interfaces and makes no assertion about a curve. [pcc:unverified]

**A stall.** Put $d_0=1/2$, $a_i=1/2$ and $d_{i+1}=0$. Then $P_n=0$ for all $n$, while the cutoff identity gives $T_n=n/2$. For each $n$, an initial budget $n$ and multiplier $c=n+2$ fit that cutoff. [Lean checks](Tails.lean#L520) that no fixed $c$ supplies all cutoffs at the same remaining parameters. Changing the order of these quantifiers can conceal infinite expected time. [pcc:unverified]

**Where the charges go.** Two coin steps cost $3/2$. The sample book in #8397 has a total of 17 and a one-time account of just 1. [The ownership test](Tails.lean#L551) rejects it. A second test rejects a setup charge when there is no setup account. [pcc:unverified]

**Offline replay.** With Lean 4.35.0, Bash, GNU tools and the [pinned inputs](sources.sha256) installed, run in this study directory. No S3 or network access is needed. [pcc:unverified]

~~~sh
sha256sum -c SHA256SUMS
./replay.sh --fresh
~~~

The script checks the three-step costs, proves that $7/4$ cannot be replaced by $3/2$ for the coin and deliberately tests the changed statement against the original proof. The [audit](audit.log) includes generated declarations. See the [proof map](PROOF_MAP.md) for exact scope. [pcc:unverified]

## What remains for the public P-61 benchmark

The [specialization](Tails.lean#L329) uses $p=2^{61}-1$, $h=420$, $L=61$ and supplied order $r=2305843010027268529$. It still quantifies over the law and assumes its evidence. No field arithmetic or cryptographic code runs in this study. [pcc:unverified]

| Obligation | Status |
|---|---|
| Uniform bound through every cutoff | Checked given local inequalities or direct coverage |
| Probability of still running | Tends to zero for a law satisfying the hypotheses |
| Faithful execution and labels | Need an implementation and a simulation argument |
| Full trial probabilities, geometry and prices | Remain inputs, including unsuccessful work |
| Output correctness and actual performance | Require independent verification and measurement |

**Counting dependency.** The [fixed-arity statement audit](https://github.com/isogeny-labs/crypto/blob/0800def83e84bb3bbd27895a4a24b667a2ac1633/research/prime_cube_threshold_20261207/V2_COUNTING_STATEMENT_AUDIT.md) distinguishes the external theorem from the admitted challenge statement. Its rate quantifies over an unspecified constant. The prior [dispatch analysis](../p61_interval_cost_20261215/REPORT.md) finds at least $3.77\cdot10^{30}$ source steps per count in the literal short branch. That is a cost in the proof's source language. Other implementations require their own analysis. [pcc:unverified]

A cold comparison must include one-time construction, setup retries, unsuccessful queries, witness checks, relation collection, matrix attempts, final verification and all other work. The interval estimates do not answer the [original Dickson question](https://github.com/isogeny-labs/crypto/pull/5289). Neither a verified one-target time nor a matched Pollard rho measurement is supplied here. [pcc:unverified]
