# How much of the interval cost argument is checked?

15 December 2026 · [PR #8397](https://github.com/isogeny-labs/crypto/pull/8397) · [Plan](PLAN.md) · [Lean](Interval.lean) · [Proof map](PROOF_MAP.md) · [Ledger](charges.csv) · [Replay](replay.sh) · [pcc:unverified]

**Result.** Lean checked the implication from a set of local assumptions to a uniform cube-root bound on finite expected work. The proof charges for unsuccessful queries, retries and setup. It allows expensive failures to be correlated with the outcome. It requires an upper price for the total work across outcomes at each step. [pcc:unverified]

![The formal result combines trial costs with bounds on expected numbers of draws and retained rows. A machine still has to meet the local assumptions.](proof.png)

**For P-61**, the prior interval estimates imply 689,028 to 82,190,812 counting calls in expectation. The arithmetic replay confirms this range. The literal program has a source cost above $3.77\cdot10^{30}$ steps per call even on misses. Those units do not give a wall time. [pcc:unverified]

This checks part of [#8357](../p61_interval_m7_20261215/REPORT.md), the short-interval alternative. The [Dickson-root question](https://github.com/isogeny-labs/crypto/pull/5289) uses a different alphabet. Its complete counting problem remains open. [pcc:unverified]

## What the theorem says

Use a natural field-size parameter $p$, $h=\lfloor p^{1/7}\rfloor$, $H=h+1$, and binary width $L$. Put $t=(L+1)^k$ for a fixed natural $k$. Two other fixed natural constants are a price multiplier $c$ and a volume multiplier $j$. A book is a finite record of event masses and their expected charges, all nonnegative rationals. It can aggregate whole sets of histories. [pcc:unverified]

For every $k,c,j$ the [uniform theorem](Interval.lean#L708) supplies a single natural $K$ for all sizes with $1\le h$, $h^7\le p$ and $2^L\le 2p$. For every book satisfying the inputs below it gives a natural upper bound $U$ such that
$$\text{work}\le U,\qquad U^3\le Kp.$$
The proof uses $U=12c(j+1)H^2t$. It cubes an upper bound on a mean. No third moment of runtime is assumed. The theorem does not quantify over curves or prove the existence of an implementation satisfying the inputs. [pcc:unverified]

### Which prices enter

| Quantity | Assumed upper bound |
|---|---:|
| One-time work, including construction | $cH^2t$ |
| Setup trial price times its retry multiplier | $cH^2t$ |
| Base price per draw, including a negative answer | $cHt$ |
| Extra price per hit, including witness checks | $cHt$ |
| Price per matrix attempt, successful or failed | $cH^2t$ |
| Remaining verification and other work per block | $cH^2t$ |

Additionally, the accepted-model average of the required rows per block is at most $jH$. A separate inequality on energy and mean weight implies that the average draw bound is at most $jH$. The price bounds must hold after including every operation, including random bits and memory handling in the chosen cost model. No hidden table is priced at zero. [pcc:unverified]

## How failures enter the cost

For an event with entry mass $a$ and exit mass $e\le a$, let $F$ and $P$ be its expected contributions from failures and successes. They already include their probabilities. The [local contracts](Interval.lean#L457) require
$$a\le m e,\qquad F+P\le ua+ve.$$
Here $m$ bounds the reciprocal of the success probability, $u$ is a base price and $v$ is an extra price on success. Adding the inequalities across events bounds their aggregate cost by $(mu+v)\sum e$. [pcc:unverified]

For an accepted model with mass $\pi$, let $n$ be its required row count and $r/S$ its mean draws per hit. The retry bounds of [#8357](../p61_interval_m7_20261215/REPORT.md) imply the following contracts, with a factor two used for simplicity. They are hypotheses in the Lean book. [pcc:unverified]

- Successful block mass is at most $\pi$. Block entries total at most $2\pi$.
- Each entered block consumes at most $n$ hits. Thus the draw mass is at most $2\pi n r/S$.
- At most one matrix attempt exits successfully per block. Attempt mass is at most twice the entered block mass. [pcc:unverified]

Write $D=\sum\pi n r/S$, $N=\sum\pi n$. Pay one-time cost $C_0$, setup price $C_s$ at multiplier $m_s$, draw and hit prices $C_d,C_w$, matrix price $C_m$ and verification price $C_v$. The [sum over models](Interval.lean#L564) gives
$$\text{work}\le C_0+C_s m_s+
  2(C_dD+C_wN+2C_m+C_v).$$
This keeps the same model through retries. The draw average uses each model’s own row count and reciprocal hit probability. No independence of cost and success is used. [pcc:unverified]

The [failure control](Interval.lean#L618) gives an event with exit probability one half, zero successful work and cost above any prescribed rational level. Counting only successful work loses the bound. A separate abstract example charges 17 units against a 49-unit ceiling. It checks the accounting algebra alone. [pcc:unverified]

## What sampling and geometry must supply

In the interval argument $f$ is the number of signed lifts on labels one through $h$. The indicator $z$ records whether zero lifts. Write $n=f/2+z+1$. On $f>8$ put
$$J(f)=f(f-2)\prod_{i=2}^6(f-2-i),\qquad W(f)=J(f)^2/n.$$
Set both to zero for integral $f\le 8$. The clipped weight is $w=W(\min(f,h))$. For $f>h\ge9$ the [clipping proof](Interval.lean#L277) gives
$$w\le W(f),\qquad w f^7\le W(f) h^7.$$
For $f\le h$ the first is equality and the second follows from $f^7\le h^7$. [pcc:unverified]

Let $E$ count equal-sum pairs, $S$ be the number of successful targets, and $R$ the residual energy allowance. The argument requires $J^2\le SE$ and $E\le5040 f^7+R$. Neither is proved from a curve here. Positive $w$ implies $S>0$. By multiplication and clipping,
$$w n r/S\le r(5040 h^7+R).$$
Discarded models contribute zero. Suppose the unweighted mean of $w$ is at least $w_0>0$ and the unweighted mean of $R$ is at most $R_0$. On a finite uniform model list with accepted masses $w/\sum w$, the [weighted sum proof](Interval.lean#L412) gives
$$D=\frac{\sum w n r/S}{\sum w}\le\frac{r(5040h^7+R_0)}{w_0}.$$
The hypothesis for $D\le jH$ is the corresponding denominator-cleared inequality. [pcc:unverified]

For example, $r\le256h^7$, $R_0\le28\cdot4^7h^7$ and $h^{13}\le4^{14}w_0$ suffice with $j=256(5040+28\cdot4^7)4^{14}$. The [scale lemma](Interval.lean#L732) checks that implication. In the paper analysis the last bound follows for $h\ge32$ if $w_0=W(h/2)$ is justified, since all seven factors are at least $h/4$ and the denominator is at most $h$. The moment estimates leading to such a choice remain external. [pcc:unverified]

## From the encoded length to a cube root

The fixed-arity [counting statement](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L109_CountChallenge.lean#L17-L70) allows a separate machine at each arity and a separate constant for each rate. At arity seven and rate parameter 42 the assumed step ceiling at length $\ell$ is $C\,2^{\lfloor\ell/42\rfloor}$. The [solution theorem](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L132_Final.lean#L132-L149) has a prior [comparison receipt](https://github.com/isogeny-labs/crypto/blob/37d9c41017d9d703708d5003c2d4086b65d9f524/research/prime_cube_threshold_20261207/a0_isolated_replay_20261209/v2_counting_official_compare_0.log). We did not replay that external proof. [pcc:unverified]

The [length lemmas](Interval.lean#L32) bound seven times the binary width of $H$ plus seven sign bits by $L+20$. Five reduced-width data fields and five separators give $\ell\le6L+25$. With $p<H^7$ and $2^L\le2p$, the natural arithmetic implies
$$C\,2^{\lfloor\ell/42\rfloor}\le 2CH.$$
This includes a valid query returning zero. To use the price bound on page 2, one still needs polynomial overhead in $L$ for machine simulation, multiple calls per witness and surrounding work. The proof applies the assumed rate to numerical widths. It does not import the machine semantics. [pcc:unverified]

### An explicit uniform constant exists

Set $B=12c(j+1)$ and $U=BH^2(L+1)^k$. The [growth proof](Interval.lean#L122) groups bits into blocks of length $m+1$ to show $(L+1)^m\le(m+1)^m2^L$. With $m=21k$, $H\le2h$ and $h^7\le p$ this gives
$$U^{21}\le B^{21}2^{42}(21k+1)^{21k}\cdot2p^7.$$
Using the coefficient on the right as a deliberately loose natural $K$ yields $U^3\le Kp$. Neither the machine constant $C$ nor the price multiplier $c$ is known numerically. The integer majorant provides no crossover size. [pcc:unverified]

## Applying a finite result to retries

The Lean result concerns **finite lists of trial events**. To use it for expected cost in a process with no fixed duration, truncate by number of entered trials. An included trial contributes its full outcome distribution, even for paths that fail or finish late. Stopping the charge at an arbitrary elapsed time could count starts but omit exits. Then the progress inequality can fail. [pcc:unverified]

For example, include the first $M$ setup trials, and for each accepted model the first $M$ blocks with the first $M$ draws and matrix attempts per block. Follow the underlying process without changing it. Keep the full eventual model mass as an upper bound even when a retained setup prefix has smaller exit mass. Count the complete local charge and outcome for each included event. Each block's own price excludes the nested draw and matrix work, which has separate entries. [pcc:unverified]

If these books satisfy the hypotheses for every $M$ and account for all work without double counting, their charged sums grow to total work. Monotone convergence gives the same expected upper bound. This is a paper step. The Lean theorem concerns rational entries. Applying it with general real costs would require an appropriate extension or rational majorants preserving the contracts. [pcc:unverified]

Termination also needs justification. For a fixed positive conditional success bound $\delta$ the chance of $M$ successive failures is at most $(1-\delta)^M$, provided each entered trial terminates. On each positive-weight model the assumed hit probability $S/r$ is positive. One must establish those progress and local termination properties for the actual process, as well as the correctness of its output. See the [earlier round-cost discussion](https://github.com/isogeny-labs/crypto/blob/37d9c41017d9d703708d5003c2d4086b65d9f524/research/prime_cube_threshold_20261207/ROUND_COST_AUDIT.md). [pcc:unverified]

The intended setting of [#8357](../p61_interval_m7_20261215/REPORT.md) is a public test family over prime fields of characteristic above three, with nonsingular short Weierstrass models, both coefficients nonzero, known odd prime full order and a generator. That report supplies a paper argument. The new module does not discharge the curve-specific assumptions of that argument. [pcc:unverified]

## What is priced for the public P-61 test

Here $p=2^{61}-1$, $h=420$, $H=421$, and the supplied order is $r=2305843010027268529$. The formal length check gives 70 prefix bits, 380 symbols at the full upper envelope and 376 in the separate internal length. The factor at the full envelope is 512, still multiplied by an unknown $C$. [pcc:unverified]

[The rational control](ledger.cpp) checks 23 entries against the [interval ledger](../p61_interval_m7_20261215/ledger.csv) and [dispatch ledger](../p61_interval_cost_20261215/dispatch.csv), and supplies six additional quantities. The table gives outward bounds on expectations for the weighted rule. [pcc:unverified]

| Phase | Expected count or bound |
|---|---:|
| Setup lift tests | at most 597 |
| Draws including misses and retries | 689,028 to 82,175,062 |
| Misses including the identity | above 688,803 |
| Prefix counts, including witness recovery | 689,028 to 82,190,812 |
| Retained rows with retries | at most 226 |
| Matrix attempts with retries | below $1+4\cdot10^{-16}$ |

For $n\le422$, the earlier matrix argument gives success at least $s=1-421/(r-1)-423/r$. The exact attempt bound is $r/((r-1)s)$, including block retries. The [exact fractions](charges.csv) show why the retry multiplier is small. This leaves the bit cost of the matrix itself unmeasured. [pcc:unverified]

### What the finite dispatch rules out

The [literal short branch](../p61_interval_cost_20261215/REPORT.md) alone costs above $2.60\cdot10^{36}$ source steps in expectation at the lower bound on counts. The separate compiled selector costs above $2.06\cdot10^{63}$ program steps. These are two accounting levels of a specified implementation and cannot be added or read as seconds. They do not limit a different implementation. The native controls did not perform a full P-61 query. [pcc:unverified]

## Reproducing the checks

Run from the study directory with the [pinned sibling files and audit tools](sources.sha256) in place. Use Lean 4.35.0, g++ 14.2 or a compatible C++20 compiler with GMP development files, Bash and GNU core utilities. No S3, new sample or network is needed with the tools installed. [pcc:unverified]

~~~sh
sha256sum -c SHA256SUMS
./replay.sh --fresh
~~~

The [script](replay.sh) compiles with warnings treated as errors, checks the abstract theorem and a P-61 size specialization still conditional on its inputs, compares all printed axioms and runs the repository's transitive axiom auditor. The fresh option replays all imported declarations from an empty kernel environment. The default replays the module against its imports. It also compares optimized and checked C++ outputs byte for byte. [pcc:unverified]

The [proof map](PROOF_MAP.md) distinguishes the 31 printed results from the [audit](audit.log) of 107 declarations, which includes generated lemmas. No extra trusted declarations were needed. The repository gate can also be run in the full checkout. [pcc:unverified]

~~~sh
tools/lean/proof-gate.sh \
  research/p61_interval_expectation_20261215/Interval.lean
~~~

The compiler release was checked against the published Linux archive SHA-256. The [toolchain pin](lean-toolchain) matches the external statement's version. The new module imports only the standard library. [pcc:unverified]

A measured comparison still needs a finite implementation meeting the count specification, a verified single public target and a matched Pollard rho run. Setup, online successes and misses, witness verification, collection, matrix work, retries and final checks all need elapsed times. Neither the formal implication nor the cost ledgers provide those measurements. [pcc:unverified]
