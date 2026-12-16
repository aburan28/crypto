# How many random bits does setup need?

**Fewer than 757 fair bits in expectation** suffice to select a retained position in the P-61 setup model under the hypotheses below. This includes out-of-range words, rejected positions and fresh attempts. A single run can consume more. The bound covers random input alone. Computing weights, building a table and performing online work remain separate expenses. [pcc:unverified]

The [earlier study](../p61_setup_cost_20261215/REPORT.md) derives the law to be sampled. Let $N>0$ be the number of raw positions. Position $i$ has rational weight $w_i$ between zero and a common cap $W$. Let $Z$ be their positive sum and $\alpha=Z/(NW)$. Each retained position must have mass $w_i/Z$. Equal records at different positions still contribute separately. [pcc:unverified]

**One attempt.** Read $L=\lfloor\log_2 N\rfloor+1$ independent fair bits as a word in $0,\ldots,D-1$, where $D=2^L$. Start again if the value is at least $N$. Otherwise propose that position and perform the comparison below with fresh bits. Start again on rejection. The [range proof](BitRange.lean) shows there is exactly one word for each eligible position. This width convention intentionally uses an extra bit at powers of two. [pcc:unverified]

**The rational comparison.** Begin at $p=w_i/W$. Compute $b=1$ if $p\ge1/2$ and $b=0$ otherwise. One fair bit chooses between stopping with answer $b$ and continuing at $2p-b$. Answer one means accept. The rule keeps the continuing branch even at both endpoints. This makes its expected length independent of the weight. [pcc:unverified]

At depth $k$ the remaining path has probability $2^{-k}$. If $p_k$ is the residual value on that path, the probability already accepted is $p-2^{-k}p_k$. The expected number of bits read so far is $2(1-2^{-k})$. The [proof](BinaryCoin.lean) bounds $p_k$ in the unit interval. Thus the full acceptance probability is $p$ and the mean length is two. [pcc:unverified]

## How the retries enter the cost

Each block reaches the comparison with probability $N/D$ and accepts position $i$ with probability $w_i/(DW)$. Its total success probability is $s=Z/(DW)$. Its expected bit charge is $L+2N/D$. Each fresh block after a failure has the same law. [pcc:unverified]

For a one-block mean charge $u$, the expected charge through at most $j+1$ blocks is $u+(1-s)T_j$ with $T_0=0$. The [retry proof](RetryBits.lean) shows convergence to $u/s$. A block's charge can depend on its result. The independence assumption concerns the fresh bits after a retry. Applying the formula to each charge or indicator gives the [following limits](Lottery.lean). [pcc:unverified]

| Quantity through acceptance | Mean or probability |
|:---|---:|
| Raw words, including out-of-range words | $D/(N\alpha)$ |
| In-range proposals, including rejected ones | $1/\alpha$ |
| Final position is $i$ | $w_i/Z$ |
| All fair bits | $(LD/N+2)/\alpha$ |

**Specialization.** The [family theorem](Sampling.lean) assumes the signed family data, a binary zero-label indicator, a nonsingular primary curve and both Hasse estimates. It supplies the prepared law for any admissible rate data. It uses the mass bound $NW\le12Z$. The local splitting assumptions for later online work are unnecessary here. Since $D\le2N$, the mean is at most $12(2L+2)$ bits. [pcc:unverified]

For field size $2^{61}-1$ the raw positions are indexed by nonzero field elements. Exactly two words are out of range, since $N=2^{61}-2$ and $D=2^{61}$. Keeping the exact ratio in the factor-12 bound gives [pcc:unverified]

$$
12\left(\frac{61\cdot 2^{61}}{2^{61}-2}+2\right)
=756+\frac{1464}{2^{61}-2}<757.
$$

Lean takes the limit of each comparison, then the limit in the number of blocks. It assumes fresh independent fair bits for this interpretation. A proof about a particular generator or about truncating the entire run at a single bit limit would require further work. [pcc:unverified]

## Why a remainder can change the answer

With three raw positions, a two-bit word has four possible values. Reducing it modulo three assigns the extra value to the first position. The subsequent weight test preserves a trace of this bias. In the example below, the first position rises from $1/6$ to $2/7$. [pcc:unverified]

![Retained probabilities for three positions with weights 1, 2 and 3 and cap 3](draws.png)

**Independent check.** A [Rust program](controls.rs) solves one linear system for each of six synthetic cases. A state consumes one bit. States track unfinished words and comparison remainders. It checks every equation in exact arithmetic and compares the start values with the formulas. The [kernel examples](BitChecks.lean) test the unequal case, the biased alternative and the comparison endpoints. [pcc:unverified]

| Weights and cap | States | Bits with rejection | Bits with remainder |
|:---|---:|---:|---:|
| $(0,2,2,4)$ and 4 | 27 | 16 | 10 |
| $(1,2,3)$ and 3 | 15 | 7 | $48/7$ |
| $(1,1,1)$ and 1 | 9 | $14/3$ | 4 |

Only the four-position control preserves the target law under the shortcut. Its eight raw words give equal multiplicity. The [CSV](controls.csv) includes all probabilities and costs. These are synthetic arithmetic checks. No timing or discrete-log speedup follows. [pcc:unverified]

**Reproduce.** Keep the sibling directories together. Use Git, Lean 4.35.0, Rust and GNU/Linux. Run the commands below in the study directory with public dependencies. No S3 access is needed. [pcc:unverified]

~~~sh
lake exe cache get
./replay.sh
~~~
