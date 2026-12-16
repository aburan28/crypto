# Distinct interval targets on P-61

**At least 5% of nonzero scales each have more than 2.88 trillion distinct positive affine targets.** Across all scales the mean count is at least **8,450,262,998,127**. These are [proved lower bounds](P61Density.lean) on the public P-61 test curve. [pcc:unverified]

**What counts once?** Fix a nonzero scale $u$. Scale each original affine target and apply the [seven-sum predicate](../p61_interval_targets_20261215/TargetTable.lean) on the corresponding model. Let $S_u$ count distinct original targets with a positive count. A target with multiple representations contributes one. The same target can be counted at another scale. Write $n$ for the entire group size including infinity. [pcc:unverified]

| Uniform over all nonzero scales | Interval family | P-61 |
|:---|---:|---:|
| Lower bound on mean $S_u/n$ | 1 in 3,065,000 | 1 in 272,873 |
| Lower bound on $S_u/n$ for at least 5% of scales | 1 in 12,500,000 | 1 in 800,000 |

The [family statements](TargetDensity.lean) require the [interval inputs](../p61_interval_targets_20261215/TargetFamily.lean) and a nonsingular primary curve. P-61 satisfies these hypotheses at width 420. The proof uses a lower bound on the number of eligible words from the signed lift count $f$. [pcc:unverified]

![The line below the growth bound lets us use a mean lift estimate.](density.png)

**Limit.** The result concerns the short interval. The fixed Dickson set in [#5289](https://github.com/isogeny-labs/crypto/pull/5289) is different. The proof supplies no way to evaluate a given query quickly and no runtime measurement. [pcc:unverified]

## Keeping the word count until it cancels

Fix one scale. Let $X$ be the number of [eligible ordered words](../p61_word_energy_20261215/Rule.lean) of length seven, and let $D$ count ordered equal-output pairs, including the diagonal. If $R$ counts those pairs left after removing matches by permutation, [coverage](../p61_word_energy_20261215/Coverage.lean) and the [pairing bound](../p61_word_energy_20261215/Energy.lean) give [pcc:unverified]

$$X^2\le S D,\qquad D\le5040 X+R.$$

**Keep the same $X$ in both estimates.** For every integer $k\ge2520$, the first inequality gives $2kX\le k^2 S+D$, including $S=0$. Substituting the second one leaves a nonnegative coefficient of $X$. Only now do we use $X\ge J(f)$, where $J$ multiplies the seven factors $f-a$ for $a=0,2,4,5,6,7,8$, each truncated at zero. The [result](FiberBound.lean) is [pcc:unverified]

$$(2k-5040)J(f)\le k^2 S+R.$$

**Lower bound from the lift mean.** For the P-61 width $h=420$ use the [supporting line](ProductTangent.lean) at 420, clipped from below at zero. Let $M$ denote the resulting value. [pcc:unverified]

$$M(f)=\max(0,J(420)+J'(420)(f-420))\le J(f).$$

The [lift mean](../p61_cubic_bias_20261216/P61Population.lean) is at least $420-5/10^6$, so the mean of $M$ is at least $J(420)-5J'(420)/10^6$. The [residual total](../p61_signed_extensions_20261216/P61Bound.lean) is at most $229376\cdot420^{14}$. Summing at $k=252665$ gives the claimed lower bound on the mean of $S$. [pcc:unverified]

**Why many scales qualify.** Call a scale good when $dS\ge n$. Write $G$ for the number of good scales and $N=p-1$. Every scale has $f\le 2h$, so $M$ has a fixed cap $C$. On a good scale charge at most $C$. Elsewhere use $dS<n$ in the local estimate. With $t=2k-5040$ this gives the [summed bound](GroupedBounds.lean) [pcc:unverified]

$$dt\sum M \le k^2 N n+d\sum R+dtCG.$$

Taking $k=430000$ and $d=800000$ forces $20G\ge N$. This uses the mean and the cap of the same lower bound. A mean alone would allow concentration on very few scales. [pcc:unverified]

## Independent checks and assumptions

**The exact predicate.** Its labels can include zero and its ordered chord conditions still apply. The [restricted language](../p61_interval_targets_20261215/TargetTable.lean) uses labels from 1 through $h$ and excludes further cases. Every output in this language has a positive count. Extra positive targets can only improve the lower bound. [pcc:unverified]

The [order estimate](OrderDensity.lean) counts infinity in the denominator and uses the cubic character estimate from [#8438](https://github.com/isogeny-labs/crypto/pull/8438). It requires no reported subgroup order. For P-61 the [explicit theorem](P61Density.lean) guarantees at least 115,292,150,460,684,698 qualifying scales, each with at least 2,882,303,746,333 distinct positive targets. It supplies no guarantee for one fixed target. [pcc:unverified]

**Finite controls.** We enumerated 2,402,280 allowed words across seven small alphabets. Two synthetic output maps isolate the effect of collisions. The table shows three of the [fourteen rows](controls.csv). [pcc:unverified]

| Letters | Output | Words | Targets | Residual pairs |
|---:|:---|---:|---:|---:|
| 2 | Checksum | 0 | 0 | 0 |
| 10 | Multiset | 326,432 | 2,160 | 0 |
| 10 | Checksum | 326,432 | 7 | 15,209,970,168 |

For the last row and $k=5040$, dropping $R$ would require $290304000\le177811200$. Keeping it passed all 84 cases. A [second check](bounds.rs) used direct products for 860,078 settings of the supporting line and independently recomputed the constants. [pcc:unverified]

**Replay.** Keep the sibling sources listed in [the proof map](PROOF_MAP.md). From this directory, with Lean 4.35.0, Git, Rust and GNU/Linux, run [pcc:unverified]

~~~sh
lake exe cache get
./replay.sh
~~~

The script checks both CSV files, builds the modules and compares the audit and kernel logs. It uses pinned public packages without S3. The cold setup, unsuccessful queries, witness checks, relation collection, linear algebra and verification still require measurement. [pcc:unverified]
