# Which collisions need a geometric bound?

Two entries of the [interval energy model](../p61_interval_expectation_20261215/Interval.lean#L309-L329) now follow from finite counts. One relates the number of words to the number of targets. The other separates pairs related by permutation from the remaining collisions. The [constructor](Model.lean) supplies these inequalities for each model, even when its restricted language is empty. [pcc:unverified]

The [population theorem](Projection.lean) still needs a geometric estimate. At every ordered tuple of fourteen labels there must be at most **114,688 distinct projected residual events**. Lean proves that this ceiling suffices. It also identifies what the numerical degree certificate can establish on its own. [pcc:unverified]

![An exhaustive example with signed integer letters](pairs.png)

Here words have length three. The first two letters have different absolute values and no word contains both signs of one letter. The output is the ordinary integer sum. The [control](word_control.csv) counts collisions as ordered pairs, including a word paired with itself. Removing the residual would give a false inequality in this example. [pcc:unverified]

The seven-letter case uses the same counting principles. These finite controls measure neither coverage on P-61 nor execution time. The exact seven-sum question in [PR 5289](https://github.com/isogeny-labs/crypto/pull/5289) remains open here. [pcc:unverified]

## From letters to an energy record

**Words.** Let $f$ be the number of signed letters and let taking the opposite be a fixed-point-free involution. After the first letter, exclude that letter and its opposite. After $k\ge2$ letters, exclude all previously seen opposites and an extra set of at most two letters supplied for that prefix. The [prefix count](Growth.lean) gives at least [pcc:unverified]
$$J=f(f-2)(f-4)(f-5)(f-6)(f-7)(f-8)$$
words, with subtraction truncated at zero. The [rule](Rule.lean) allows repetitions after the second position. Overlapping exclusions can only increase the available choices. [pcc:unverified]

**Coverage.** Write $L$ for this language and $S$ for the size of a supplied target set containing all its outputs. For the fiber sizes $a_t$, the number of ordered collisions is $D=\sum_t a_t^2$. Thus [Cauchy-Schwarz](Coverage.lean) gives [pcc:unverified]
$$J^2\le |L|^2=\left(\sum_t a_t\right)^2\le SD.$$

**Pairing.** Negate the right word. If all fourteen positions match in opposite pairs, every pair crosses the two words because neither contains an opposite pair internally. The [involution proof](Pairing.lean) gives a permutation, and any permutation gives a pairing. A repeated letter can give multiple permutations for a single word pair. Therefore the paired subtotal is at most $7!|L|$. If $R$ counts all other collisions, the [split](Energy.lean) gives [pcc:unverified]
$$D\le 5040|L|+R\le 5040 f^7+R.$$

**Actual lifts.** The [letters](Lifts.lean) consist of a label and a root of its scaled cubic. With no root of the original cubic at height zero, negation acts freely. The alphabet has size at most twice the label count $h$. The [weights](Weights.lean) handle $f\le8$ separately. This supplies the fit and cap conditions and identifies $f$ with the count in the [two-trace proof](../p61_lift_mean_20261215/REPORT.md). [pcc:unverified]

## What the certificate can prove

For each pair of label sequences, take all unpaired collisions across nonzero scalings $u$. Keep $u^{-2}$, the labels and **both ordered lists** of ordinates divided by $u^3$. The [projection](Projection.lean) checks the curve equation after this normalization. At a fixed $u$, the original letters can be recovered uniquely. Equal projected events require equal squares of the scalings, so at most two events map to any one projected event. Counting only distinct values of $u^{-2}$ could lose sign multiplicity. [pcc:unverified]

Let $X$ count distinct projected events for a single tuple. The [scope check](Certificate.lean) proves an equivalence for the [earlier numerical record](../p61_projective_degree_20261215/Orders.lean). When the three auxiliary counts are free, such a record exists exactly when $X\le114688$. For the reverse implication a list of 57,344 copies of 2 supplies the sampled orders. This arithmetic witness provides no evidence that the listed orders occur on the geometric cover. The [paper argument](../p61_projective_degree_20261215/REPORT.md) is a separate input. [pcc:unverified]

Assuming the ceiling, [partitioning the events](Residual.lean) by the $h^{14}$ ordered label tuples and using $h^7\le q-1$ in a field of order $q$ yields [pcc:unverified]
$$\sum_{u\ne0} R_u \le 2\cdot114688\,h^{14}
       \le (q-1)\,14\cdot4^7h^7.$$

The [family](Assemble.lean) requires nonzero labels, $B\ne0$, odd characteristic, no cubic root, $h\ge32$ and $q\ge32^7$. Its mean and weight results use ellipticity and both Hasse estimates. The zero-label parameter lies in $[0,1]$. The population result additionally assumes the order bounds, acceptance identity and model correspondence. The table still needs to represent the intended prefix exclusions, group sums and successful targets for the curve application. No phase prices are inferred. [pcc:unverified]

## Independent checks and replay

The [Rust check](word_control.rs) uses integer sums on signed letters from 1 through $m$ with either sign and no extra prefix exclusions. For every ordered pair it searches for an opposite matching and compares the answer with equality after sorting. It separately squares the fiber counts and verifies the exact split. Across the seven controls all 189,568 pairs agreed. The length-seven case has only four letters, so its truncated lower bound is zero. It checks the pairing logic but gives no evidence for the large-alphabet regime. [pcc:unverified]

| $m$ | Length | Words | Targets | Collisions | Paired | Residual |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 2 | 8 | 4 | 16 | 16 | 0 |
| 2 | 3 | 16 | 7 | 40 | 32 | 8 |
| 2 | 4 | 32 | 10 | 112 | 96 | 16 |
| 3 | 2 | 24 | 10 | 64 | 48 | 16 |
| 3 | 3 | 96 | 17 | 752 | 384 | 368 |
| 3 | 4 | 336 | 23 | 6528 | 2688 | 3840 |
| 2 | 7 | 256 | 20 | 4272 | 4032 | 240 |

The [Lean controls](Examples.lean) include an empty language and four words with fiber sizes 1, 2 and 1. A negative control allows both signs inside a word. The words $(+a,-a)$ and $(+b,-b)$ for distinct labels admit a complete matching yet no permutation. [pcc:unverified]

**Replay.** Keep the sibling directories together. Use Lean 4.35.0, Git, Bash, GNU coreutils and Rust (tested with 1.100.1). The first command prepares public dependencies. No S3 is required. [pcc:unverified]

~~~sh
lake exe cache get
./replay.sh
~~~

The [script](replay.sh) verifies the file hashes and Mathlib revision, rebuilds the Rust check, compares the CSV, builds the study, compares the [axiom audit](audit.log) and runs [kernel replay](kernel.log). See the [proof map](PROOF_MAP.md) for individual dependencies. [pcc:unverified]
