# Testing a fixed assignment at overlapping pairs

Condition on the [shared-sum event](SPREAD.md) and on enough endpoint successes. The endpoints are still independent uniform samples. Work with one fixed set S and its first raw representatives. All estimates below are uniform in these data. We use the bounded differences inequality for independent inputs, with one-sided tail exp(−2u²/Σ c_i²) when changing input i changes the statistic by at most c_i. See [the MIT probability notes, bounded differences](https://sammy-luo.github.io/18-226/probmethod_notes.pdf).

## Bridge coverage

For uniform x and independent uniform u in S set y=T₁−u−x. Conditional on u, x and y are separately uniform. Each has probability k/r to equal one of the distinct shared entries, and x=y has probability 1/r since r is odd. Thus the mean fraction of physically invalid choices of u for x is at most (2k+1)/r. Except on a fraction ≤2(2k+1)/r of x, at least half of S supplies a valid partner. For such an x one uniform bridge independently hits with probability ≥0.45δ by injectivity of u↦y.

For each side, let the uncovered mass be the fraction of all possible x with no valid first-representative bridge among the B candidates. Its expectation is at most

    2(2k+1)/r + exp(−0.45δB) ≤ 1/2048

eventually. Replacing a bridge point affects at most 2|S| possible x because any served x is obtained from some sum in S. The squared differences sum is ≤B(2.2δ)²=O(δ). The chance that uncovered mass exceeds 1/1024 is exp(−Ω(1/δ)). Use both sides. No conditioning is placed on the later validation samples.

For each covered left x, let j(x) be the chosen right bridge index and u(x) the residual. A common assignment specifies every shared label, both bridge arrays' labels and the tags. The corresponding left label is forced to be

    f(x)=z₁−label(j(x))−h(u(x)),

where h is the sum of the shared labels on a first representative. Define g(y) using left bridges for right y. Extend both by zero off coverage. The occurrence labels for two equal physical validation points need not be identified. The same deterministic choice of bridge for the same physical point forces the same value whenever the corresponding bridge rows pass.

## A sparse graph of violated equations

Fix a common assignment with z outside Y₀ before exposing the validation samples. On a slice s given by [the increment test](RIGIDITY.md), more than 1/32 of the independent x,u pairs fail the ambient equation. Remove pairs with either endpoint uncovered or with a physical repetition. This loses at most 2/1024+(2k+1)/r by uniform marginals. Identify the remaining pairs with edges (x,y) via y=T_s−u−x. Their density in the entire r by r bipartite product is at least

    (|S|/r)(1/32−2/1024−(2k+1)/r) ≥ δ/128

eventually. Their maximum degree on either side is ≤|S|≤2δr. Every such edge corresponds to an actual selected test row inconsistent with the two selected bridge rows under the given common assignment.

## Disjoint witnesses in groups

Sample R left and R right validation occurrences independently with replacement for one scheduled group. The expected number of failing edges from the chosen slice is at least δR²/128≥R/128. Two edges sharing a vertex both fail with probability at most (2δ)² by conditioning on that vertex and exposing the other two independently. The expected number of unordered incident pairs is ≤2R binom(R,2)·4δ²≤16R. This argument uses the labels determined by the common assignment before the draws. It does not assume that all edge indicators are independent.

Thin the failing edges independently with probability p₀=2^−12 for analysis only. Dropping one edge per incident pair leaves a matching. The expected maximum matching size is at least

    p₀ R/128 − 16 p₀² R = 2^−20 R.

Sum the maxima over the disjoint groups. Changing one validation occurrence changes this sum by at most one, since removing that vertex leaves the same induced graph. Thus, for the fixed assignment, the sum is at least 2^−21 n except with probability ≤exp(−2^−42 n) by bounded differences on 2n independent variables. Equal physical endpoints at different addresses still count as independent draws. The matching uses distinct validation **occurrences**. It is only a certificate of inconsistency in the analysis.

The next step [removes the dependence on the unknown assignment](RANK.md). A union over all field labelings would lose a factor of order b in sample size. The subset argument avoids that loss.
