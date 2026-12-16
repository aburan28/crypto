# Rank growth after conditioning and robustness to deletions

The [sampling estimate](SAMPLE.md) rules out one predetermined wrong common labeling on a fresh block with probability at least γ. Here we upgrade the quantifiers. In particular the theorem covers the label assignment selected **after** all blocks, even though a single affine pair cannot support an exponential avoidance estimate for arbitrary many entries in one pool.

## Which rank increases?

Use one variable for each shared occurrence, the optional reference, and each tag. The common dimension D satisfies D≤d₀. Keep each block's private endpoint variables separate. Write the block of signed equations with terms moved to the left as

    A_i v + B_i u_i = 0,

where v has D entries and u_i has t entries. Pick a row basis P_i of the left kernel of B_i and impose P_i A_i v=0. These are necessary and sufficient for extendibility on this block by the elementary column-space criterion. Use all selected rows that exist, even on an incomplete block. If every pattern is present the reference or base equations already determine each private variable. In general elimination needs at most t local pivots and each resulting constraint expands into at most t+1 original rows. Distinct blocks have disjoint private variables by occurrence indexing.

Thus the surviving common label space after j blocks is the nullspace of the stacked reduced matrices. Projecting it onto the tag coordinates gives the same feasible tags as the full matrix. More explicitly, let M′ be the stacked reduced matrices restricted to n_c=D−q common point columns, and F′ the whole stack including tags. Then

    rank M       = Σ rank B_i + rank M′,
    rank[M | H]  = Σ rank B_i + rank F′.

Changing the sign of the tag columns changes neither formula. Local row reduction isolates the private pivots, and the remaining rows are the displayed common constraints. One must add the private ranks when reporting actual point ranks. A diagnostic upper bound for rank M′ in W is n_c−(k−1) since the sum of the coefficients in each shared pool is the same. In U the coefficient on C in a reduced row equals twice each such sum. Indeed net cancellation of the two private columns implies the two reference row totals are each the negative of the total of the test rows. Thus rank M′≤n_c−k there when all shared pools are nonempty.

Before a fresh block, if g=0 the common space projects onto every z. Choose a surviving v with z outside Y₀ using only the history. The [fresh block estimate](SAMPLE.md) shows with conditional probability ≥γ that this v has no extension, hence at least one new constraint lies outside the prior common row span. This charges **new** rank even in the quotient by all previous equations. There are at most a+t selected rows in one block. A single exposure yields only constantly many constraints here. We buy enough independent blocks explicitly. There is no assertion that an entire large affine interval behaves like that many independent exposures.

## Conditional batches and simultaneous deletion

Call an exposure successful if g was already one or the augmented common rank increases. Let Z be the number of successes among B future independent blocks. Repeated conditional expectation gives

    E[exp(−Z) | history] ≤ (1−(1−exp(−1))γ)^B.

Indeed a zero-one indicator of conditional success probability p has conditional exponential moment 1−p(1−exp(−1)). This proof does not require independent success flags. Until stopping, a batch of B exposures thus supplies at least γB/4 new rank or reaches g=1 except with probability ≤exp(−γB/3). This applies after arbitrary valid earlier constraints on the common space that preserve the unavoidable tag assignments, provided the new endpoints are fresh and the earlier constraints do not involve their private variables.

Fix any h of the L block indices to delete in advance and run the process on the rest. Failure of the projected direction implies Z≤D, so its probability is at most

    exp(d₀ − (1−exp(−1)) γ(L−h)) ≤ exp(−γ L/2).

Here γL≥32(d₀+b) and h≤γ² L/128. For h>0 the log of the number of such sets is at most

    h log(e L/h) ≤ γ² L log(128e/γ²)/128 ≤ γ L/8,

with natural logarithms. The last bound follows by maximizing γ log(128e/γ²) on (0,1]. The h=0 case costs nothing. Union and monotonicity give success for every deletion of at most h blocks with exception ≤exp(−3γL/8), conditional on the good initial data. This closes the gap between a fixed assignment and a postselected one. No future data are exposed to the rank process in the fixed-deletion proof.

If any labeling with wrong tags failed in at most h blocks, deleting these blocks would preserve it. This contradicts the last conclusion. Every such labeling therefore violates more than h selected rows, also before projection onto common variables. The selected population has at most (a+t)L rows. Under the [raw volume event](SAMPLE.md) the fraction of violated rows even among all admissible rows is at least

    γ² / (128 exp(1) b³ μ (a+t)).

This is Ω(b^−9) in U and Ω(b^−11) in W. Use h+1>γ²L/128. Extending a labeling of merged points to identical occurrence labels preserves all its evaluations. Hence the conclusion holds on the merged system as well, with multiplicities indexed by formal rows. The deletion and fractional claims count indexed occurrences. Simply identifying identical physical equations and deleting their multiplicity could change fractions.

## Certifying a direction

At the first nonzero tag image from ordinary elimination on common point columns, a dependence uses at most n_c+1 reduced rows. Back substitution yields at most (t+1)(n_c+1) original rows and zero total on every private column. Recheck all original tags, coefficients, filter images, sums and cancellations on occurrences and physical points. The customary point-column circuit argument in [G24](../g24/LOWER.md) also bounds some useful dependency by rank M+1. Neither statement implies full column rank or shortest support. There is no dependence on unobserved private labels in these operations.
