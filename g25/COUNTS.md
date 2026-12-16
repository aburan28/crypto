# Counting anchor constraints versus shifted witnesses

Use fixed m and q as in [the theorem](THEOREM.md). Let H denote a common number of shifts per pool in this note, U=KN the expected number of anchor occurrences and L=UH. Let S_i be the shift set at pool i, chosen independently of the subsequent anchor hashes. It can be the same for every pool. Work with m different pools per row, in sorted order. Let f be the number of allowed signs. For an m-subset I of pools put

    B_I = |Σ_{i∈I} S_i|,           B̄ = average of B_I over I.

These are sumsets in the group. Scales below concern the stated sampling model, including all allowed shifts.

## Three counts

Count a **control** once per anchor tuple, sign and tag for which some shifted row is admissible. This is the coarsest anchor equation, with the particular residual determined by the anchors, tag and sign. It is not necessarily independent of the other equations. One control can yield many different constraints on slopes. The following expected counts hold for fixed targets.

    raw controls      y = q f binom(K,m) N^m B̄/r,
    raw words         x = q f binom(K,m) N^m H^m/r.

Raw counts temporarily permit equal physical points. Each control asks for the unshifted sum of the anchors to belong to a set of B_I field values. Each possible residual gives r^(m−1) assignments of the raw anchors. Each assigned tuple survives with probability ρ^m, even if two anchors happen to be equal, since their pools differ. For the second count give each residual its multiplicity of digit assignments. For any prescribed residual, the difference of any two raw anchor values is uniform on that slice since m≥3. Hence excluding every tuple that could collide under **any** shift loses an O_m(H²/r) fraction in expectation for each of these counts. This also bounds losses from just enforcing actual distinctness.

For common shifts, or for counts of all words even with varying shifts, a useful concentration estimate follows. Give each residual a weight equal to 1 for a control, or its multiplicity for words. Suppose the total weight per I equals B, and the maximum weight per residual is at most M. For common controls B=B̄, M=1. For words always B=H^m, M≤H^(m−1). With raw expectation Z=q f binom(K,m) N^m B/r,

    Var(raw count)/Z² ≤ O_m( Σ_{j=1}^{m−1} U^(−j) + M/Z ).       (1)

To see this, pairs with no identical anchor in the same pool have nonpositive covariance. For 1≤j<m identical inputs at shared addresses, count at most O_m(K^(2m−j)) pool patterns. For each pair of prescribed residuals, the two equations have private variables and at most r^(2m−j−2) assignments. Multiply by ρ^(2m−j) for exactly j coincidences and sum weights. For j=m, a given anchor tuple gives at most one residual per sign and tag. Its total weight is at most q f M, so the diagonal contribution to the second moment is at most q f M Z. The calculation never samples three different inputs from one pool.

For the theorem parameters both common digit controls and words concentrate about their means. Here N≥b⁶ r^(1/(m−1)), so N^m/r grows, and H²/r=o(1). Markov on the losses proves the same after enforcing separation. Even merging points and deduplicating physical rows within a tag retains (1−o(1))x rows with high probability. Indeed in a separated tuple none of its m anchors provides another representation of a selected point. For each selected point, each of K pool choices and H shifts gives at most one candidate further anchor. For a different input in a used pool the joint probability ratio is ≤ρ by the two-input law. A fresh pool gives exactly ρ. The expected proportion with an extra representation, measured relative to the raw expectation, is O_m(KHρ)=O_m(L/r). Other tuples cannot duplicate a row unless some point admits another representation. This argument bounds the **fraction** lost. It does not assert that no collisions occur.

## Intervals, independent directions and digits

* For a common interval of H consecutive shifts, B̄=m(H−1)+1 when mH<r. Thus the mean ratio of controls to word rows is Θ_m(H^(1−m)). Many different assignments of shifts give the same anchor sum.
* For S_i={jV_i : 0≤j<H} with independent uniform nonzero directions V_i, the expected lost fraction of the H^m different digit tuples in one sumset is O(H^m/r). For distinct digit tuples fix all but one direction with different coefficient. Equality of sums forces at most one value of that direction. Thus E[H^m−B_I]≤binom(H^m,2)/(r−1), by counting pairs. If H^m=o(r), averaging over I and Markov give B̄=(1−o(1))H^m with high probability. This does not supply the common slope transfer of the lifting proof. Indeed for H²=o(r) two independent directions typically have no common nonzero difference in their two intervals, by the same pair count. This eliminates a direct two-slot exchange on those progressions.
* For the [radix set](THEOREM.md), H=Θ_m(D) and all B_I are at least 2D^m−1 by signed digital expansions, hence Θ_m(H^m). Each anchor has the **same** progression set, so exchanges forcing (1) in [the lift](LIFT.md) are available. The one-unit perturbations at each digit also allow slope transfer on a general residual row.

These counts separate the two jobs of the shifts. Large residual support allows the gain in the flow variance bound. Available exchanges force agreement of the labels. Counting the residuals alone does not prove the second property.

## A common-interval obstruction

For a general common shift set, every unmerged useful point dependence projects to an anchor dependence with the same tag projection. If multiple rows collapse onto one control, combine their multipliers before searching for a minimal circuit. There are at most q f choices of sign and tag on any given tuple. For different signs of one tag the two equations on the same tuple can coincide at a special target, so use independent uniform targets for the next two estimates.

**Prescribed code, affine pools.** Write B=|mS| for the size of the m-fold sumset of the common shifts. Here mS denotes a sumset, not scalar multiplication. For U≥1 the probability of a useful merged dependence is at most

    O_m( (U^m B/r)²/U + U² |S−S|/r ).                             (2)

The second term bounds the chance of any distinct anchor occurrences with intersecting translates by counting equalities with a difference in S−S and using the pair law. Off that event merging is immaterial. A dependence requires two distinct controls sharing an anchor occurrence, because identical controls have already been combined. Count pairs of controls sharing j≥1 occurrences. The estimate for j<m in (1) bounds their expected count by O_m((U^m B/r)²/U^j). For j=m distinct tag choices give independent target constraints. Opposite signs of a single tag lead to two independent equations on the shared sum and the uniform tag, since 2 is invertible. Thus this case costs O_m(U^m B²/r²). A sign and tag repeated on the full tuple give just one control. Union over pairs proves (2). This estimate allows every shift witness, even if they overlap in complicated ways. For the interval the obstruction applies when U^m H/r=o(√U) and U²H/r=o(1).

**Uniform anchor comparison.** Sample n anchor values by a uniform injection with assigned pool colors. Allow arbitrary supports across pools, one occurrence per position. The [G24 circuit argument](../g24/LOWER.md) applies with a factor B per row. For any prescribed control pattern of d rows forming a useful anchor circuit, the augmented equations have rank d on independent anchors and targets. There are at most B^d residual choices. Conditioning only the v≤md/2 occupied anchors to be distinct costs ≤exp(v²/r) when v≤r/2. With n=o(r), d≤c n, the repeat-position count and division by d! as in G24 give the upper bound

    [ C_m (n^(m−1) B/r)(d/n)^(m/2−1) ]^d

on the expected number of such d-circuits. In particular if n^(m−1) B/r=o(1), all d≤c n contribute o(1) by a geometric sum. The expected number of available controls is O_m(n^m B/r)=o(n), so larger circuits are absent with high probability by Markov. If also n² |S−S|/r=o(1), the merged system has no projection with high probability. For common intervals and nH=Θ(r^(1/(m−1))) with H→∞ and n→∞, both conditions hold. The first ratio decays as H^(−(m−2)). This is a uniform-anchor comparison only.

For either sampling model, a useful projection obtained solely by dropping all shift columns can still be spurious. The [slope and merging tests](algebra25.txt) give exact examples.
