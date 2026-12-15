# A single projection needs many endpoints, even with every alternative

Use [G32's actual law](../g32/DESIGN.md) and [literal expansion](../g32/LIFT.md) with m→∞ and ℓ=h(m−1), h=1,2, ℓ log b=o(b). Thus b=ceil(log₂ r), N=rw/P with N^ℓ/r=μ between b⁶ and 2b⁶, and N grows faster than every fixed power of b. This includes the optimizing arities. Let M=mL≤Nb² eventually be the attempted endpoint count. Fix any admissible targets and condition on any distinct padding. All ranks and cancellations use **occurrence columns**. Private joins are separate for each endpoint and alternative.

**Claim.** With probability 1−o(1), every combination canceling every point column with nonzero tag image uses more than N/b⁹⁶ distinct endpoint occurrences in its base bundles. This holds for the entire population, allowing all alternatives, incomplete blocks and data-dependent selection. With [the parent acquisition proof](../g32/PROOF.md) it brackets the minimum number by N up to polynomial factors in b. The large power 96 simplifies the estimates.

## What must cancel

Combine coefficients of identical indexed rows. For h=2 the two private join columns force the multiplier of each leaf to be the negative of the central multiplier. Use L(x,I) from G32 for the resulting bundle, with one private endpoint and coefficient +1 or −1 on each of the ℓ selected shared entries. For h=1 take its single row. An endpoint is active when at least one such bundle has nonzero coefficient. At that endpoint the sum of bundle multipliers equals minus the multiplier of its validation row. In particular a nonzero validation coefficient requires all m endpoints. If all validation coefficients vanish, the sum of the bundle coefficients is zero and every tag cancels. A projection therefore has an entire active block.

Each shared address occurring in a nonzero bundle must occur again. This condition holds for arbitrary field multipliers and does not require them to be signs. Several bundles at one endpoint might supply these repetitions internally. We account for this before doing any expansion estimate.

## Isolating endpoints with internal repetitions

Given the shared data, let R(x) count all raw tuples at the required residual for endpoint x, even physically invalid tuples. Mark x if two different tuples there agree in any shared slot. Call the marked fraction β. The residual map from x is a bijection. For each fixed residual, retaining two distinct raw tuples with at least one shared slot has expected ordered count at most

    μ² ((1+1/N)^ℓ−1) ≤ 2μ²ℓ/N.

For exactly j common slots, 1≤j<ℓ, specify their locations. Each sum has a private variable so there are at most r^(2ℓ−j−2) choices. The joint retention probability is at most (w/P)^(2ℓ−j) by the two-input affine law. Summing gives the display. Including the diagonal and disjoint pairs gives E R(x)²≤μ+μ²(1+1/N)^ℓ for fixed x. These bounds precede any conditioning on final lists.

With probability 1−o(1), all of the following hold.

* Pool sizes are at most N(1+1/ℓ), by variance ≤N per pool and ℓ³/N=o(1).
* β≤b¹⁶/N, by Markov using the pair estimate.
* At most b²¹ of the M endpoint occurrences are marked, with at most one per block. Given the preceding β bound, their expected count is at most b¹⁸. Any two positions in a validation slice are independent uniform, so the probability of any double mark is at most L binom(m,2) β²=o(1).
* The sum of R(x)² over the attempted positions is at most Nb¹⁸ by Markov, since its unconditional expectation is O(Nb¹⁴).

Use the final two volume caps as restrictions on the event being bounded, never as a conditional independence hypothesis.

## Expose the hard cases first

Fix shared data with the size and β bounds, the validation tags, the entire mark pattern with at most b²¹ marks and at most one per block, and the values of the marked entries. Give **every** raw tuple of every marked entry to the argument for free. For the other positions, each block is independently uniform on its remaining sum slice conditioned on no further marks. There are m or m−1 positions left. Before this last conditioning each marginal is uniform. Conditioning costs at most (1−mβ)^−1≤2 per involved block. We can drop the conditioning on the involved blocks for upper bounds, paying at most 2^g for a specified set of g unmarked positions. Other blocks need no exposure.

Suppose a useful combination has g≤N/b⁹⁶ active unmarked positions. There is at least one because an entire block is active. At each of these positions the nonzero tuples use disjoint addresses in every individual slot, by the definition of a mark. Order the g positions uniformly at random for the proof. Start with all marked addresses available. After visiting an unmarked position expose all its raw tuples. For each visited position score the largest number of slots in one raw tuple repeating addresses already exposed, using zero if empty.

For each nonzero tuple and each of its slots, a second occurrence is either already exposed in the marked population or belongs to another active unmarked position. In the latter case that partner is earlier with probability 1/2. Average over the nonzero tuples at this position. The maximum dominates their average, so the expected total score is at least ℓg/2 regardless of how many alternatives any endpoint uses.

Whenever an involved block has **all** its remaining positions in the set, ignore the score at its last one. It may still supply addresses to later positions. At most g/(m−1) scores are lost. For m≥5 the expected remaining score is at least ℓg/4 and its maximum is ℓg. Thus at least 1/7 of orders give score at least ℓg/8. This averaging avoids a factorial union over orders even if the combination was postselected.

## Price repeated addresses

Fix the set and order. Without the no-further-marks conditioning each scored position is independent uniform given earlier exposures, since each is in a proper projection of its original remaining slice. A last unscored position of a completed slice is determined. On the volume caps the number of earlier addresses per slot, including the initial marked population, never exceeds

    Z = b²⁰ √(Ng),

by Cauchy–Schwarz on at most g+b²¹ positions and the square sum bound. Stop a path whenever the exposed volume exceeds this cap. This only uses the past.

For score at least j, choose the j slots and force their addresses to be among the earlier ones. At most binom(ℓ,j) Z^j (N(1+1/ℓ))^(ℓ−j) raw tuples qualify, each specifying one endpoint. The conditional probability is at most e μ 2^ℓ (Z/N)^j, also an upper bound for j=0. Sum over at most (ℓ+1)^g score profiles with total at least ℓg/8, applying the bound successively. The factor 2^g restores the good-position conditioning. Averaging the random order, then taking a union over subsets, gives upper bound

    7 binom(M,g) [ 2 e μ 2^ℓ (ℓ+1) (Z/N)^(ℓ/8) ]^g.

Write U=N/g≥b⁹⁶. Since Z/N=b²⁰/√U≤U^(−1/4), this is at most

    7 [ 2 e² b² μ 2^ℓ (ℓ+1) U^(1−ℓ/32) ]^g.

The bracket is o(1) uniformly as ℓ→∞, by taking logs and using log U≥96 log b. Summing a geometric bound over g proves the claim. Events outside the volume caps cost o(1) only once.

The proof never assumes that winning a tie gives uniform addresses. It allows an adversary to choose all useful alternatives after seeing all sums. It does require the G32 incidence rules. A different method using cancellations only after identifying equal physical columns, recycling a private join across unrelated tuples, or generating validation slices from the shared lists is outside this claim.
