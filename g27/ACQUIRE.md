# Acquiring a projection from the vertex patterns

Use the [uniform parameters](PROOF.md), b=ceil(log₂ r), m=t+1, t≥3 prime and m≤b/8. All target points are fixed before sampling. Each non-test vertex accepts only its base tag with positive sign. The test vertex accepts all signed tags. In particular exactly J≤3m² choices of vertex and signed tag are used. All address lists are fixed by the explicit graph. A trial uses each edge's entire pool of accepted anchors. The physical list has at most n |S| words for n actual occurrences. No row may repeat a physical point.

## Uniform caps on populations

The number n of anchor occurrences has expectation U and variance at most U. Abort above n₀=ceil(2U), costing probability at most 1/U. For each single pattern the raw control count has expectation X=N^m W/r. Each d gives r^(m−1) tuples before the filters. For pairs sharing j slots with 1≤j<m, fix the residuals separately. There are at most binom(m,j) r^(2m−j−2) such pairs per pair of residuals, since both equations have a private variable. The probability of joint survival is bounded by ρ^(2m−j) for exactly j shared inputs. At j=m the residual is unique and the diagonal costs X. Nonmatching pairs have nonpositive covariance. Thus relative variance is at most

    (1+1/N)^m − 1 + 1/X ≤ 2m/N + 1/X.

Consequently except with probability ≤J(2m/N+1/X)=O(b^−13), every pattern has at most H₀=ceil(2X) raw controls. This is a proof event. The sampler only computes the deterministic threshold H₀. It never counts a raw population.

## One query experiment

Draw one pattern uniformly, so its ordered pools, sign and tag are constants in the decision. Encode the tuple by its m accepted affine **images**, each in k=ceil(log₂ w) bits, followed by d+R−1 in h=ceil(log₂ W) bits, with zero bits for W=1. The visible length is l=mk+h. This encoding is injective on the fixed pattern by affine invertibility and injectivity of the underlying compressed point code. These integers reveal no group indices. Check existence of the underlying valid points and the raw sum, allowing hidden witnesses. Include the residual in the output so there is no search through W possible shifts after decoding.

Use a prime P′>max(2^l,8H₀). For fresh independent uniform a,b′ in that field restrict the encoded word y to

    (a y+b′) mod P′ < floor(P′/(2H₀)).

The slope here may be zero. Every two different words have independent uniform images. For a pattern of size h₀≤H₀ the chance a particular word is alone is at least θ(1−(h₀−1)θ)≥1/(8H₀), where θ is the displayed cutoff divided by P′. One nonempty decision and at most l prefix decisions give a word when any exist. If several are present use any tie rule. In particular the hidden extension count has no influence on the singleton guarantee. Across all patterns any specified set of d₀ distinct controls is returned with probability at least d₀/(8J H₀). Check separation and point validity outside the decision. Charge each attempt, including empty, rejected and duplicate results.

## Stopping under adaptive selection

Write each submitted equation as [B | H], with (1,s) at its m shifted occurrences and σe_i in the tag part. Use one column per occurrence in the unshifted version. Define g=rank[B | H]−rank B. By taking the tag map modulo the column space of B this equals q minus the dimension of the feasible tagging space. The true evaluation space Y₀ of dimension q−1 is always feasible, so g≤1.

Fix a seed satisfying the caps and the robust event, with any history still at g=0. Then a surviving assignment (θ,z) exists with z outside Y₀. It is an analysis device and is never an input to a search. More than X/b¹⁸ separated controls contradict this assignment. On any such bundle at least one augmented row lies outside the previous augmented span since the old rows annihilate (θ,−z). Fresh experiments therefore increase rank or stop with conditional probability at least

    X/(8J H₀ b¹⁸) ≥ 1/(24J b¹⁸).

Allow 2n₀+q blocks of ceil(96J b¹⁹) attempts each. A block without progress or stopping costs at most exp(−4b) conditional probability by successive conditioning. More than 2n increases are impossible while g stays zero. Hence the conditional failure bound is (2n₀+q) exp(−4b)=o(1), uniformly since U≤m³r. Abort if the cap is reached. The argument is valid even if a new offending assignment is chosen after every observation. The only algorithmic stopping test is a rank certificate.

## Lift and independent verification

Keep independent original B rows and expand the first row whose elimination gives a nonzero tag combination. This supplies at most 2n+1 originals, with no assumption that B has full rank. For the unshifted case these columns are already the unmerged words. For binary shifts every original uses |s|≤2^(m−1)+1. On the **same** separated tuple with residual d one may use further placements, still on its original pattern. If x,y,x+y are required shifts, compare (x,y) to (x+y,0) after filling the remaining slots to total d. Compare (y,0) to (0,y) with new fillers. The difference identities give the one-slot addition rule of [G26](../g26/BINARY.md). For m=4 two fillers suffice through absolute target 24. For m≥5, m−2 fillers cover [−2R,2R]. The induction uses a fixed table at arity five and appends zero or ±2^m at step m. Choosing the last filler and reducing the target recursively takes O(m) choices per filling. There is no table of length R.

For every original term, certify the residual e_(β,s)−(1−s)e_(β,0)−s e_(β,1) by doubling through the m powers, changing sign and adding the correction of size one. There are O(m) identities per slot, each using at most four actual rows and each with zero total tag image. Scaling the earlier multipliers on a doubling leaves the support unchanged. Subtract the certified residuals. Both basic shift coefficients vanish by the two compressed columns. Thus O((n+1)m²) real rows certify the desired nonzero tag projection. Summing identical physical point columns preserves zero. Coalescing equal rows within a tag adds the multipliers. The true evaluations survive merging, so the projected dimension stays one.

Recheck every address, image, shift, sign, tag, point sum, physical distinctness, multiplier, cancellation on unmerged and physical columns and the nonzero projected vector. This is an exact stopping rule even outside all proof events. With fresh independent uniform coefficient pairs on the public points, there is O(1/r) chance of duplicate or zero targets. Conditional on the targets, the second coefficients remain independent uniform. Select and verify the direction using only target points, the public group data and independent coins. Thus its denominator vanishes with probability 1/r. Charge the scalar arithmetic, inversion and final public equality check. Any miss restarts with independent randomization. Altogether the trial success probability is at least

    (1−O(b^−3)−O(1/r)−(2n₀+q)exp(−4b))(1−1/r).

The proof only uses the conditional denominator assertion for a nonzero direction chosen without inspecting those second coefficients.
