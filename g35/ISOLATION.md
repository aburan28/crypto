# A shared bank of single-slot filters

Use [G32's supplied input, affine pools and validation slices](../g32/DESIGN.md). Take the [G34 growing range and ordinary family](../g34/FAMILY.md), b=ceil(log₂ r), ℓ=h(m−1)→∞, h=1 or 2, ℓ log b=o(b), with prime full order r comparable to the field prime p. No multiplicative order assumption is needed for recovery.

Each slot accepts compressed point codes (2x plus ordinate parity, 2p at infinity) mapped below w by an independent nonconstant affine map modulo a prime P>max(2p,r) comparable to r. Put w=ceil(P(rb⁶)^(1/ℓ)/r), N=rw/P, μ=N^ℓ/r between b⁶ and 2b⁶ eventually. N dominates every fixed polynomial in b. Keep the actual ordered occurrences. Two different positions may denote the same physical point.

## Good cells before any selection

Let R(u) count all raw ordered words with sum u. Call u regular when

* μ/2≤R(u)≤2μ,
* all matching words have different first-slot entries,
* no match causes a physical repetition in any of its base equations for the corresponding endpoint.

For h=1 the endpoint is x=T₁−u. For h=2 it is x=u−T₁−C with the distinct padding of sum C fixed. Here and below validation rows have their own distinctness check.

For fixed u, E R(u)=μ. Two distinct codes in one affine pool pass together with probability w(w−1)/(P(P−1))≤(w/P)². Pairs sharing j slots with 1≤j<ℓ have at most binom(ℓ,j) r^(2ℓ−j−2) choices since each sum has a private variable. The probability of retention is at most (w/P)^(2ℓ−j) for exactly j shared. Hence

    Var R(u)/μ² ≤ 1/μ + 2ℓ/N,
    Pr[two alternatives share any slot] ≤ 2μ²ℓ/N.

The first bound includes the diagonal and drops the nonpositive contribution from disjoint pairs. For the physical bound average over x first. A raw word determines x. Before filtering the word has independent uniform entries, and the single-word acceptance chance is constant even at cross-slot repeats. At h=2 write U,V for the two consecutive sums and y=T₁−U, z=T₁−V for the joins. Any equality within a leaf or within x,y,z and the padding is a nontrivial linear equation, except equalities already excluded by distinct padding. This also holds for h=1 with x=T₁−U. The expected fraction with any invalid match is ≤μ(2h−1) binom(m,2)/r. See [the full argument](../g32/PROOF.md). A physical repeat across different rows alone is allowed.

By Chebyshev and Markov the irregular fraction is ≤b⁻² with probability 1−O(b⁻⁴). Also require every pool size in N(1±1/ℓ), losing at most ℓ³/N by variance ≤N. These are intersections of events. None of the pair estimates presume a conditional distribution of a winning tuple.

## The two coefficients

On the first slot alone choose another independent affine permutation modulo P, applied to its original image. Accept below d₀=floor(P/(4μ)). For a **fixed** regular residual let Z count admitted matches. Since its k=R(u) first images are distinct, with θ=d₀/P,

    Pr[Z=1] ≥ E Z−E Z(Z−1) ≥ kθ(1−(k−1)θ) ≥ 1/20 = ρ

eventually, using 1/(5μ)≤θ≤1/(4μ). No three-input independence is used. A marked cell can have zero chance. Use K=ceil(100 log₂ b) independent masks in a fixed order, shared by every request. On the preceding good data the expected fraction of regular cells missed by all masks is ≤(1−ρ)^K≤b⁻⁶. Thus with high probability the total missing or irregular fraction is ≤2b⁻². This allows correlations between cells. Each mask accepts at most O(N/μ) first entries simultaneously with high probability by the same variance argument and a union bound. This last size property will sharpen the [lower bound](BATCH.md).

Use the [G34 address](../g34/MOMENTS.md). Concatenate the ℓ fixed-width images in order, including leading zeros. The length b+6 log₂ b+O(ℓ+1) fits two chunks of floor(log₂ p) bits eventually. Read the chunks as coefficients of an element c(I) of E=F_{p²}. This injective address is a sum of local contributions c_i from disjoint bits, with no carry or modular reduction in either chunk for a single word. For tiny fields use extra chunks as a vector. For one mask take the product

    ∏_i (Σ_{P' admitted in slot i} [P'] (1+ε c_i(P')))      in E[G][ε]/(ε²).

The brackets are formal group elements with multiplication by addition of points. At [u] the answer is S₀+εS₁ with S₀=Z modulo p and S₁ the sum of the admitted addresses. Only the first slot is further filtered.

Return the **first layer** with S₀=1 and a verified decoded S₁. Check both chunks, inverse images including membership, mask and point sum. At a regular cell 2μ<p eventually, so an accepted layer is a genuine singleton even if the address is zero. Skip earlier ties. This changes the selected tuple from G34. The ordering of layers is global and a residual always has the same choice. It need not be the lexicographically first word. Then check physical validity and discard an invalid block. At a very heavy cell a count congruent to one may hide many words. It can cause a blank or a different verified match. All such cells were charged before the selection. Verification never accepts a false sum.

In fact **S₁ alone** suffices for this projection if one accepts the first successfully verified address even at empty or multiple layers. An empty layer cannot verify membership and the sum, including when S₁=0. A multiple layer might give a valid earlier address. This again defines one function and never loses a regular residual with some singleton. It gives no certificate of uniqueness. The panel tests the stricter count rule.

## Projection for the shared bank

Use q=2 nonzero distinct targets with both signs or q=3 with positive signs. For each signed target T_s draw m−1 independent uniform points and derive the last to make the sum T_s. The conditional law is uniform on that slice and every proper projection is independent uniform. Draw a fresh slice index uniformly for every block. Keep separate occurrences for each endpoint and each private join.

Fix the pools, padding and bank before drawing the blocks. For any common labeling write F(u) for the sum of labels of the chosen word, filling blanks arbitrarily. With proposed tags z and padding-label sum c, the forced endpoint function is

    h=1   f(x)=z₁−F(T₁−x),
    h=2   f(x)=F(T₁+x+C)−z₁−c.

For the latter, eliminate y,z from y+U=T₁, z+V=T₁ and x+y+z+C=T₁, using the actual rows of m distinct unit entries. The first case uses x+U=T₁. Only the input x and the fixed data determine f.

For tags outside the true feasible space Y₀ (true point coordinates for signed tags, also constants for positive tags), some slice fails Σ f(x_j)=z_s with probability >1/16. Indeed if every slice error is ≤1/16, translating two base entries by v,−v forces the increment at v to have an atom of mass ≥7/8. Three such increments along a triangle have simultaneous agreement somewhere. Hence their modes form an additive function. Translating one entry from the base to any signed slice forces z_s−z₁ to equal the corresponding modal increment. Prime order gives a common slope and signs remove the offset. This is the [G32 argument](../g32/PROOF.md) for an arbitrary fixed function.

Subtract ≤2m/b²+binom(m,2)/r for bad residuals or validation repetitions. The remaining unconditional failure probability for any currently feasible wrong vector is at least γ=1/128 per fresh block, even conditional on earlier block history. With D₀=ceil(2ℓN)+m+q, L=ceil(32(D₀+b)/γ), the [conditional rank and deletion proof](../g32/PROOF.md) applies unchanged. For any prescribed d=floor(γ²L/128) deletions the probability of too few rank increases is ≤exp(−γL/2). A union over the sets gives ≤exp(−3γL/8). True labels, and constants where applicable, bound the tag dimension by one even with extra valid rows. Thus it is one after all allowed deletions with high probability.

This also permits a batch approximation that changes the ideal rule on at most d attempted blocks, even chosen after the fact. For a fixed exceptional set of relative size η before drawing the batch, the expected number touched is ≤mηL, so η=o(1/m) suffices by Markov. The same conclusion holds for a data-dependent set only with an actual bound on the affected attempts. A tiny ambient set chosen **after** seeing the requests can contain them all.

## A single new mask at each position

Here the random response for a repeated residual need not agree. On each regular residual the probability of a verified singleton is ≥ρ. For analysis assign each regular residual an independent word drawn from its conditional law given success, assigning defaults elsewhere. For each resulting function apply the slice bound and subtract the same bad-event allowance. On any good, physically distinct validation tuple the residuals are distinct. Thus their assigned words have exactly the independent conditional law used in one block. Integrating this argument and restoring the success probabilities gives at least γ′=γρ^m for a newly violated constraint. No independence of the m residuals is assumed. In particular conditioning the slice itself on survival would be unjustified.

Replace γ by γ′ in L and the deletion formula. The same rank proof works since γ′L grows at least as D₀ and the deletion entropy only decreases relative to γ′L. This costs a factor 20^m in attempted blocks. It is polynomial in b when m=O(log b), including the optimizing arity. We use the fixed bank for the main result. It has no such factor and retains the original deletion budget. The finite single-mask comparison deliberately uses the same small block budget as the bank.
