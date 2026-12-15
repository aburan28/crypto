# From correlation to a verifier bound

Use μ, ν and the notation of [the cube argument](CUBES.md). The probability statements require independent binary weights and a fixed interface encoding. The verifier must work for every target bit string after the weights are fixed. A count of accepted pairs under ν concerns only legal targets, which already suffices to show inexactness.

## One sign versus all tests

For a fixed sign output use (3) of the cube argument. On the good event, every prediction g(z)∈{−1,1} computed from d quadratic bits of z satisfies

    |E_μ g(z) sign(y)| ≤ 1/r + 2^(d/2) λ.                       (5)

The Walsh expansion of the Boolean answer table has absolute coefficient sum at most 2^(d/2) by Cauchy and Parseval. Substitution of quadratic bits into each character gives a single quadratic phase. This also allows the polynomials to depend on W and overlap arbitrarily. At B=256 and λ=1/16, exact prediction therefore needs at least **eight** quadratic bits except with probability at most 2^−14. This is a weaker number for a stronger predictor than the 36 parity bits in [G13](../g13/PARITIES.md).

Suppose each query may additionally depend on earlier answers. For a depth-d binary decision tree, the indicator of one path is a product of factors (1±(−1)^P)/2. The sum of absolute expansion coefficients is at most one per path, and the phases remain quadratic. Summing over at most 2^d leaves gives (5) with 2^d in place of 2^(d/2). In the same finite example at least four adaptive queries are necessary. In either model constant advantage above chance needs Ω(B) queries with high probability, by taking λ=2^−αB for a small fixed positive α in (3). Prediction accuracy is (1+correlation)/2. These are limits on information seen by a predictor, even with an unlimited constructor and arbitrary answer tables.

## The graph can have many nonlinear intermediates

Consider a bank of any number of deterministic Boolean summaries. A terminal check can be any truth table on at most d input bits, each of the form

    P(z) XOR c·v(z,y),

where P has degree ≤2 in the original address, c is any target mask and v is a public fixed H-bit transformation of the pair. It can be y itself, or can have genuinely mixed products as below. The transformation may come from a predetermined collection with a total of 2^(B+O(1)) characters over all choices. For a given test use one v, so products are still characters in that family. Choose all masks, polynomials, incidences and truth tables after learning W. Copy wires, internal calculations and consistency checks are allowed to share any computation that produces these bits exactly. Hidden nonlinear gate outputs can number Θ(B) or more. The check layer is a conjunction. Independent existential choices beyond the deterministic summaries are outside this particular statement.

On the single simultaneous event (1) of [CUBES.md](CUBES.md), the difference between μ and ν acceptance of each check is at most 2^(d/2) λ, with λ=2^(−B/256). This follows by expanding that check's truth table exactly as above. The comparison is with the true product distribution, even if the mixed target map has biased coordinates. For a conjunction of M checks accepting every true pair, use the union bound on their rejection sets. The accepted ν-mass is at least

    1 − M 2^(d/2) λ.                                               (6)

No assumption of independent failures or of a designated sign-predicting check enters. Exact graph recognition gives ν-mass 1/r. Thus

    d ≥ B/128 − 2 log₂ M + 2 log₂(1−1/r).                          (7)

In particular with polynomial M and sublinear d, almost every independent address-target pair passes. The result survives adaptive trees of depth d inside each check with d replacing d/2 in (6). A tree depth lower bound need not be a local vertex degree lower bound if the tree is itself realized by multiple interacting constraints. The degree conclusion (7) is for a terminal predicate incident on its d summary wires.

**Other adaptive target mixing.** Allow dependence on up to s arbitrary linear forms of y at each test, selected after learning W. Given their values, the test may use d arbitrary quadratic bits of z depending on these values, with any answer table. Expand the indicator of each target-form pattern as a product of parity factors with absolute coefficient sum ≤1. Apply (1) for the family of all target parities to each product with the address expansion. The total discrepancy is at most 2^(s+d/2) λ per test. This includes bilinear forms zᵀAy when the involved target row spaces together have dimension ≤s. A different high-rank A can be handled if its mixed characters belong to the predetermined family. A union over *all* adaptive dense bilinear matrices would require accounting for 2^Θ(B²) choices and is not justified by this estimate.

**Growing degree.** With the extension in [CUBES.md](CUBES.md), polynomial M and fixed target map, degree-D address summaries still require terminal degree Ω(B/4^D) when 4^D log B=o(B). In particular D≤(1/20−ε)log₂ B with fixed ε>0 already forces degree Ω(B^(0.9+2ε)). This precludes maximum degree O(s^0.9) at size s=o(B√log B) in this model. For a circuit using binary AND with unrestricted XOR, address multiplicative depth l implies polynomial degree at most 2^l. The conclusion depends on the degree of the final summaries, so a deep chain of quadratic updates can escape it.

## A concrete mixed bank

[bank.py](bank.py) implements the following design. Set B≥2, H=b+1, b=ceil(log₂ p). Draw independent binary-block weights as in [G13](../g13/README.md). Set u₀=z₀, u₁=z₁. For i≥2 use

    u_i = z_i XOR ((z_{i−1} XOR a_i) AND (z_{i−2} XOR b_i)),

with (a_i,b_i) the two low bits of e(W_i), least significant first. These overlap and change with the weights. In increasing order the preceding z bits are known, so the map is invertible. The target control uses v=y. In the mixed version use the ordered list j=(1,2,…,H−1,0) and set

    v_{j₀} = y_{j₀},
    v_{j_k} = y_{j_k} XOR (y_{j_{k−1}} AND z_{(k−1) mod B}),  k≥1.

At fixed z this too is an invertible triangular map. The sign appears last, so the first sign-only test from G13 no longer describes this bank.

Test i among g checks reads the d cyclic u bits starting at i and the v bits at positions i modulo g. Its table consists of every such fragment obtained from (z,e(S(z))). The conjunction is the strongest possible on these ports if all true pairs must survive. Wrong extensions falsify the entire layout at those widths. At d=B each terminal inverts u, computes its own point and transformed slice and compares it. All slices together force y=e(S(z)), including rejection of malformed targets. Each valid pair determines all hidden wires uniquely.

Count one pin and a copy node per raw input bit, one transformation vertex per u and v bit and a fanout per u. Before subdivision the mixed graph has

    E = (B+H) + (3B−4) + (3H−2) + B + H + gd = 5(B+H)−6+gd.

The control with v=y saves 2H−2 edges. There are E−B−H internal wires. Terminal degree is d+ceil(H/g) at maximum. The maximum address fanout degree is 1 plus the maximum number of windows containing any index, ≤1+d ceil(g/B). Raw copy degrees are at most 4+ceil((H−1)/B) and transformation gates at most four. [The counts](holdout.txt) use the complete port lists. For d≥5 and g≥3 the three fanouts 2,3,4 connect to all three terminals 0,1,2.

**Why this exercises the G13 gap.** Before imposing the nonlinear gates and terminal checks, fixing z and y fixes only u₀,u₁,v₁ in the mixed design. Every other transformation gate has full local affine hull. With full width or g=H, all its outputs reach terminal tests. There are B+H−3 freely variable bits in the affine relaxation before adding terminal hulls. On the six 12-bit holdouts [the audit](holdout.py) found that every terminal in the full and B−1 designs has full local affine hull. Thus 22 independent bits remain even after extracting those equations.

More generally, for these layouts every terminal hull equation is an affine equation on (u,v) holding on the entire graph. Let t be the rank of all such equations together. Their v parts must have rank t, since an equation only on u is trivial by invertibility and full address coverage. On event (1) each equation fails on ν-mass at most λ/2 as a single signed character. A basis holds simultaneously with probability at least 1−tλ/2. For each z, the transformed target is injective on G, so that probability is at most 2^(H−t)/r. As t≤H and H=B+O(1), this forces t=O(1). The mixed design therefore retains Θ(B) free bits with high probability in the specified affine relaxation. This counts the displayed port representation. Universal tests may simply be deleted in an optimized implementation of an inexact graph.

## What the cost comparison measures

The [primary contraction theorem](https://github.com/openai/math/blob/main/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-reduction.tex) and [Boolean specialization, Theorem 1 and Remark 1](https://opencryptology.org/2026/3187/text) give a sufficient estimate. Use s=max(E,ceil(Δ^(10/9))) for unit constants. Subdivide the edges with equality to get a bipartite graph with 2E edges, preserving counts. Precision E+1 bits and truncation length one suffice since the original count is ≤2^E. Descriptions and vertex counts must be polynomial in s here. The primary theorem allows entry time polynomial in s and description length times 2^O(s^0.9), with polynomial workspace. The full-width procedure meets the polynomial entry condition of the specialization. The resulting estimate is poly(b)·2^O(s/√log s) bit time with polynomial space. No large contraction was run and no new validation of the cited theorem is claimed.

| B=b=256 | E | Δ | Unit s | Status |
|---|---:|---:|---:|---|
| [Centered joint](../joint/COST.md) | 511 | 384 | 744 | Exact with orientation recovery and incorporated target |
| [G7 sliced](../cycle2/G7.md) | 2,051 | 641 | 2,051 | Optimistic projection and addition proxy |
| [G13 three slices](../g13/README.md) | 2,818 | 342 | 2,818 | Exact reusable |
| Mixed quadratic, five bits, 257 tests | 3,844 | 7 | 3,844 | Inexact relaxation |
| Mixed quadratic, full width, three tests | 3,327 | 342 | 3,327 | Exact reusable |
| Mixed quadratic, full width, 257 tests | 68,351 | 258 | 68,351 | Exact reusable |

These are graph counts and normalized parameters. The constant-g full-width bank has Θ(b) edges and Θ(b) maximum degree. Its s=Θ(b^(10/9)) is asymptotically worse than G7's Θ(b^(20/19)). Equation (7) precludes reducing the normalized power for the specified quadratic terminal model with polynomially many tests. The theorem estimate cannot certify an exponent saving here. It gives no runtime lower bound.

* **Setup, entries and memory.** Binary-block seed generation takes O(Bb) group operations, O(Bb) bits of labels and point data and O(B) further group operations to normalize. Graph wiring takes O(E) indexed records and O(E log E) bits. Transformation and consistency entries take time linear in their local degree. A full-width terminal needs O(B) group operations and polynomial workspace, using the same weights. Pinning a fresh target costs O(H) bit updates on a fixed template. Joint v is computed internally. The [cut and update qualifications](../g13/README.md) still apply.
* **Toy compilation.** Building the strongest projection tables explicitly enumerates 2^B addresses. It costs O(B·2^B) group operations and O((B+H+gd)·2^B) bit visits plus indexing overhead. Test i with slice length t_i needs at most min(2^B,2^(d+t_i)) distinct records of d+t_i bits plus overhead. The dense table has 2^(d+t_i) bits. Without tables a partial entry can enumerate 2^(B−d) completions by invertibility. There is no efficient oracle assumed for narrow projections. The toy pair test uses O(E) bit visits plus dictionary operations. Extraction by filtering a list costs O(2^B) address records and O((E+B)·2^B) bit visits plus lookups. The full-width direct procedure avoids all table compilation.
* **Verified success.** In the exact graph, count once and pin one address bit at a time using at most B more contractions. Recompute the row and both labels. Check the denominator and public equality with O(B) scalar operations and O(b+B) group operations. With N=2^B the [seed argument](../G6-seeds.md) gives point success at least (N/r)/(1+N/r−1/r), with conditional denominator success 1−1/r under point-only selection. Fresh trials after empty counts or unusable rows cost a constant expected factor. The bit cost per group operation with fast field arithmetic is b^(1+o(1)). Direct balanced splitting still takes O(2^ceil(B/2)) expected group and hash operations and O(2^floor(B/2)) point records. A fixed-target [rolling graph](../connected/README.md) buys small width with a square-root-scale compiler.
* **False rows.** In the sublinear-width regime (6) means an all-matches enumerator pays Ω(2^B) expected candidates per fresh uniform independent target, including rejected trials. The expected number of true rows is N/r. A smarter candidate policy, a purpose-built solver for one target, or a verifier allowed to throw away true pairs can behave differently. Neither the graph bound nor the experiments rule those out.
