# Reusable verifiers need wide cuts, even with split target bits

This result concerns a reusable graph with the target supplied as input bits. The [fixed-target compiler](FRONTIERS.md) deliberately violates that assumption. The result is a local derivation without external review.

## Precise model

Let W_1,…,W_B be independent uniform points of a group of odd prime order r with B=ceil(log₂ r). This is the binary-block APS distribution in the frontier note. Use a fixed, injective H-bit encoding of group points independent of the sampled weights, with H=B+O(1). For example use the injective x/parity encoding plus its infinity code on r comparable to p. A Boolean network must recognize the relation

    y = enc(Σ z_i W_i),    z∈{0,1}^B.

Every z has one legal y. Reject malformed y. The graph, predicates and hidden witnesses can depend arbitrarily on W. The only way the query y enters is through its designated bits. Allow arbitrarily many existential Boolean wires. Attach one leaf per input bit to pin its value. Duplicate bits inside the graph only with charged consistency constraints. Size and degree include the pin edges. This is a support argument, so destructive cancellation between accepted assignments is outside the model.

## Uniform cut lemma

Set k=floor(B/3), f=ceil(H/2), t=20. With failure probability at most

    binom(B,k) 2^(B−k) binom(H,f) 2^(kt) (2^(H−f)/r)^(t−1),            (1)

every graph of this kind has at least k−t+1 crossing wires on **every** cut having at least k address pins on each side. This is a claim about the truth table, independent of graph construction. The failure bound is exponentially small for large B, with leading base-two log coefficient H₂(1/3)+2/3+1+20/3−19/2 < −0.24, where H₂ is binary entropy. At B=256 and H=257 it gives at least 66 wires and failure probability below 2^−58. It is loose on small instances.

**Proof.** Fix k address positions to vary, pin all others, and select f output positions. A projected output fiber of size greater than 2^(t−1) must contain t linearly independent binary vectors on the varying positions over F_r. Indeed a space of dimension t−1 has an injective projection to at most t−1 pivot coordinates. It therefore contains at most 2^(t−1) binary vectors.

Conditional on the weights of pinned positions, the t full sums for a prescribed independent tuple are independent uniforms. After seeing the first output, at most 2^(H−f) possible points share its selected f bits by injectivity. There are at most 2^(kt) ordered tuples. Union over all positions, pinned inputs and output selections gives (1). Thus simultaneously every such subproblem has at least 2^(k−t+1) distinct projected outputs.

For any cut, choose the side with at least f output pins. Vary k address pins on the opposite side, fixing all other addresses. Select one accepting full assignment per distinct projected output. If two assignments agree on all crossing wires, splice the address side of one to the output side of the other. Local predicates all remain satisfied, while the varied address now receives incorrect output bits. This contradicts exactness. Hence there must be at least as many crossing messages as distinct projected outputs. Taking logarithms proves the claim.

A caveat on partial specialization: if the network accepts only a subset of the graph, containing a fraction η of the original addresses, and still rejects every false pair, choose the pins outside the varying positions to retain at least that fraction. The same reasoning yields k−t+1+log₂ η. A single fixed target typically retains too few addresses for this bound to help. A promise permitting arbitrary answers outside the retained set would also preclude the splicing argument.

## Planar and low-crossing consequence

Let E denote the number of wires and Δ the maximum degree, including pin leaves. For planar graphs, place unit weight on address leaves and zero elsewhere. Give each vertex cost equal to its degree. The [weighted planar separator theorem, Theorem 6.1](https://web.cs.dal.ca/~nzeh/Publications/planar_separators_sicomp08.pdf) supplies a separator with every remaining component of weight at most B/4 and total cost O(√Σ deg²)=O(√(EΔ)). Zero weights may also be obtained by taking a limit of positive weights on a fixed finite graph. Parallel edges are handled by applying the vertex theorem to the underlying simple graph with the original degree costs.

Cut all wires incident on that separator. Separator vertices are now singletons. Greedily take components until at least B/3 address pins have been accumulated. The last component adds at most B/4 or one pin, so both sides contain at least k for large B. The uniform cut lemma implies

    E Δ = Ω(B²).

There is a stronger drawing version. Given X pairwise crossings away from vertices, planarize each by inserting a degree-four pass-through vertex enforcing both wires independently. The added squared-degree cost is 16X. This gives **E Δ + X = Ω(B²)**. There is no grid assumption. This is a necessary condition, not a way to derive a faster contraction from a dense drawing.

For the [contraction theorem](https://github.com/openai/math/blob/main/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-reduction.tex), E=O(s), Δ=O(s^(9/10)). Thus every such reusable planar network needs s=Ω(B^(20/19)), even without explicit point words. The [Boolean specialization](https://opencryptology.org/2026/3187/text) gives an exponent estimate O(s/√log s). Reaching the sufficient range s=o(B√log B) through this theorem would require Ω(B²) crossings in every drawing of a reusable verifier in this model. Nonplanarity alone is insufficient. These statements do not upper-bound algorithmic power on general graphs or imply that an actual contractor spends its worst-case bound.

## Checks and limitations

[split_target.py](split_target.py) enumerates all weight vectors, all k-address choices and all f-output choices on a toy curve with r=5, B=4, H=4. B=4 is deliberately overcomplete for this toy stress test. It varies all complementary inputs and measures maximum fibers directly. The order-five example does not certify asymptotics. The all-zero vector collapses the rank, showing why a probability qualification is essential. [audit.py](audit.py) checks the finite B=256 bound using integer arithmetic.

The theorem does not transfer automatically to long progressions with correlated digit weights, to encodings chosen from the weights without charging that dependence, to arbitrary signed tensors with cancellation, or to an instance-specific verifier whose predicates already know y. The probability statements concern sampled weights. No uniformity in arbitrary curves beyond the stated subgroup, encoding and sampling assumptions is needed.
