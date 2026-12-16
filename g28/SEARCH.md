# Approximate filters, prefix order and fresh specialization

Use a fixed G27 unshifted pattern, the true set T and expectation X from [the slice lemma](SLICE.md), on its high-probability event. Let γ=1/4096. Each fresh isolation hash has per-word probability θ between 1/(4H₀) and 1/(2H₀), H₀=ceil(2X). Two different words have independent inclusion events. Thus θ=2^(−b+o(b)). The hash is on the complete visible string, including leading zeros.

## The first results from a relaxed verifier

Suppose a reusable prefilter accepts A, with false positives or false negatives allowed. It may depend arbitrarily on the list, target and previous history. Suppose there is a partition into cells of visible load ≤D/2 with fewer than b/3 crossing wires, and a polynomial truncation bound. This includes a deficient level of either [routing model](ROUTING.md). In particular it covers any proposed o(mb)-edge hierarchy at m of order (log b)^(1/4) with mean reach O(log b/m).

Choose a prefix tree before the fresh hash. Each branch queries an untested bit, and may choose its next coordinate and order using all earlier outcomes in the path. This gives a fixed depth-first ordering of words, more general than ordinary lexicographic order. Return at most the first k=2^o(b) distinct words of A surviving the new hash, checking them on actual points. This permits adaptive nonempty questions to implement the order. Ignore any cost within the verifier for the lower bound.

Let M=floor(2^((1+γ)b)). Consider the first min(M,|A|) elements of A in this order. They are covered by ≤l+1 disjoint restrictions of A fixing bits to a path prefix, by cutting the order at its last included word. Each restriction uses the **same** partition. Pins may be forced locally to accept a single value, leaving a matrix indexed by all words with zeros off the restriction.

Each restriction contains fewer than 2^((1−γ)b) good true words by [the partition inequality](CUTS.md). All nongood true words together number at most 2X 2^(−b/3). A union bound gives

    Pr[true survivor in this initial segment]
       ≤ θ ((l+1) 2^((1−γ)b) + 2X 2^(−b/3))
       ≤ 2^(−γb+o(b)).

If |A|>M the number of survivors among the first M has mean Mθ and variance ≤Mθ. For k≤Mθ/2 Chebyshev bounds the probability of seeing fewer than k there by 4/(Mθ). Thus even checking the first k gives probability at most 2^(−γb+o(b)) of any true answer. Returning every survivor would incur at least Mθ expected outputs when |A|≥M. The proof controls an adversarial concentration of false positives late in the chosen order. Merely comparing global true and false counts would not suffice.

The bound holds conditional on any past history with a fresh independent hash and choices made before that hash. A union bound still gives negligible probability over 2^o(b) attempts, including G27's U times any fixed polynomial, if every chosen pattern has such a prefilter. Non-typical seeds cost an additional o(1) in the unconditional statement. This obstructs a high-probability replacement on the ordinary list law. It does not lower-bound a strategy intentionally selecting atypical lists. One can even choose among 2^o(b) such orders or prefilters after seeing the fresh coefficients by a further union bound, provided that menu was fixed before the draw. Choosing an unrestricted new order after inspecting the coefficients, unbounded adaptive skipping, or changing the hash density is outside this argument. For example an oracle knowing one true survivor can put that word first by changing the preferred polarity of each bit. This exposes the hypothesis and supplies no cheap way of finding the survivor.

## Can a large contracted body stay fixed?

Here the topology may be fully nonlocal. Allow a library of L₀ fixed networks, each with ≤v vertices of degree ≤Δ, all depending on the filters and target. For a fresh query select a library member and replace any ≤k vertices by an arbitrary interacting subnetwork. The only contact with the unchanged part is through the incident wires. Preserve the same visible pins as terminals of the unchanged interface, charging any pin whose predicate moves to the changed part. Equivalently attach a permanent degree-one terminal to each visible input. Arbitrary coefficients and wiring inside the replaced part are allowed. The completed network must describe the accepted words for that hash, so subsequent pinning tests this relation. A scalar black box separately recompiled for every yes/no question is outside this definition.

Fix a library member and a choice of changed locations. Replace the changed part by an arbitrary tensor on the h≤kΔ boundary bits. The map from these entries to all visible values is linear, or a Boolean union of supports in the existential model. Apply the sparse-column argument in [the cut proof](CUTS.md) with all visible pins on the unchanged side and each possible replacement as one column. All answers whose supports have size ≤d can together use at most da 2^h distinct visible words. This bound includes destructive cancellation modulo powers of two.

For exact G27 isolation, each true word can be isolated by some hash, since the probability is at least 1/(8H₀). Taking d=1 and union over all possible locations and all bodies gives

    log |T| ≤ log L₀ + log a + kΔ + log Σ_{i=0}^k binom(v,i).        (4)

For k≤v the sum costs at most k log(ev/k) bits when k>0. Thus if L₀=2^o(b), a and v are polynomial in b and Δ≤ceil(s^0.9), necessary edits satisfy k(Δ+O(log b))≥(1−o(1))b. Even choosing the changed locations after seeing the hash cannot implement the entire family by editing a constant number of low-degree tensors at s=O(b polylog b).

There is also a distributional statement. Let R₀ denote the right side of (4). For networks that realize the exact subset T intersected with the fresh bucket on the hashes on which they claim success, the chance of a nonempty exact answer is at most

    θ d 2^R₀ + θ |T|/d.

For answers of size ≤d use the support union and the probability θ of each word surviving. For larger buckets use Markov on the true count. If R₀≤(1−ε)b choose d=ceil(2^(εb/2)) to get 2^(−εb/2+o(b)) for fixed ε>0. The same estimate holds when the new network correctly returns just a subset of true bucket words, since its size is bounded by the true count. The location count and changed edge budget are both material.

A dense precontraction of a fixed body with a particular h-bit open boundary stores 2^h entries if tabulated in full. With a single fixed cut and all singleton answers available, h≥log|T|−log a, making that table exponential. This does not price a compressed representation, prove a runtime lower bound for updating k vertices or rule out G27, whose hash wiring has order b input edges. The two results have different premises. The first concerns a reusable prefilter with limited routing. The second allows arbitrary routing and restricts how much changes per query.

## Why both edit terms are needed

Consider n visible pins with the fixed requirement that exactly one is set. A constant-state left-to-right counter truncated at two implements this test with constant degree and O(n) edges. At each pin also forbid the value one with a replaceable unary test. Editing one gate to allow it at position i leaves just the i-th unit vector. Thus even an edit with one boundary bit can expose n different singleton answers through the choice of location. The location term in (4) cannot in general be discarded. Taking independent copies multiplies the possible outputs.

Conversely, with a fixed set of edit sites and a supplied word, split its l bits into blocks of size at most Δ and compare each block to its supplied literal at a changed vertex. This uses ceil(l/Δ) changes and linear edges, meeting the order of the interface requirement for arbitrary singleton words. This is a representation example. It assumes the answer has been supplied and therefore is not a way of finding a singleton of the curve-sum relation.
