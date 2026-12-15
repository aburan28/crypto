# Support under postselection, including feedback alternatives

Use the [growing range](COSTS.md) and [valid rows](DESIGN.md). A packet means one attempt for control and anchor, a whole pair for feedback. The experiments use independent packets after fixing the common data. In feedback expose the initial guest, all six fresh words, both signs and the three possible demands u₁,u₂⁰,u₂¹. Include every matching word, including invalid matches for counting. No actual search needs to enumerate them for the positive result.

**Two conclusions with high probability.**

* With at most one retained choice per attempt, every projection uses Ω(N) attempts for anchor and feedback, Ω(N/m) for control. The choice of closing word and even each guest can be arbitrary for this counting argument, with the specified number of fresh words preserved.
* Even in the union with all alternatives and **both** feedback branches, every projection uses more than N/b¹⁶⁰ distinct packets in its reduced expansion. This second bound counts packets bearing nonzero reduced information, including differences between alternatives. It does not force that many nonzero net validation coefficients. The corresponding number of distinct closing demands needed is also Ω(N/b¹⁶⁰).

These are indexed results. [Physical coincidences](PHYSICAL.md) treats the change of equivalence relation. The proof uses fresh words produced before any deletion, with the specified signed choices. It does not transfer unchanged to independently scheduled rows made entirely of old words.

## One choice per attempt

Suppose there are t nonzero validation multipliers. By (1) or (3) and Σ λ=0, cancellation is required of the full-word addresses themselves. In each slot a used address must occur at least twice, even allowing arbitrary nonzero multipliers. With f fresh words and c other words per attempt, the ft independent draws therefore occupy at most k=floor((f+c)t/2) addresses. Here (f,c) is (2,1), (3,2) or (m−1,1). This includes guest words among the arbitrary choices and allows an adversary to make them agree with fresh entries.

For a fixed subset and slot of size n the probability is ≤binom(n,k)(k/n)^(ft) ≤ e^k(k/n)^(ft−k). Slots are independent for the original fresh draws. For the first two designs the union over subsets is bounded at each t≤c₀N by

    [(eL/t) (C sqrt(t/N))^ℓ]^t.

Choose absolute c₀ small enough. At t/N≤c₀ the bracket is increasing in t and tends uniformly to zero since L=O(ℓN). Sum a geometric series. For the control t≤c₀N/m use instead the bracket (eL/t)[e^(m/2)(mt/N)^((m−2)/2)]^ℓ using n≥N/2. Its maximum tends to zero too. No assumption on the output order or success filtering enters. This reasoning would fail with arbitrarily many extra differences, whose addresses could supply the needed repeats.

## Counting all alternatives

Fix the size and L² event of [the proof](PROOF.md). Also require that a uniform demand has probability ≤b¹⁶/N of admitting two different raw words sharing an address in any slot. The [G33 pair count](../g33/SUPPORT.md) gives this with high probability by Markov from μ²((1+1/N)^ℓ−1). These requirements are on the lists before sampling any packets. Analyze successfully initialized anchors and fillers, with the uncapped valid guest law. Remove the negligible cap event at the end.

Call the initial guest, when present, and **all** raw closing words the auxiliary words of a packet. Count a repeated use of the same first answer as a guest just once. For feedback, conditional on G and signs, u₁,u₂⁰ are independent with each point mass ≤(1+δ²)/r. Any two of the three prospective demands obey the same joint upper bound (1+δ²)²/r² by an invertible change. No triple independence is claimed. Distinct packets are independent. Thus all prospective demands are distinct with high probability by O(L²/r), including the two possible second branches. The cap

    Σ_packets (number of all words in packet)² ≤ N b²⁰

holds with high probability by Markov. Indeed the mean square R at uniform argument is O(μ²), the remaining word count is O(m), and there are O(ℓN) packets. This cap is used as a restriction on events, never a conditional sampling law.

Mark a packet if any two different auxiliary records share any slot address. This includes a guest hitting a closing word. Within a single demand use the preceding G33 estimate. Between two demands use joint domination by the uniform law. The expected number of pairs sharing an address is O((V/r)² ℓ/N), by counting ordered word pairs, with V the raw volume. For a guest use O((V/r)ℓ/N) conditional on its value. Consequently there are ≤b²⁵ marked packets with high probability. These estimates also cover equal raw words at different requests.

### Fresh words inside their own packet

With high probability **each** fresh word has at most ℓ/4 slots meeting any other word inside its packet. Meetings with other fresh words cost at most 2^ℓ(O(m/N))^ceil(ℓ/8) for at least ℓ/8 hits by independent slots. For meetings with auxiliary words fix one distinguished fresh word position. In a comparison experiment keep the guest, signs and distinguished word, replacing the primary demands (one, or u₁,u₂⁰) by independent uniforms. Reconstruct u₂¹ by the exact affine formula. The density of the actual marginal on these variables has bounded second moment. Indeed after fixing the distinguished word there is at least one other independent fresh word for its primary demand, and the other primary demand if present has independent fresh inputs. Each remaining density has squared mean ≤1+δ² by convolution. This comparison is on a marginal, without conditioning on the other fresh words.

In the comparison experiment, on auxiliary size ≤√N b¹⁰, the distinguished word has probability at most

    2^ℓ (2 b¹⁰/√N)^ceil(ℓ/8)

of hitting auxiliary addresses in at least ℓ/8 slots. Fix the auxiliary data first. Cauchy transfers the square root of this bound times a constant to the actual law. The result is r^(−Ω(1)) because ℓ log b=o(b). Union over N poly(b)=r^o(1) positions and use the volume cap. This step protects a fresh word even in a marked packet. Treating it as independent of the solutions of its own equation would give an unjustified bound.

### Expose only packets carrying information

Collect the validation multipliers for each attempt. If the total at an attempt is nonzero, its fresh incidences have this coefficient, and its packet has a distinguished fresh word. At least one such attempt is necessary since each attempt has a single signed tag. If all totals in a packet vanish, only auxiliary word differences can remain. Treat the initial guest as one word, and the two roles of a fed answer as the same word. Ignore packets whose total reduced contribution vanishes.

Select the t packets with nonzero contribution except that **marked packets consisting solely of differences** may all be left outside. There is at least one selected packet. For a packet with a nonzero attempt total take its distinguished fresh word. At least 3ℓ/4 of its slots must be repeated outside the packet. For an unmarked packet consisting of differences choose any auxiliary word of nonzero coefficient. All its slots must be repeated outside. Common terms canceled globally by Σ λ=0, so only other contributing packets can supply those repeats. This reasoning uses reduced rows. In the control, a difference between two closing bundles alone can be represented by subtracting the two full reduced rows. When incomplete base bundles are also supplied one should include those differences in the counted population even without a valid validation. They use exactly the same raw demands.

For each fixed subset first reveal the complement. Give all words in marked outside packets for free to the exposure argument. Randomly order the t selected packets. At each packet score the largest number of slots in any one of its words repeating earlier addresses, including the marked outside supply. For a fixed successful selection each required outside repeat is available with probability ≥1/2. Hence the expected total over orders is ≥3ℓt/8. Since the maximum is ℓt, at least 1/6 of orders give ≥ℓt/4. This avoids a factorial loss even for a data-dependent selection.

On the caps, at most Z=b⁴⁰√(Nt) earlier addresses are present per slot by Cauchy. Stop if this bound is ever exceeded. Given the past, seeing a word with at least j such hits costs at most

    b¹⁰ 2^ℓ (2Z/N)^j.

For fresh words use independent addresses. For a valid guest multiply that bound by at most two for rejection. For closings, count ≤V binom(ℓ,j)(2Z/N)^j words and use the marginal demand bound O(1/r) for each. This reasoning is unconditional on marks in the selected subset. Sum over the score profiles and subsets. The probability contribution at t is at most

    6 binom(L,t) [ (ℓ+1)b¹⁰ 2^ℓ (2 b⁴⁰ sqrt(t/N))^(ℓ/4) ]^t.

For t≤N/b¹⁶⁰ the bracket after including eL/t increases in t and its maximum is bounded by O(ℓ b¹⁶⁰)(ℓ+1)b¹⁰ 2^ℓ(2 b⁻⁴⁰)^(ℓ/4)=o(1). Sum geometrically. This proves the packet bound. Each contributing packet with a nonzero validation uses a closure and a pure difference also requires a closing demand. No closing demand is shared across packets on the distinctness event. This proves the final assertion for the specified population. The argument does not require recovering every matching word to compute one projection.
