# Cold cost of the unit-row construction

## Data and preparation

Use the explicit unbounded family from [G30](../g30/COSTS.md). Supply a nonsingular short Weierstrass curve over F_p, p>3, with known full prime order r comparable to p and a nonidentity public generator. For a particular subfamily take consecutive primes r<p with p−r≤√p, and the lexicographically first nonsingular pair of coefficients giving trace p+1−r. Such gaps occur infinitely often since otherwise consecutive prime square roots eventually differ by at least 1/2, contradicting divergence of prime reciprocals. These traces are inside the Hasse bound and prime to p for large p, so [Waterhouse, Theorem 4.1](https://www.numdam.org/article/ASENS_1969_4_2_4_521_0.pdf#page=17) gives ordinary classes. The curves here are supplied inputs. Searching for their defining coefficients is outside the cost of processing an input. Field and group bit lengths differ by O(1).

Use [the design](DESIGN.md) with A=r^(1/(k+1)). Select P by dyadic interval prime sampling above max(2p,r), with deterministic primality testing at expected polynomial bit cost as in [Akshima et al., §5.1](https://opencryptology.org/2026/3187.pdf#page=26). Determine w by comparing (rw)^(k+1) with rP^(k+1). The other ceilings use rational arithmetic. All thresholds have polynomial bit length.

The t+k−1+2J filters use O((t+k+J)b) expected random bits and storage. Invert the w images in each wide pool and image zero in every width-one pool, paying for failures and surplus successes. Validate codes by range, curve equation, square roots, parity and the infinity convention. Sorting and checking take V poly(b) expected bit work and O(Vb) bits, including every retained occurrence and its address. Abort if any shared size misses its prescribed range or either side has too few occupied draws. There is no recognition test for the spectral or rank proof events. The group schedules have explicit consecutive indices. No arrangement of an exponentially large table appears as a short constant inside a decision.

For the conditional group application form the q targets by independent uniform coefficient pairs on the two supplied public points. This costs O(b) expected random bits and group operations. Reject zero and repeated targets, a loss O(1/r). As in G30, tag selection and row processing depend on points and independent coins only. The probability theorem itself takes fixed admissible targets.

## Residual search and first answer

One endpoint pair and signed target define the known residual u=T_s−x−y. For a fixed first shared pool the visible word has

    ℓ=k ceil(log₂ w)=k b/(k+1)+O(k)

bits, in the order of the shared positions. Test first pools in order, skipping negative root decisions. On the first positive root, at most ℓ exact prefix tests determine the lexicographically first word by trying zero first. A pair therefore costs at most t+ℓ decisions. The first-pool index is external. The fixed seed for each shared position and u are the only varying constants in a network. Recovered points come from the paid dictionaries. A physically invalid first tuple causes rejection on that pair and target, without advancing to another representative. If no valid bridge row has been obtained yet, continue with the next bridge. Repeated physical entries across different rows retain their occurrence addresses.

For k=1 the residual itself is the shared point, so direct computation of the t images and membership checks suffice. In general use the [complete verifier](../g28/COSTS.md). A finite point must have canonical coordinates and satisfy the curve equation. Link its code 2x+(y mod 2) to the required image modulo P and enforce its cutoff. Infinity has code 2p and a unique full triple. A nonsquare, invalid inverse image or odd encoding at ordinate zero fails. Use the complete group law including identities, opposite points, zero-ordinate doubling, tangent and chord branches. Protect inactive divisions with nonzero dummy denominators and test the final sum. With [Akshima et al., Corollary 1](https://opencryptology.org/2026/3187.pdf#page=12) and [§5.3](https://opencryptology.org/2026/3187.pdf#page=27) each constant-size arithmetic check and group addition takes O(b) Boolean edges and O(b^(3/4)) degree. Routing copies, range checks and fixed prefix bits have linear overhead.

Use bipartite subdivision and a parameter s a large absolute multiple of kb. This gives O(s) Boolean edges and vertices, degree ≤ceil(s^0.9) and a uniform description ℒ of polynomial length, with polynomial local entry evaluation time and space. Use indicator entries and truncation length one. Precision E+1 bits for E actual Boolean edges prevents wraparound over at most 2^E assignments. Nonzero contraction detects existence even with multiple hidden extensions. Rebuild for every decision if necessary. Under the [Boolean contraction theorem, lines 21–43](https://github.com/openai/math/blob/main/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-reduction.tex#L21-L43) a decision has upper estimates

    Q_dec = (s+ℒ)^O(1) 2^O(s/√log s) bit operations,
    workspace (s+ℒ)^O(1) bits.

This is conditional on the external results as stated. The list and projection proofs do not require the contractor. They also confer no free efficient method to evaluate the proof functions on all possible residuals.

For a first actual selected test row begin with the R diagonal pairs of the first group on the base slice. The pairs are disjoint in addresses. On good shared pools each succeeds with probability ≥0.9δ(1−(2k+1)/r) by [the pair calculation](PAIRS.md). Their conditional independence gives constant probability of at least one success. Restarting after R failures bounds expected cold work for a first row by poly(b)(V+R Q_dec), using sequentially organized endpoints and decoding individual points directly if needed. Each affine image can be inverted without a dictionary scan. Constructing the lists has already been charged. In the full procedure these pairs may simply be visited first without any early restart. One row need not give a usable relation.

## Entire trial

There are at most H_req=2nB+a nR requests and H_req(t+ℓ) decisions. The complete schedule uses Θ(nR)=Θ(A²) pair tests up to constants. Results may be streamed. At most two bridge rows per left-right validation index and at most a nR selected test rows are emitted. To cap the latter, abort above 400n total emitted rows. This costs o(1) probability by [the volume estimate](RANK.md). Empty requests, multiple matches, omitted bridges, physical repeats and duplicates all count towards the work cap. Sequential lists can be grouped by index with ordinary polynomial bit addressing. Even a full scan of O(V) records per pair fits O(V³) work up to polynomial factors.

Incremental elimination on occurrence columns and tags takes O(n V²) field operations with a dense basis and provenance. Store O(V² b) bits for the basis and combinations, O(Vmb) for the witnesses and O(Vb) for the lists and seeds. A basis of original point rows plus an offending row gives a certificate on at most the actual number of retained columns plus one. Recheck every filter, point, schedule, coefficient, sign, group sum and cancellation on occurrence and physical columns. Require a nonzero tag image. Neither the maximum matching nor the subsets exposed in the proof need to be computed.

Conditioning on the targets, the second coefficients of their independently sampled pairs remain uniform independent because the first public point generates the group. The selected nonzero direction therefore has zero denominator with conditional probability 1/r. Charge the scalar operations and final public equality check. Abort and restart on failure. The probability of successful completion is 1−o(1), by intersection of all the proved events. Independent fresh trials cost expected trial work divided by this probability, even if costs and successes are correlated. With V=Θ(t A) the resulting upper estimates are

    work     poly(b) ( A² Q_dec + V³ ),
    storage  O(V² b + V m b) + poly(s) bits.

The illustrative full oracle would instead enumerate about t A^k shared tuples, costing r^((m−2)/(m−1)) up to polynomial factors. That enumeration is confined to the public toy experiments.

## Optimization and comparison

Since t≤b² the log₂ work estimate is O(b/(k+1)+kb/√log(kb)+log b), including the doubling of the first term for pair requests. The product of the two leading scales is Θ(b²/√log b). Balancing at k of order (log b)^(1/4) gives conditional expected time 2^O(b/(log b)^(1/4)) and log₂ storage O(b/(k+1)+log b). This matches the order in [Akshima et al., Corollary 2](https://opencryptology.org/2026/3187.pdf#page=27) on a narrower family. The [deterministic comparison](https://opencryptology.org/2026/3020/text) addresses a different worst-case bound. The present estimate gives no strict time improvement. It is not a lower bound on nonlocal computation or on future arithmetic encodings.

In [G29](../g29/PREFIX.md) the unknown slots after ordinary prefix selection already had total address length near b. Here the shared positions cover a sparse fraction of the group, with an external price of about A² pair choices. The [cycle result](CYCLES.md) explains why reducing the number of fixed requests by a power is difficult at fixed arity. A symbolic joint decision or a list-dependent schedule requires its own price. The [APS search](https://opencryptology.org/2017/609/text) knows the coefficient pairs for its sampled inputs. A useful single relation can suffice there. Its search cost does not follow from our analysis of unknown columns.
