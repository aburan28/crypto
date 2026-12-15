# Recursive Codex research goals · prime-field ECDLP

**North star.** Find a classical algorithm with a provable expected cost below √r on an explicit unbounded family of ordinary prime-field curves with a prime-order subgroup r ≍ p. Aim for a fixed exponent saving, then push toward r^o(1). State exactly how widely the result applies. Keep generic ordinary curves separate from exceptional families. A theorem about a restricted model is a branch result. Check current asymptotic results separately from the single-relation search question. See the [literature correction and scope](G6.md).

**Cycle 1 completed locally.** [Synthesis, comparison, limits and ranked successors](G6.md) · [Compact APS blocks](G6-seeds.md) · [Initial test criteria](TESTS.md) · [Replay](replay.sh)

| Node | Local evidence | Decision |
|---|---|---|
| G1 | [Counting and retries](G1.md) | Use the signed partition count. |
| G2 | [Conditional moments](G2.md), [exhaustive oracle](rectangles.txt) | Coarse tags fail in this model. Remove the disclosure limit. |
| G3a, G3b | [Dense roots and energy](G3.md), [panels](conditioning.txt) | Dense coefficients fail. Scale the conditional high-energy proposal. |
| G4.1, G4.2 | [Scaling and falsification](G4.md), [integer search](reuse.txt) | Conditional exponent tends to 1/3. Explicit coordinate intervals fail. |
| G5, G5.1 | [Translated differences and reindexing](G5.md), [all shifts](translates.txt) | Fixed-degree tags fail even after multiplication by a unit. |
| G6, G6.1 | [New derivation](G6.md), [holdout](audit.txt), [sign checks](checks.txt), [seed checks](seed.txt) | Test compact verification of affine blocks next. |

## Original cycle brief

The Codex goal tool holds one unfinished goal per thread. Execute this sequence serially. The native goal status is authoritative. This file is the durable research agenda, with proposed successors conditional on evidence.

| ID | Question | Deliverable and decision |
|---|---|---|
| G1 | What does one APS relation really cost? | [Assessment](G1.md) and [exact checks](counts.txt) verified. Move to G2. |
| G2 | Can a coordinate predicate reject whole rectangles of signed pairs before computing their sums, for four random labelled blocks of size n ≍ r^(1/4)? | Derive a work versus recall bound for an explicit predicate family. Give a constructive example or a scoped obstruction. Check the sharp case on exhaustive synthetic inputs and identify the weakest premise worth removing. |
| G3 | Can implicit elimination or a structured base evade G2 while retaining known labels? | Compare two mechanisms under the same distribution. Charge all label generation, conditioning, implicit algebra, memory and false positives. Require a derivation of the usable hit probability. If a premise fails, replace it with the most promising child identified by G2. |
| G4 | Can growing arity or reuse across partitions change the exponent? | Optimize integer block sizes and arity. Bound joint success under reuse, including correlations. Compare the best candidate against generic splitting and rho with the same accounting. Record a conditional exponent theorem or a precise inequality that rules out the proposed scaling. |
| G5 | Does the best idea survive outside APS? | Select a mathematically different route to prime-field point decomposition or a direct coordinate algorithm. Identify the extra structure it uses beyond generic group operations. Prove or falsify at least one new lemma that changes which approaches remain viable. |
| G6 | Which claimed saving survives adversarial checking? | Re-derive the strongest bound independently, check boundary cases and holdouts, and audit hidden preprocessing, sign costs, input access, memory, solver failures and field-to-bit conversions. Publish a local synthesis with the strongest surviving statement and next ranked questions. |

## Recursion rule

At each node, record the parent, hypothesis, parameter regime, priced success criterion, evidence, decision and children. Select the highest-value unresolved assumption. State the observation that would falsify it before testing. A positive result generates a scaling child and a falsification child. A negative result generates a child that removes the specific failed premise or switches mechanisms. Execute the most discriminating child first. Merge equivalent questions. Reopen a closed branch only with a changed mathematical hypothesis. Use the existing [local research assessment](../prime-field-ic-resumption-20261213/REPORT.md) and research catalogue to check for duplication.

For a research cycle, pursue at least two distinct mechanisms and one second-generation child. Feed the best surviving result into G6. If the answer remains open, prioritize the next genuinely distinct children against the recorded obstructions. Avoid unbounded process spawning and repeated benchmarks without a discriminating hypothesis.

## Standards

- Use the cold cost per verified success from G1. Separate single-instance and amortized costs. Include generation, all rejected work, verification, restarts, and peak space. Compare against the best applicable elementary method as well as √r.
- Distinguish proofs, conditional statements, heuristics, and measurements. A small-instance fit alone cannot establish a new asymptotic exponent. Keep negative conclusions scoped to their exact assumptions.
- Use synthetic mathematics and public toy instances. Query ecdb before using curve facts. Follow local AGENTS instructions and use exp for long jobs. Keep all evidence here, with deterministic checks and commands. No external publication is part of these goals.

## Cycle 2 · Compact affine verification

The [second synthesis](cycle2/G12.md) includes the cost comparison, independent proof, limits and ranked successors. [G7](cycle2/G7.md) gives the two encodings and [G8](cycle2/G8.md) studies local recognizability. [G9](cycle2/G9.md) handles adaptive selection. [G10](cycle2/G10.md) and the [G11 recursion ledger](cycle2/G11.md) address implicit shifts, early stopping and multiple features. See the [test criteria](cycle2/TESTS.md) and [replay script](cycle2/replay.sh). These results concern the stated models. No general single-relation APS speedup was established.

## Joint verifier follow-up

[Construction and validation](joint/README.md) · [Degree price, regrouping and fingerprint bounds](joint/COST.md) · [Replay](joint/replay.sh). A two-party verifier removes all per-block point interfaces. Its raw wire count is linear and its maximum degree is also linear. The cited contraction bound still does not give a sub-square-root APS search.

## Connected-state follow-up

[Rolling compiler and costs](connected/README.md) · [All-order count](connected/FRONTIERS.md) · [Reusable cut and planar bounds](connected/SEPARATORS.md) · [Replay](connected/replay.sh). Fixed-target compilation gives small states after a square-root-scale search. The reusable bound permits split input ports and arbitrary auxiliary states in the stated independent-weight model.

A [partial recompilation bound](connected/UPDATES.md) also covers adaptive choices of replacement predicates on a fixed template. This limits the amount of target information conveyed by a small edit set, without proving a runtime lower bound.

## G13 · Distributed target information on nonplanar graphs

Parent [connected-state follow-up](connected/UPDATES.md) at 2085565. The [hypothesis and falsifiers](g13/TESTS.md) test whether overlapping parity summaries and distributed target predicates permit simultaneous small degree and size. [Graph, costs and ranked handoff](g13/README.md) · [Walsh proof](g13/PARITIES.md) · [hidden witnesses](g13/WITNESSES.md) · [independent checks](g13/audit.txt) · [replay](g13/replay.sh).

For the specified independent binary weights the exact reusable model requires E Δ (h+1)=Ω(B²) with high probability. Here h counts free hidden bits at the remaining predicates after affine elimination. The sparse five-bit version failed on held-out cases, and the full-width exact control paid linear degree. This is a representation result. The first successor, G14, removes the low-freedom premise through interacting quadratic summaries. A second route studies the rank cost of allowing unknown labels in a coordinate-defined base.

## G14 · Quadratic summaries and joint tests

Parent [G13](g13/README.md) at b5b7c8f. [Hypothesis and falsifiers](g14/TESTS.md) · [cube argument](g14/CUBES.md) · [scope, wiring and costs](g14/TESTS-AND-COSTS.md) · [evidence and ranked handoff](g14/README.md) · [replay](g14/replay.sh).

Quadratic summaries improve some small sign predictors. On the independent binary-block model, polynomially many terminal checks of sublinear width still accept almost every independent pair if they retain all true pairs in the specified mixed model. The unrestricted joint quadratic closure test is finite evidence only. G15 pivots to early usable dependencies among decompositions over coordinate-defined bases with unknown labels.

## G15 · Early usable dependencies

Parent [G14](g14/README.md) at ce753e4. [Hypothesis and falsifiers](g15/TESTS.md) · [projected rank and acquisition proof](g15/RANK.md) · [hash scope and few-label bound](g15/HASH.md) · [cold costs, evidence and handoff](g15/README.md) · [replay](g15/replay.sh).

At bounded tuple density the number of independent targets needed for constant success is Ω(mn) for one row per draw with arbitrary preselected slots. The bound extends to all witnesses of a target when column points are independent uniforms. For actual pairwise affine hashes the repeated-witness argument covers short circuits and few active labels. G16 tests what happens at and beyond the first three-point membership obstruction.

## G16 · Multiple decompositions under affine hashing

Parent [G15](g15/README.md) at 1ed9781. [Hypothesis and falsifiers](g16/TESTS.md) · [Proof](g16/PROOF.md) · [Costs and published comparison](g16/COSTS.md) · [Evidence and handoff](g16/README.md) · [Replay](g16/replay.sh).

A repeated target forces a point or pair constraint in one independent slot. This controls the first triple-membership obstruction without assuming independent triples. At the usual size R=r^(1/m), O(mR) independent draws give vanishing probability of a net circuit on at most 2m+3 rows for m≥3 and m³ log(2m)=o(log r), even with all witnesses. G17 investigates simultaneous constraints across slots starting at q=2m+4, with m active tags.

## G17 · Simultaneous constraints after slot elimination

Parent [G16](g16/README.md) at 0307463. [Hypothesis and falsifiers](g17/TESTS.md) · [Rank and Fourier proof](g17/PROOF.md) · [Growing arity](g17/EXTENSION.md) · [Evidence, costs and handoff](g17/README.md) · [Replay](g17/replay.sh).

For three unsigned independently hashed full-domain slots at R=r^(1/3), O(R) independent draws give probability O(1/R) of a net dependence on at most eleven rows, with every witness allowed. A rank parity argument guarantees a mixed residual equation on the critical ten-row patterns. Many-slot extensions use a cycle criterion or a projected target constraint. G18 seeks simultaneous savings at twelve rows and on unresolved longer patterns.

## G18 · Several equations on the same seed

Parent [G17](g17/README.md) at c651b16. [Tests](g18/TESTS.md) · [Joint residual estimates](g18/JOINT.md) · [Twelve-row proof and enumeration](g18/TWELVE.md) · [Evidence, costs and handoff](g18/README.md) · [Replay](g18/replay.sh).

For three independent full-domain affine slots at t=O(r^(1/3)), the probability of a net dependence through twelve rows is O(r^(−1/6)). A fractional moment bounds existence without multiplying correlated list moments. Two sufficient criteria cover growing classes, including a family of 4ν rows. The all-length draw law stays open. G19 changes the model to a shared unknown base with public slot weights and prices the coverage and rank tradeoff.

## G19 · Weighted positions on a shared unknown list

Parent [G18](g18/README.md) at 3318d5c. [Hypothesis and falsifiers](g19/TESTS.md) · [Coverage proof](g19/COVERAGE.md) · [Merged rank and lower bound](g19/ACQUISITION.md) · [Predicate and costs](g19/COSTS.md) · [Evidence and handoff](g19/README.md) · [Replay](g19/replay.sh).

Let R=r^(1/m) and J be the product of factorials of the multiplicities of fixed nonzero weights. One shared bucketed list of expected size near R admits order RJ independent draws, matching the one-witness lower bound in the stated regime. Distinct weights give order R draws with O(mb) predicate edges. The contractor's constants and overall time remain unresolved. G20 will test weight families selected by the witness, including the cost to route positions and return the weight information.

## G20 · Coefficient families chosen by a witness

Parent [G19](g19/README.md) at 5ccfa52. [Hypothesis and falsifiers](g20/TESTS.md) · [Coefficient theorem](g20/FAMILY.md) · [Coverage](g20/COVERAGE.md) · [Acquisition bounds](g20/ACQUISITION.md) · [Costs](g20/COSTS.md) · [Audit, evidence and handoff](g20/README.md) · [Replay](g20/replay.sh).

At m inputs and m−1+t signed additions with t=O(m) and 2^t<r, the maximum effective coefficient factor to the power 1/m is Θ((t+1)^(1+t/m)/m). A witness-selected family with t=d(m−1) gives Θ_d(R/m^d) draws under the one-witness density and list conditions, including O_d(mb) predicate edges. This leaves the leading bit-time upper order unchanged. G21 will challenge the one-witness restriction on the actual succinct shared list.

## G21 · All witnesses of every draw on a shared list

Parent [G20](g20/README.md) at 40f0f99. [Hypothesis and falsifiers](g21/TESTS.md) · [Theorem and path count](g21/THEOREM.md) · [Growing arity](g21/GROWING.md) · [Audit and separate slots](g21/AUDIT.md) · [Cost ledger](g21/COSTS.md) · [Evidence and handoff](g21/README.md) · [Replay](g21/replay.sh).

For the single unscreened G20 list at bounded density and A/m²→∞, every witness of B=o(A) independent draws gives a full-row-rank pool with probability tending to one. The result covers all lengths and growing m. The order A=(r/F)^(1/m) therefore still applies. G22 will remove the bounded-density hypothesis, compare two versus three target tags and price within-target differences.

## G22 · A denser list with two or three targets

Parent [G21](g21/README.md) at 29619c8. [Hypothesis and falsifiers](g22/TESTS.md) · [Exact evaluation criterion](g22/RANK.md) · [Anchor and validation proof](g22/VALIDATION.md) · [List laws and lower bounds](g22/LISTS.md) · [Full-rank threshold](g22/FULL.md) · [Costs](g22/COSTS.md) · [Audit, evidence and handoff](g22/README.md) · [Replay](g22/replay.sh).

For fixed m≥3 and bounded weight families, a uniform injection or most fixed code permutations have an order threshold S=(r/F)^(1/(m−1)) for a projection from two variable-total or three fixed-nonzero-total tags. Full column rank needs an additional logarithmic factor in the witness density. Explicit randomization and output costs prevent a time claim. G23 asks how far this transfers to prescribed compressed coordinates and succinct list laws.

## G23 · Few targets with prescribed compressed codes

Parent [G22](g22/README.md) at d3552bd. [Hypothesis and falsifiers](g23/TESTS.md) · [Projection and layered rank](g23/THEOREM.md) · [Signed graph](g23/GRAPH.md) · [Cuts](g23/CUTS.md) · [Sampling and selection bias](g23/SAMPLING.md) · [Costs](g23/COSTS.md) · [Audit, evidence and ranked successors](g23/README.md) · [Replay](g23/replay.sh).

At fixed m≥3 and b=ceil(log₂ r), expected list size r^(2/m) b⁶ with polynomially many affine buckets suffices for one projected dimension with two variable-total or three fixed-nonzero-total tags on balanced prescribed encodings. Logarithmically many layers with cross-layer rows give full column rank under the stated prehash conditions. Complete output still costs order r b^(6m) rows in expectation for one layer. G24 tests the smallest useful dependency and the effect of allowing many possible supports below the single-graph exponent.

## G24 · The smallest useful dependency after seeing the list

Parent [G23](g23/README.md) at aa3c3d5. [Hypothesis and falsifiers](g24/TESTS.md) · [Support and branching lower bounds](g24/LOWER.md) · [Arithmetic ordering](g24/LATTICE.md) · [Binary certificate proof](g24/SHORT.md) · [Cold costs](g24/COSTS.md) · [Evidence, audit and handoff](g24/README.md) · [Replay](g24/replay.sh).

Uniform injections need linear support at sufficiently large constant multiples of S under the G22 color hypotheses. Bounded integer weights need at least logarithmic support for arbitrary lists with random tags. A prescribed arithmetic ordering with m affine buckets gives a projection at order S with constant probability and logarithmic certificates for L^(m−2)/r growing, separating it from uniform sampling below exponent 2/m for m≥5. Its words expose group indices. G25 will test shifted unknown anchors with cheap membership and count independent anchor constraints.

## G25 · Short public shifts of unknown compressed anchors

Parent [G24](g24/README.md) at 9ee75e5. [Hypothesis and falsifiers](g25/TESTS.md) · [Threshold](g25/THEOREM.md) · [Linear shifts and lifting](g25/LIFT.md) · [Residual graph proof](g25/FLOW.md) · [Counts and obstructions](g25/COUNTS.md) · [Costs](g25/COSTS.md) · [Audit and handoff](g25/README.md) · [Replay](g25/replay.sh).

At fixed m, independent full-domain affine pools and overlapping digit shifts give exactly one projected dimension with total expected size Θ_m(b⁹ r^(2/m)/D). Short digits give o(r^(2/m)) with linear bit edges. Longer digits give exponent 1/m+1/(2(m−1)) with the available superlinear verifier. The lift uses O_m(U log(2D)) point rows for U expected anchor occurrences. Enumerating all rows still exceeds the square-root target. G26 will challenge the cost of finding a useful spanning set.

## G26 · Acquire a projection without enumerating the witnesses

Parent [G25](g25/README.md) at b0ee8e8. [Hypothesis and falsifiers](g26/TESTS.md) · [Robust projection](g26/ROBUST.md) · [Isolation, rank and certificate](g26/ACQUIRE.md) · [Binary lift](g26/BINARY.md) · [Cold costs](g26/COSTS.md) · [Evidence, audit and handoff](g26/README.md) · [Replay](g26/replay.sh).

At fixed m a squared marginal bound gives simultaneous robustness to deleting X/b¹⁴ separated controls. Hash isolation and adaptive rank growth use O_m(U poly_m(b)) decisions and emitted rows. For binary shifts the same tuples supply their own lift. Taking the external decision bounds as stated gives r^(6/13+o(1)) cold work at m=13, weaker than the existing prime-field subpower guarantee. G27 will test uniform growth of m, including graph cuts, the predicate and every hidden arity factor.

## G27 · Uniform acquisition at growing arity

Parent [G26](g26/README.md) at 929cc63. [Hypothesis and falsifiers](g27/TESTS.md) · [Affine plane and density](g27/PLANE.md) · [Uniform proof](g27/PROOF.md) · [Sampling and actual lift](g27/ACQUIRE.md) · [Costs and bottleneck](g27/COSTS.md) · [Audit, evidence and handoff](g27/README.md) · [Replay](g27/replay.sh).

For prime t≥3, m=t+1≤b/8, the affine plane has sharp conditional exponent (2t−1)/t². The new density and the O(m²) incident patterns give one projection with two signed or three positive targets on the supplied ordinary family. Subject to the external encodings and contraction theorem this matches the published 2^O(b/(log b)^(1/4)) time order at t of order (log b)^(1/4). The 26 verified toy lifts and six full-population misses are recorded separately. G28 will challenge the O(mb) bit width of the sum verification.

## G28 · Short addresses, local routing and fresh isolation

Parent [G27](g27/README.md) at 23be34c. [Hypothesis and falsifiers](g28/TESTS.md) · [Distance on fixed targets](g28/SLICE.md) · [Information across cuts](g28/CUTS.md) · [Routing tradeoff](g28/ROUTING.md) · [Approximation and specialization](g28/SEARCH.md) · [Charged comparison](g28/COSTS.md) · [Evidence, audit and handoff](g28/README.md) · [Replay](g28/replay.sh).

Bounded-reach binary hierarchies with at most ceil(√b) visible bits per leaf require Θ(b log b) edges in the optimizing arity range. The lower bound permits cancellation and subpower false-positive overhead. Direct long wires retain G27's conditional time order. G29 will challenge the reusable-verifier assumption by allowing full specialization after a fresh hash and testing amortized access to pinned answers.

## G29 · Prefix isolation and shared scalar answers

Parent [G28](g28/README.md) at 98859a6. [Hypothesis and falsifiers](g29/TESTS.md) · [Prefix sampler](g29/PREFIX.md) · [Scalar rank](g29/SCALAR.md) · [Batch queries](g29/BATCH.md) · [Linear measurements](g29/FORMS.md) · [Cold costs](g29/COSTS.md) · [Evidence, audit and handoff](g29/README.md) · [Replay](g29/replay.sh).

A fixed partition leaves half the point slots unknown and b+o(b) free bits, sharp to leading order for the stated spread of prefix proposals. Shared feature dimensions for sound answers to independent fresh pairs have exponential lower bounds in two models. A short slope library escapes the fresh-pair premise. Neither construction improves the conditional time exponent. Of 22 missed public toy panels, 21 still had zero projection on all separated rows. G30 will test lower-density projection by measuring and bounding conditional rank growth across independent validation pools.

## G30 · Projection with sparse shared pools and independent validation

Parent [G29](g29/README.md) at e060ec0. [Hypothesis and falsifiers](g30/TESTS.md) · [Theorem](g30/THEOREM.md) · [Endpoint identities](g30/IDENTITY.md) · [Sampling](g30/SAMPLE.md) · [Rank and deletion](g30/RANK.md) · [Lower scale](g30/LOWER.md) · [Costs](g30/COSTS.md) · [Checks](g30/CHECKS.md) · [Audit and handoff](g30/README.md) · [Replay](g30/replay.sh).

With k shared positions and separately paid width-one endpoints, the sufficient list exponent is 1/k for k=m−2 with unit rows or k=m−1 with two equal-total positive weight patterns. The private-address design has a necessary scale of 2/(2k+1) for uniform targets. The conditional time exponent remains unchanged. G31 will challenge the private-address condition by reusing endpoints in a sparse graph of unit-coefficient tests.

## G31 · Shared validation endpoints with unit coefficients

Parent [G30](g30/README.md) at b16f5d7. [Hypothesis and falsifiers](g31/TESTS.md) · [Design](g31/DESIGN.md) · [Spread](g31/SPREAD.md) · [Rigidity](g31/RIGIDITY.md) · [Pairs](g31/PAIRS.md) · [Postselection](g31/RANK.md) · [Converse](g31/CYCLES.md) · [Cold cost](g31/COSTS.md) · [Evidence](g31/CHECKS.md) · [Audit and handoff](g31/README.md) · [Replay](g31/replay.sh).

Reusing endpoint columns permits m distinct unit-coefficient points and list size O(m A) for A=r^(1/(m−1)), with a constant deletion margin. For fixed m the order A² pair schedule is tight in the stated independent endpoint and random-target model. The conditional time order remains unchanged. G32 will try to replace the quadratic number of cold searches with joint tests of potential partners.

## G32 · Correlated validation and joint partner searches

Parent [G31](g31/README.md) at c5956b9. [Hypothesis and falsifiers](g32/TESTS.md) · [Design](g32/DESIGN.md) · [Proof](g32/PROOF.md) · [Lift](g32/LIFT.md) · [Sparse solver](g32/SOLVE.md) · [Hidden groups](g32/ARRAYS.md) · [Cold cost](g32/COSTS.md) · [Checks](g32/CHECKS.md) · [Audit and handoff](g32/README.md) · [Replay](g32/replay.sh).

Generating validation points on a prescribed sum slice permits a joint partner search with m−1 or 2(m−1) live shared positions. The wider version uses √A poly(b) decisions and A poly(b) work outside them for A=r^(1/(m−1)). It preserves unit rows after expanding private joins. This improves the fixed-arity conditional bound over G31's pair schedule. The optimized time order stays unchanged. G33 will test whether cooperating searches can reduce simultaneous verifier width while retaining the smaller list scale.

## G33 · Adaptive cooperation between partial-sum searches

Parent [G32](g32/README.md) at 2629ab9. [Hypothesis and falsifiers](g33/TESTS.md) · [Full-population support](g33/SUPPORT.md) · [Adaptive tests](g33/ADAPTIVE.md) · [Reusable scores](g33/SCORES.md) · [Independent tables](g33/GRAPH.md) · [Construction and costs](g33/COSTS.md) · [Checks](g33/CHECKS.md) · [Audit and handoff](g33/README.md) · [Replay](g33/replay.sh).

In the growing G32 regime, even one projected combination needs N/poly(b) distinct endpoint occurrences with high probability. Under the specified degree and side-information bounds the query count at d live slots is rN/N^d up to polynomial factors. Independent-table communication has a separate barrier. The unrestricted time question stays open. G34 will investigate implicit high-degree intersection tests on translated partial sums, where exact zeros may evade both degree and score-mass restrictions.

## G34 · High-degree products and translated zero tests

Parent [G33](g33/README.md) at 9458673. [Hypothesis and falsifiers](g34/TESTS.md) · [Input family](g34/FAMILY.md) · [Exact product](g34/PRODUCT.md) · [Translation rank](g34/RANK.md) · [Sharp zeros](g34/ZEROS.md) · [Address moments](g34/MOMENTS.md) · [Cold costs](g34/COSTS.md) · [Checks](g34/CHECKS.md) · [Audit and handoff](g34/README.md) · [Replay](g34/replay.sh).

A product over two lists of sums admits evaluation in nearly linear work in their combined lengths. This leaves square-root-scale lists for the full word. For reusable separated translation values, dimension times extension degree is at least r^(1/8)/poly(b) on the specified large-order families even with only the actual opposite shifts. Short polynomials that vary with the residual can escape on all but a dispensable fraction of rows. G35 will seek a cheap computation of the address power sums needed to construct them.

## G35 · Shared first-slot masks and selected address sums

Parent [G34](g34/README.md) at 6637ab6. [Hypothesis and falsifiers](g35/TESTS.md) · [Isolation and projection](g35/ISOLATION.md) · [Approximate composition](g35/COMPOSITION.md) · [Batch coefficients](g35/BATCH.md) · [Candidate filters](g35/FILTER.md) · [Cold costs](g35/COSTS.md) · [Evidence](g35/CHECKS.md) · [Audit and handoff](g35/README.md) · [Replay](g35/replay.sh).

One verified address sum per shared filter and residual can replace the long moment vector for projection. All 781,803 toy coefficient checks agreed. The bank produced 14 verified projections in 32 panels. A restriction on almost multiplicative labels survives batch specialization under two explicit decoding models. Computing the fixed sums cheaply remains open. G36 will try extracting just the requested residues of a translated differential.

## G36 · Selected residues and regular reciprocal coefficients

Parent [G35](g35/README.md) at b4f31d0. [Hypothesis and falsifiers](g36/TESTS.md) · [Residues](g36/RESIDUES.md) · [Fixed-input high coefficient](g36/HASSE.md) · [Moving reference](g36/MOVING.md) · [Transposed trace](g36/TRACE.md) · [Costs and projection](g36/COSTS.md) · [Evidence](g36/CHECKS.md) · [Audit and handoff](g36/README.md) · [Replay](g36/replay.sh).

The translated residues give the requested counts and address sums. One order-(p−2) coefficient of regular reciprocals also suffices. Partial cancellation within groups still forces high expanded precision in a rational model. The 816,915 toy coefficient checks all agreed and 13 of 32 shared-bank panels projected. G37 will seek a direct trace of a high power on short slot algebras without expanding their product.

## G37 · Division-free detection and traces of high powers

Parent [G36](g36/README.md) at 724f2d9. [Hypothesis and falsifiers](g37/TESTS.md) · [Projective trace](g37/PROJECTIVE.md) · [Scalar recurrences](g37/WINDOWS.md) · [Sections](g37/SECTIONS.md) · [Tensor powers](g37/POWERS.md) · [Costs and projection](g37/COSTS.md) · [Checks](g37/CHECKS.md) · [Overlap and handoff](g37/BRIDGE.md) · [Audit](g37/README.md) · [Replay](g37/replay.sh).

A complete projective test needs one final Fermat power. Short recurrences for the summed powers are rare across centers even on short prefixes. A separate obstruction covers intermediate powers across arbitrary balanced partitions. The 813,384 toy traces all agreed, with 19 of 32 shared-bank panels projected. G38 will change validation sampling to test deliberate reuse of joins across endpoints.

## G38 · Shared joins and correlated closures

Parent [G37](g37/README.md) at 872b2c2. [Hypothesis and falsifiers](g38/TESTS.md) · [Construction](g38/DESIGN.md) · [Proof](g38/PROOF.md) · [Support](g38/SUPPORT.md) · [Physical coincidences](g38/PHYSICAL.md) · [Tradeoffs](g38/REUSE.md) · [Costs](g38/COSTS.md) · [Evidence](g38/CHECKS.md) · [Audit and handoff](g38/README.md) · [Replay](g38/replay.sh).

One closing search per validation suffices, even with a common join and paired feedback. A single-choice projection still needs Ω(N) shared-design attempts. A weaker support bound survives all alternatives. Postselected short cycles with consistent reused halves contribute no new constraints on typical inputs. The 48 toy panels gave 28 first and 29 alternative projections. The optimized conditional time order remains unchanged. G39 will test the top coefficient of a product of elliptic evaluation forms.
