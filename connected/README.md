# Connected APS verifier · the cost of small states

**The degree can be made small. The search cost remains.** For a fixed target the new [implementation](rolling.py) achieves linear expected wire count and constant expected maximum degree on the specified random instances. It achieves this by finding the viable states first. The compiler has already answered the existence question before handing the graph to a contractor. On this route compiling a small network is as expensive in its leading exponent as the original split search.

For a reusable verifier with a target input we obtained a different result. With high probability in the independent-weight model, any exact Boolean network must transmit a linear number of bits across every balanced address cut. Combining this with a weighted separator theorem rules out a particular size target for **planar** verifiers, including ones with auxiliary state and arbitrary distribution of target bits. Neither result is a universal lower bound for prime-field ECDLP.

## Results

| Model | What changed | What limits it |
|---|---|---|
| [Previous joint verifier](../joint/README.md) | Two vertices compare one shared point | Both vertices have linear degree. |
| [Fixed target, rolling state](FRONTIERS.md) | Each predicate reads one bit and the incoming and outgoing state codes. Codes identify partial sums that admit a completion. | The two fronts must meet before the codes are known. |
| [Reusable verifier](SEPARATORS.md) | Allow arbitrary auxiliary state and layout, with the target supplied as an input. | For a planar graph with E wires and maximum degree Δ, EΔ=Ω(B²) with high probability in this model. |

Here B is the number of normalized choice bits. In the binary-block family B=ceil(log₂ r), with prime subgroup order r comparable to the field size. The independent-weight proofs use one or two positions per block. Longer progressions give correlated digit weights. The implementation handles all power-of-two sizes, but the probability bounds are not asserted for those correlated families.

### Why the low degree is misleading

On two deterministic toy panels of 256 instances each, at most five states at a time survived and maximum degree was at most seven. Building the two fronts used 23,871 and 23,992 group additions against 24,064 each for the simple split enumeration without merging duplicates. This excludes trimming, sorting, memory and verification, all of which cost extra. The [recorded counts](test_rolling.txt) concern group additions, not elapsed times.

Giving the algorithm the best order for free changes the following cost. The first two rows are separate 24-instance samples. The final row is a 20-instance holdout. Every possible order was covered by subset dynamic programming, checked independently on smaller inputs.

| Prime field | Bits | Mean frontier additions, fixed order | Mean with best order | Saving |
|---|---:|---:|---:|---:|
| 1279 | 11 | 93.29 | 87.33 | 6.39% |
| 2017 | 11 | 94.00 | 88.75 | 5.59% |
| 3329 | 12 | 125.80 | 122.15 | 2.90% |

For B=256 the [simultaneous count](FRONTIERS.md) bounds the duplicate fraction of every half-list below 3×10^−8, except with probability below 2^−61+2^−87. That is an analytic estimate, verified with integer arithmetic, not an experiment on a 256-bit curve.

### Partial recompilation

The [update bound](UPDATES.md) bridges these models. Even if the compiler chooses which predicates to change after seeing the target, a linear-size bounded-degree template needs linearly many edits for constant success when those edits are its only access to the target. This is an information constraint, not a time lower bound. The next useful case is a sparse nonplanar verifier with cheap distributed target updates, where neither a small cut nor a small update set can be assumed.

## Reproduction

Run `exp compute -- bash replay.sh` from this directory. It compares the six deterministic programs against their saved outputs using Python's standard library. The ecdb metadata endpoint returned HTTP 503, so the checks use the same synthetic fixtures and public toy parameters as the prior notebook. Field primality, nonsingularity, point count and the generator cycle are verified by the [shared toy code](../cycle2/network.py). No benchmark of large tensor contraction was performed.

- [Test criteria](TESTS.md) and [rolling tests](test_rolling.py) include 101,250 pin configurations, every internal state assignment in the smallest panel and an independent signed-row oracle.
- [Cut checks](cuts.py) compare the number of states to distinct nonempty residual languages, and [their output](cuts.txt) gives the order optimization.
- [Split target calculation](split_target.py) and [output](split_target.txt) check the counting certificate. [Splice tests](splice.py) examine all balanced cuts on a separate small sample. [Output](splice.txt) includes exceptional cases. A zero measured lower bound means the test gave no information.
- [Independent audit](audit.py) and [output](audit.txt) cover the held-out panel, all-zero and unsatisfiable cases, the finite probability inequalities and 706 weight vectors compared with all 24 bit orders.
- [Adaptive updates](updates.py) checks the exact attainable target characterization by exhaustive Boolean table replacement. [Output](updates.txt)
