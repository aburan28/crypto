# G16 · Test plan

Parent [G15](../g15/HASH.md) at 1ed9781. Commit to the following comparisons before running the new panels.

**Hypothesis.** Even with all the witnesses of every draw, the first triple-membership obstruction does not produce a frequent usable six-row circuit. For a fixed ordered circuit pattern with q rows, ℓ different indices, v slot-specific point variables, t draws and column bound n≥rρ, test the proposed bound on its expected number on the size-cap event,

    (t/r)^ℓ n^(v−q+ℓ) ρ^[ℓ<q].

A single counterexample under independent slots, pair inclusion at most ρ², single inclusion at most ρ and independent uniform targets disproves this bound. Normalizing by the probability of the cap or silently treating repeated indices as fresh would change the test. Try to extend to growing q. A small expectation for this pattern is insufficient to settle arbitrary dependency lengths.

1. On the existing order-five fixture use the full compressed code modulo 17 and thresholds 3 and 7. Compare exact counts of six-cycles under all pairs of seeds and all length-five target streams against a separate count by point assignments and partitions of row tags. Include a triple with excess mass. Track neutral and usable projection separately. Test a three-slot pairing on actual point sums and all affine seeds, using aggregated integer multiplicities.
2. Exhaust small signed systems in one slot including pins and inconsistent equations. Audit differences, rank and support using a separate null-vector check. Include field changes, and test the constants and powers in the asymptotic argument.
3. Hold out p=3329, r=3407 with PRNG seed 1603329, three slots, six independent seed triples and 32 streams per triple. Use t=ceil(3r^(1/3)), a full compressed code and w=ceil(h r^(1/3)/r). Compare first witness and all witnesses on the same point streams. Search for disjoint triples with identical incidence sums, including repeated indices, and check rank and tags. Plant a positive control on a dictionary after inspection and retain it separately. Record misses, uneven fibers, selection and work. No fitting to the holdout.

All examples concern public toy points and incidence ranks. A successful hit in these tests means a nonzero target projection. Denominator probabilities require a separate conditioning argument. No runtime advantage follows from these tests.
