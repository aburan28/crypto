# Prime-field scaling receipts and the S59 comparison

Two archives supply finite-range measurements on prime-field curves. The 13–25-bit archive exposes enough information to check 72 scalar outputs on 36 targets. The 16–42-bit archive records timings and verification counts. Its largest prime field has order 4,398,046,511,093. Neither archive contains the S59 field prime 288,230,445,959,117,953 or measures an S59 scaling exponent. [S59 fixture identities](../generalized_jacobian_degree_two_census_20261208/RESULTS.md) [pcc:unverified]

## Which scalar outputs can be checked?

| Workspace #483 population | Records | What the archive supports |
|---|---:|---|
| Primary scaling series | 28 curves × 2 arms | 56 scalar outputs checked against 28 point targets |
| Companion series | 8 curves × 2 arms | 16 scalar outputs checked against 8 additional point targets |
| 15-bit factorial panel | 10 groups × 5 arms | 50 four-target batch records reporting 200 successful verifications |
| 17-bit factorial panel | 8 groups × 5 arms | 40 four-target batch records reporting 160 successful verifications |

For each of the 36 scaling targets, the checker verifies that the recorded field and group orders are prime, counts the curve points with PARI, and checks the stored result from each arm by forward multiplication, `[x]G = Q`. Every equality held. The five arms within each factorial group share an ordered-target digest. The panel files store a verification count and that digest, so their 360 reported outcomes cannot be replayed individually from the panel files alone. The combined figure of 432 counts outcomes across arms. The factorial timings describe four-target batches. [Scaling records](https://github.com/isogeny-labs/workspace/blob/9ea77b6d569e8744e55ac86838e81f5e94412601/docs/notes/pure-ic-e2e-breakthrough-drive-20261208/data/multirung_e2e_scaling_20261208.json) · [15-bit batches](https://github.com/isogeny-labs/workspace/blob/9ea77b6d569e8744e55ac86838e81f5e94412601/docs/notes/pure-ic-e2e-breakthrough-drive-20261208/data/composition_panel_15b_20261208.json) · [17-bit batches](https://github.com/isogeny-labs/workspace/blob/9ea77b6d569e8744e55ac86838e81f5e94412601/docs/notes/pure-ic-e2e-breakthrough-drive-20261208/data/composition_panel_17b_20261208.json) [pcc:unverified]

The primary series has four distinct curves per rung at seven field-size labels from 13 through 25 bits. The table gives ordinary least-squares slopes of log cost on log subgroup order n across those 28 curves. Counted operations and wall time are separate responses. The checker reproduced all four point estimates from the paired rows and verified that the archived phase counts sum to each arm's total. [Protocol](https://github.com/isogeny-labs/workspace/blob/ab38999aad3d32faf094f7a87c4a4a8a98fecee9/docs/notes/pure-ic-e2e-breakthrough-drive-20261208/PROTOCOL.md) · [Published fits](https://github.com/isogeny-labs/workspace/blob/9ea77b6d569e8744e55ac86838e81f5e94412601/docs/notes/pure-ic-e2e-breakthrough-drive-20261208/data/multirung_e2e_scaling_20261208.json) [pcc:unverified]

| Recorded arm | Counted-operation slope | Wall-time slope |
|---|---:|---:|
| Baseline | 1.19788 | 1.12588 |
| Composed arm (AB) | 1.11049 | 1.05387 |

## What the 42-bit timing column measures

Track 26 of workspace #487 has 88 aggregate rows across four arms. The rows report 576 target verifications. The arm named `PureIC_Cold_2LP_TargetEmbed` has 26 distinct subgroup orders on 17 field primes, reporting 72 verifications. Eight rows have one target, four have two, and fourteen have four. The receipts provide aggregate costs and counts without individual scalar and point outputs. These 72 reported verifications are from a separate study from the 72 equalities checked above. [Track 26 raw rows](https://github.com/isogeny-labs/cryptanalysis/blob/66731ddf50ac9b038b7fa30e7742aba8429f81e5/research/prime_ecdlp_cuberoot_ic_20261209/data/track26_42bit_2lp_pure_ic.jsonl) · [Lab summary](https://github.com/isogeny-labs/workspace/blob/ca8d00f45ed91c0977f6e309c53057dfaaea3e10/docs/notes/prime-ecdlp-cuberoot-pure-ic-42b-20261209/phase6_summary.json)

For the target-embedded arm, `rel_ms` includes the full once-measured `locus_ms` and the average measured relation time per target. The total adds average linear-algebra time. The online field is zero because target work occurs during the relation phase. Startup, some initialization, and final verification fall outside these timer windows. The separate two-stage arms also include locus time in relation time and add their average online time. Across all 88 rows, the displayed `cold_total_ms` agrees with `rel_ms + la_ms + online_avg_ms` to within 0.0011 ms, allowing for printed rounding. [Target-embedded timing boundary](https://github.com/isogeny-labs/cryptanalysis/blob/66731ddf50ac9b038b7fa30e7742aba8429f81e5/research/prime_ecdlp_cuberoot_ic_20261209/src/phase6_42bit_montgomery_2lp_ic.c#L1389) · [Two-stage reporting](https://github.com/isogeny-labs/cryptanalysis/blob/66731ddf50ac9b038b7fa30e7742aba8429f81e5/research/prime_ecdlp_cuberoot_ic_20261209/src/phase6_42bit_montgomery_2lp_ic.c#L1317)

| Target-embedded subgroup population | Curves | Counted multiplication slope | Timed-phase slope |
|---|---:|---:|---:|
| All recorded subgroup orders | 26 | 0.72539 | 0.48252 |
| Subgroup order has at least 20 bits | 20 | 0.75336 | 0.56395 |
| Subgroup order has at least 27 bits | 11 | 0.77520 | 0.70319 |

The cutoffs use the bit length of n. The two curves labelled 42 bits by field size have 40-bit and 42-bit subgroup orders. The 0.70319 entry is a fresh fit to the archived time column using the same 11-row subset as the published multiplication fit. This sensitivity to the range and the cost unit matters when interpreting a headline exponent. All six point estimates exceed one third. The comparison arms in these archives are other index-calculus configurations. Neither archive supplies matched Pollard-rho timings for these runs. [Track 26 producer summary](https://github.com/isogeny-labs/cryptanalysis/blob/66731ddf50ac9b038b7fa30e7742aba8429f81e5/research/prime_ecdlp_cuberoot_ic_20261209/data/phase6_summary.json)

## Reproduction

From a SageMath Python environment, run `python verify.py` in this directory. The checker uses the GitHub CLI to read five data files at fixed commits, checks each SHA-256, and recomputes the results above. With those files saved under their original basenames, `python verify.py --inputs DIRECTORY` works offline. It verifies supplied scalar outputs and the arithmetic of reported costs. The underlying solver executions and clocks were not rerun. [Checker](verify.py) [pcc:unverified]

## Measurements of polynomial-system degree

Tracks 16 and 21 record F4 rounds on two roughly 20-bit prime fields. A comparison of degrees across presentations requires the field, target class and completion status of each run.
