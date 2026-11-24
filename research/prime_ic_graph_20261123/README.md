# Prime-field graph index calculus: e2e from 16 to 38 bits

Anchor rung: `p = 2^31 - 1` (the requested Mersenne prime).  Boundary now 38 bits.
Generic single-limb Montgomery engine (`src/cryptanalysis/ec_ic_graph.rs`).
Relation step inverts the decomposition into a precomputed **pair-sum graph**
(`B^2/2` additions, `x(P_i+P_j)` keys) and samples targets on an
inversion-free Jacobian walk with one batched inversion per 1024 trials.
## Ladder (public synthetic known-answer, rho agreement control)
| p | preset | fb B | graph entries | IC ms | rho (Brent) ms | IC/rho | Semaev-S3 ms | speedup vs Semaev | verified |
|---|---|---|---|---|---|---|---|---|---|
| 65353 | j0 | 64 | 2080 | 0.378 | 0.052 | 7.31x | 9.032 | 23.9x | YES |
| 1048609 | j0 | 160 | 12880 | 2.982 | 0.201 | 14.85x | 143.725 | 48.2x | YES |
| 16777213 | j0 | 400 | 80200 | 9.253 | 0.847 | 10.92x | 2847.335 | 307.7x | YES |
| 2147483647 | a=-3 | 1536 | 1180416 | 266.763 | 14.133 | 18.87x | - | - | YES |
| 2147483647 | a=-3 | 1536 | 1180416 | 269.154 | 10.821 | 24.87x | - | - | YES |
| 2147483647 | a=-3 | 1536 | 1180416 | 268.498 | 9.312 | 28.83x | - | - | YES |
| 17179869143 | a=-3 | 2048 | 2098176 | 2055.713 | 65.714 | 31.28x | - | - | YES |
| 17179869143 | a=-3 | 2048 | 2098176 | 1959.638 | 45.247 | 43.31x | - | - | YES |
| 17179869143 | a=-3 | 2048 | 2098176 | 1745.849 | 39.718 | 43.96x | - | - | YES |
| 68719476731 | a=-3 | 3072 | 4720128 | 4379.052 | 80.749 | 54.23x | - | - | YES |
| 68719476731 | a=-3 | 3072 | 4720128 | 4287.022 | 44.381 | 96.6x | - | - | YES |
| 68719476731 | a=-3 | 3072 | 4720128 | 5411.075 | 76.908 | 70.36x | - | - | YES |
| 274877906899 | a=-3 | 4096 | 8390656 | 14845.769 | 241.28 | 61.53x | - | - | YES |
| 274877906899 | a=-3 | 4096 | 8390656 | 15427.998 | 272.358 | 56.65x | - | - | YES |
| 274877906899 | a=-3 | 4096 | 8390656 | 14843.583 | 283.409 | 52.38x | - | - | YES |
| 1099511627689 | a=-3 | 6144 | 18877440 | 40966.939 | 234.191 | 174.93x | - | - | YES |
| 1099511627689 | a=-3 | 6144 | 18877440 | 40766.755 | 669.057 | 60.93x | - | - | YES |
| 1099511627689 | a=-3 | 6144 | 18877440 | 50551.237 | 334.38 | 151.18x | - | - | YES |

## Stage split at p = 2^31-1
| stage | ms |
|---|---|
| factor_base | 0.562 |
| linear_algebra | 0.686 |
| pair_graph | 45.642 |
| relations | 219.434 |
| total | 266.682 |
| verify | 0.005 |

Trials 5044224, hits 5533, trials/relation 3281.863, dependent rows 3996, factor-base logs verified 64/64.

## B sweep at p = 2^31-1 (fixed target seed 20261126)
| fb B | pair_graph ms | relations ms | trials | tpr | IC total ms |
|---|---|---|---|---|---|
| 2048 | 125.956 | 345.628 | 4812800 | 2348.853 | 474.067 |
| 3072 | 204.707 | 183.351 | 2279424 | 741.759 | 392.119 |
| 4096 | 427.807 | 327.008 | 2507776 | 612.101 | 760.622 |

B=1536 stays the local minimum at this p: B=3072 cuts trials/relation 4.2x (742 vs 3131) but the B^2 pair-graph build (204.7 ms) plus LA/elim (144 ms) swallow the relation-phase gain; B=4096 doubles the graph build again. The engine trial budget scales with the restart policy (~16.4k trials per restart), so larger B needs a larger budget to realize its tpr advantage.

### Where the 40-bit rung actually spends its time

Two effects dominate and neither is the hit probability:

1. **Coupon-collector tail.**  Relation rows are edges of a graph on the factor base, so the matrix reaches full rank only when every vertex is covered.  That needs `~(B/2) ln B` hits, and the last few uncovered vertices cost a long tail: at fixed B=12288 the trial count over three seeds was 403M / 589M / 679M (1.7x spread), which swamps any B retune.  Single-run B comparisons in this regime are noise.
2. **Table size vs trial count.**  Over three seeds, B=6144 (18.9M entries, ~1.1 GB) gives a 41.0 s median and B=12288 (75.5M entries, ~2.4 GB) gives 41.1 s: the 1.6x trial reduction is exactly cancelled by the table build (1.1 s -> 5.0 s) and the larger LA.  B=8192 sat between the two.  So the rung is at the point where memory and time trade one-for-one; a compact table (~16 B/entry instead of ~32) is what would move it, and 42-44 bits after that.

Consequence for the ledger: report a median over seeds and never a single run at these sizes.

## IC/rho scaling (the part that does not improve)
| p bits | IC ms (median of seeds) | rho ms (median of seeds) | IC/rho | IC trials |
|---|---|---|---|---|
| 16 | 0.4 | 0.05 | 7.3x | 2048 |
| 21 | 3.0 | 0.2 | 14.8x | 14336 |
| 24 | 9.3 | 0.85 | 10.9x | 125952 |
| 31 | 268.5 | 10.82 | 24.8x | 5044224 |
| 34 | 1959.6 | 45.25 | 43.3x | 37413888 |
| 36 | 4379.1 | 76.91 | 56.9x | 88147968 |
| 38 | 14845.8 | 272.36 | 54.5x | 284252160 |
| 40 | 40966.9 | 334.38 | 122.5x | 686123008 |

The ratio is expected to grow like `p^(1/6)`: rho is `O(sqrt(n))`, the pair-sum
engine is `O(p^(2/3))` trials.  Measured 7.3x at 16 bits to 122.5x at 40 bits;
`2^(24/6) = 16.0x` of expected growth against
16.9x observed.  **No crossover exists and none is claimed.**

## Honest boundary

* IC **does not** beat rho at any measured size.  The tuned Brent r-adding rho costs
  `~1.68 sqrt(n)` group operations; index calculus spends `~2 p^(2/3)` trials.
  Measured IC/rho over the ladder: 7.31x .. 174.93x.
* The gain is against the *incumbent Semaev-S3 sweep* on the identical curve and
  public point: 23.9x .. 307.7x across 16/20/24 bits.
* `j = 0` cannot be pushed to this prime: every one of the six j=0 twist orders at
  `p = 2^31-1` is composite (checked from `4p = A^2 + 27B^2`, A=92324, B=1566),
  so a prime-order j=0 group does not exist here. The 31-bit rung is on `a = -3`.
* No key-recovery claim, no asymptotic sub-rho claim, no ledger promotion.

## Reproduce

```bash
# toolchain: rustc >= 1.98 (the crate uses stabilised AtomicU64::try_update)
cargo +1.99.1 build --release --example prime_graph_ic_ladder
cargo +1.99.1 build --release --example prime_graph_ic_selftest
./target/release/examples/prime_graph_ic_selftest
./target/release/examples/prime_graph_ic_ladder --bits 16 --seed 20261123 --compare-semaev --out research/prime_ic_graph_20261123/artifacts/ladder_16bit.json
./target/release/examples/prime_graph_ic_ladder --bits 20 --seed 20261123 --compare-semaev --out research/prime_ic_graph_20261123/artifacts/ladder_20bit.json
./target/release/examples/prime_graph_ic_ladder --bits 24 --p 16777213 --a0 --seed 20261123 --fb 400 --compare-semaev --out research/prime_ic_graph_20261123/artifacts/ladder_24bit_semaev.json
for s in 20261123 20261124 20261125; do
  ./target/release/examples/prime_graph_ic_ladder --p 2147483647 --seed $s --fb 1536 --out research/prime_ic_graph_20261123/artifacts/mersenne31_a3_seed$s.json
done
python3 research/prime_ic_graph_20261123/build_report.py
python3 research/sat_factor_base_review_20260908/autolab/boundary_autolab.py claim-check --report research/prime_ic_graph_20261123/claim_draft.json --stage end_to_end_dlp
```
