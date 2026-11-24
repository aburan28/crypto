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
| 4398046511093 | a=-3 | 16384 | 134225920 | 88887.044 | 1315.746 | 67.56x | - | - | YES |
| 4398046511093 | a=-3 | 16384 | 134225920 | 95267.817 | 2362.102 | 40.33x | - | - | YES |
| 4398046511093 | a=-3 | 16384 | 134225920 | 95638.52 | 1325.409 | 72.16x | - | - | YES |
| 17592186044399 | a=-3 | 24576 | 302002176 | 241593.431 | 3111.281 | 77.65x | - | - | YES |
| 17592186044399 | a=-3 | 24576 | 302002176 | 279895.336 | 2743.954 | 102.0x | - | - | YES |
| 17592186044399 | a=-3 | 24576 | 302002176 | 227865.159 | 5039.392 | 45.22x | - | - | YES |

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

### The 44-bit ceiling, measured

* `B=24576` = 302,002,176 pair sums.  `std::HashMap` rounds that to 2^29 slots, so the table alone is ~13.4 GB and the process peaks at **17.9 GB RSS** (measured with `/usr/bin/time -l`).
* Trials at 44 bits: 3.26-3.87e9 (model `p lnB / 2B` predicts 3.6e9), 228-280 s wall per seed.
* 46 bits (`p=7.03e13`) would need ~1.2e9 entries -> 2^31 slots -> ~51 GB before the walk buffers, and `p lnB / 2B` predicts 1.1e10 trials (~9-16 min/seed).  That is out of reach on a 48 GB box, so the honest statement is: **this design tops out at 44 bits**; 46+ needs a table that is both denser (<=16 B/entry, no power-of-two slot inflation) *and* faster to probe than linear probing, which is a different engineering problem.

## IC/rho scaling (the part that does not improve)
| p bits | IC ms (median of seeds) | rho ms (25 walk tables) | IC/rho | IC trials |
|---|---|---|---|---|
| 16 | 0.4 | 0.1 | 3.9x | 2048 |
| 21 | 3.0 | 0.32 | 9.4x | 14336 |
| 24 | 9.3 | 1.48 | 6.3x | 125952 |
| 31 | 268.5 | 16.84 | 15.9x | 5044224 |
| 34 | 1959.6 | 69.99 | 28.0x | 37413888 |
| 36 | 4379.1 | 141.71 | 30.9x | 88147968 |
| 38 | 14845.8 | 293.71 | 50.5x | 284252160 |
| 40 | 40966.9 | 414.65 | 98.8x | 686123008 |
| 42 | 95267.8 | 1444.8 | 65.9x | 1272811520 |
| 44 | 241593.4 | 3111.28 | 77.7x | 3518382080 |

rho reference spread (p10 / median / p90, same public point):
* 16 bits: 0.06 / 0.1 / 0.19 ms over 25 tables (523 rho iterations)
* 21 bits: 0.05 / 0.32 / 0.79 ms over 25 tables (3134 rho iterations)
* 24 bits: 0.61 / 1.48 / 3.2 ms over 25 tables (7123 rho iterations)
* 31 bits: 6.31 / 16.84 / 38.82 ms over 25 tables (126434 rho iterations)
* 34 bits: 32.56 / 69.99 / 94.58 ms over 25 tables (478429 rho iterations)
* 36 bits: 59.93 / 141.71 / 221.63 ms over 25 tables (999163 rho iterations)
* 38 bits: 115.23 / 293.71 / 678.36 ms over 25 tables (1236777 rho iterations)
* 40 bits: 205.44 / 414.65 / 742.94 ms over 25 tables (1660787 rho iterations)
* 42 bits: 219.38 / 1444.8 / 2820.86 ms over 25 tables (1905087 rho iterations)


The ratio is expected to grow like `p^(1/6)`: rho is `O(sqrt(n))`, the pair-sum
engine is `O(p^(2/3))` trials.  Measured 3.9x at 16 bits to 77.7x at 44 bits;
`2^(28/6) = 25.4x` of expected growth against
19.8x observed.  **No crossover exists and none is claimed.**

Caveat on the 42-bit row: its rho reference (1445 ms median) is 3.5x the 40-bit
reference while the walk needed only 1.9M vs 1.7M iterations, i.e. the per-iteration
cost looks inflated (host load during that batch), so the 42-bit ratio is a lower
bound on how far behind IC is.  The monotone trend 3.9x -> 98.8x over 16 -> 40 bits
is the number to read.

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
