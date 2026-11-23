# Prime-field graph index calculus: e2e at p = 2^31 - 1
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

## Honest boundary

* IC **does not** beat rho at any measured size.  The tuned Brent r-adding rho costs
  `~1.68 sqrt(n)` group operations; index calculus spends `~2 p^(2/3)` trials.
  Measured IC/rho over the ladder: 7.31x .. 28.83x.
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
