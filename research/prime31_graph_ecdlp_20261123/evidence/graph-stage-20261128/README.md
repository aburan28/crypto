# M31 graph control: graph stage (2026-11-28)

**Change** (`../../native/mitm_four_fast.rs`). The graph stage (sort, replay, rank) and the output record do the same work with fewer instructions. [pcc:unverified]

1. **Pseudo-Mersenne reduction in the rank.** The modulus is n = 2³¹ − 36817, so 2³² ≡ 2 · 36817 (mod n). The delayed reduction (`LazyRank::reduce`) now folds three times, v ↦ (v ≫ 32) · 73634 + (v mod 2³²), and finishes with two conditional subtractions. The AVX2 version uses one `vpmuludq` per fold. This replaces a scalar `%` per u64.

   LLVM did not vectorise the plain scalar fold, which is why the AVX2 version is written by hand. The unit test `rank_fold_matches_modulo` checks both against `%` at the edges and on 100,000 pseudo-random u64.
2. **Four eliminations between reductions**, where there were three. The bound (n − 1) + 4(n − 1)² < 2⁶⁴ is a compile-time assertion.
3. **Less bookkeeping in the rank:**
   - zero coefficients are skipped before `%`;
   - pivot normalisation multiplies only nonzero entries (FB pivots average 56 nonzeros of 679);
   - the end-of-row check reduces only RHS, not the whole row. The LP columns are still checked.
4. **Output record.**
   - Each relation row is built directly as a `serde_json::Value`, not through `json!`'s serializer.
   - All rows are moved into the final record instead of being deep-copied by `json!`. serde_json is built without `preserve_order`, so maps are sorted and the bytes of the output do not change.

## Exactness

`EXACTNESS.txt` compares the whole output record, minus its clocks, against `main` at the same thread count: it is identical for 1, 2, 3, 4 and 8 threads with lever set `12345678`, and for lever sets `124568` and `1234567`. The normalised hash is `a3f1e8a9…` and the scalar is `987654321` throughout. `cargo test --release` passes all 4 tests.

## Cost

Timings are in `timing-e2e.jsonl`, from `../../native/bench_e2e.sh` with 15 rounds. Each arm ran as a separate cold process, interleaved within each round, and both were built in the same tree (`BUILD_SHA256SUMS`).

| arm | median graph stage (g) | median cold wall | median process wall | median user + sys |
|---|---:|---:|---:|---:|
| `main`, 1 thread | 7.84 ms | 69 ms | 78 ms | 66 ms |
| new, 1 thread | 7.20 ms | 64 ms | 70 ms | 64 ms |
| `main`, 4 threads | (overlapped) | 26 ms | 34 ms | 85 ms |
| new, 4 threads | (overlapped) | 26 ms | 32 ms | 81 ms |

Paired per-round ratios, `main` over new, median (range):

| measure | 1 thread | 4 threads |
|---|---:|---:|
| graph stage | 1.07× (0.86–1.27) | |
| cold wall | 1.08× (0.92–1.32) | |
| process wall | 1.04× (0.92–1.29) | 1.00× (0.54–1.50) |
| CPU time | 1.05× (0.98–1.17) | 1.03× (0.89–1.20) |

**Instructions** (`CALLGRIND.txt`, 1 thread):

| | `main` | new |
|---|---:|---:|
| process total | 314.4 M | 293.2 M (−6.7%) |
| `Rank::add`, inclusive | 44.1 M | 33.9 M |
| serde_json value building (rows and record copy) | 21.2 M | none |

These are modest gains. Most of the graph stage is still the dense FB elimination: 29,868 eliminations per run, over 5.6 M span elements. The rank computes at high IPC, so further gains need fewer element operations rather than cheaper ones.

## Measured and not done

| idea | measurement | why not done |
|---|---|---|
| Sparse FB pivots (list of nonzeros) | 96 nonzeros against 189 span elements per elimination | A per-update reduction for scattered updates costs more than the dense AVX2 axpy with delayed folds. |
| Sparse LP pivots | 579 LP eliminations per run (6.9 nonzeros each), against 29,868 FB eliminations | The LP share of the element work is about 5%. |
| Stop each FB axpy at the pivot's last nonzero | 5.33 M against 5.58 M span elements | 4.6% of the axpy work. |

A different elimination order is the next step if the graph stage matters. The per-query ranks and the scalar do not depend on the order, but that is a larger redesign.

## Caveats

- One shared, noisy 4-vCPU Firecracker container.
- The build is from the `577d6c2c` export.
- The single-thread path is still short of 15× against #5319.
- No independent-host replay, validator or `benchmarks/` row yet.
