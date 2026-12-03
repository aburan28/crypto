# M31 graph control: collection loop (2026-11-29)

**Change** in `../../native/mitm_four_fast.rs` (lever 8 probe kernels). [pcc:unverified]

1. **Deferred, prefetched lookups.** The AVX2 kernel used to look up each filter pass inline, about 90k per run and 0.9% of probes. Each lookup waited on two dependent cache misses: the bucket offset, then the 3.6 MB entry array.

   Passes are now queued during the block loop and resolved after it in three sweeps:
   - prefetch the bucket offsets;
   - read the offsets and prefetch each bucket's first entry;
   - scan the buckets and record matches.

   Matches go into a set and are sorted later, so the order does not reach the output. Without lookups, collection is about 2.3 ms per query; with them it was about 3.1 ms. That is how this cost was located.
2. **Two batch-inversion chains per chunk.** The forward pass was latency-bound: one serial multiply chain per lane, about 15 cycles per block. Blocks [0, h) and [h, n) now run as two interleaved chains. One inverse of the product of the two totals gives both starting inverses, at three extra vector products per chunk.
3. **One field inversion per chunk.** The lane products are inverted together with Montgomery's trick: 1 inversion plus 3(n − 1) multiplications, where n is the number of lanes (8 for AVX2, 16 for AVX-512). This replaces one exponentiation-based inversion per lane.
4. **AVX-512 kernel (16 lanes).** It is used at runtime when the CPU has AVX-512F; otherwise AVX2 blocks of 8, otherwise the scalar kernel. It uses:
   - masked blends for the X/Y deinterleave and the multiply recombination;
   - a 16-word `vpgatherdd` Bloom test;
   - filter and special tests that return mask registers directly.

   An empty remainder no longer reaches the scalar kernel.

## Exactness

All rows of `EXACTNESS.txt` give the normalised hash `a3f1e8a9…`, scalar `987654321` and 915116 distinct pair sums. That covers the new build at 1, 2, 3, 4 and 8 threads, lever sets `124568` and `1234567`, the AVX2-only intermediate build and `main`.

The group additions charged are unchanged. Inversions and multiplications change to match the work actually done:

| 1 thread | `main` | new |
|---|---:|---:|
| fp inversions | 13,052 | 4,428 |
| fp multiplications | 38,109,222 | 37,697,734 |

`cargo test --release` passes 5 tests. New among them is `avx512_couple_kernel_matches_scalar_kernel`, which gives the same relation set, group additions and special-path inversions as the scalar kernel. The AVX2 kernel test was updated for one inversion per chunk.

## Cost

`timing-e2e.jsonl` comes from `../../native/bench_e2e.sh`: 15 rounds, each arm a separate cold process, interleaved within each round. All binaries were built in the same `577d6c2c` export tree (`BUILD_SHA256SUMS`).

| arm | median collection | median cold wall | median process wall | median user + sys |
|---|---:|---:|---:|---:|
| `main`, 1 thread | 35.1 ms | 55 ms | 62 ms | 56 ms |
| new, AVX2 path only, 1 thread | 30.7 ms | 53 ms | 59 ms | 52 ms |
| new, 1 thread | 25.2 ms | 46 ms | 52 ms | 46 ms |
| `main`, 4 threads | 16.0 ms¹ | 23 ms | 28 ms | 78 ms |
| new, 4 threads | 12.8 ms¹ | 20 ms | 27 ms | 62 ms |

¹ Collection overlapped with the graph stage.

Paired per-round ratios against `main`, median (range):

| measure | 1 thread | 4 threads |
|---|---:|---:|
| collection | 1.33× (0.98–2.11) | |
| collection, AVX2 path only | 1.13× (0.57–1.73) | |
| cold wall | 1.17× (0.95–1.73) | |
| process wall | 1.16× (1.00–2.29) | 1.04× (0.65–1.56) |
| CPU time | 1.19× (1.11–1.32) | 1.23× (0.96–1.52) |

**Against #5319** (`timing-vs-5319.jsonl`, 9 interleaved rounds on the same host and session, with #5319's `1234567` single-thread default as reference):

| measure | median | paired median (range) |
|---|---:|---:|
| reference process wall | 749 ms | |
| new, 1 thread, process wall | 54 ms | 13.84× (9.1–16.5) |
| new, 1 thread, CPU time | | 15.15× (14.1–16.2) |
| new, 4 threads, process wall | 26 ms | 29.9× (21.8–37.0) |

The single-thread path reaches 15× by CPU time but not quite by wall time; median wall is 13.8×.

**Instructions** (`CALLGRIND.txt`): valgrind does not emulate AVX-512, so callgrind runs the new binary's AVX2 path, and the AVX-512 kernel cannot be counted this way. On the AVX2 path the kernel executes more instructions than `main`'s (165.6 M against 147.6 M; process 313.9 M against 293.2 M), because of the two chains, the block closure and the deferred-lookup sweeps. It still runs 1.13× faster in collection, because fewer cycles stall. [pcc:unverified]

## Caveats

- **Host.** One shared, noisy 4-vCPU Firecracker container, with AVX-512 available. On a CPU without AVX-512, only the AVX2-path changes apply (collection 1.13× here). [pcc:unverified]
- **Wall-time ratio.** The host ran faster in this session than in earlier ones (`main`'s 1-thread wall was 62 ms here, 78 ms yesterday). Ratios come from interleaved rounds within one session.
- **Not yet done.** No independent-host replay, validator or `benchmarks/` row.
