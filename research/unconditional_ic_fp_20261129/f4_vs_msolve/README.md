# In-house `f4_fp` vs msolve on Semaev decomposition systems: where the gap is (2026-11-30)

**Status:** development measurement on the shared 4-vCPU container, one thread, `[pcc:unverified]`.
It is not a benchmark row, and it makes no speed claim about either solver in general. Parent:
[`../split/README.md`](../split/README.md), whose earlier note said "`f4_fp` is about 3.5× slower than
msolve". That note compared different work. This study measures the gap like for like and finds
where it comes from.

## Setup

- **Systems.** The FULL m = 3 decomposition systems of `../split`: `S_4(X_1, X_2, X_3, x_R)` plus
  `X_i^k = 1` with `k = round(2^{b/3})`, b = 13, 14, 15, instances i = 0–3 (same seeds,
  `sha256("split-ab/v1|b|3|i")`).
- **Arms.** Each instance runs twice per arm, in alternating order
  ([`profile_ab.py`](profile_ab.py), driver binary
  [`examples/f4_profile_semaev.rs`](../../../examples/f4_profile_semaev.rs)).
- **Gate.** The `f4_fp` and `msolve -g 2` bases must have the same leading monomials. They do on
  12 of 12 instances.
- **Process start-up.** Measured on a trivial system and subtracted: msolve 0.003 s, Singular 0.006 s.

## 1. Like-for-like times (median of 4 instances, best of 2 runs)

| bits | k | f4_fp solve | msolve -g 2 (basis only) | msolve -P 1 (basis + parametrization) | Singular std | f4_fp / msolve -g 2 |
|--:|--:|--:|--:|--:|--:|--:|
| 13 | 20 | 1.56 s | 0.89 s | 3.14 s | 16.0 s | 1.8 |
| 14 | 25 | 3.88 s | 1.94 s | 1.95 s | 57.2 s | 2.0 |
| 15 | 32 | 20.8 s | 7.09 s | 7.32 s | 249 s | 2.9 |

- **Which `f4_fp` figure.** The comparable `f4_fp` figure is `solve`. On these systems F4 accounts for
  100.0 % of `solve`; substitution, root finding and filtering are below 0.1 %. The separate `f4_gb`
  arm ran with the per-step run log on, which adds a staircase walk every step (8 % of instructions
  in callgrind). It is reported in [`profile_results.md`](profile_results.md) but not used for
  conclusions.
- **The earlier "3.5×".** It set `f4_fp.solve` against `msolve -P` on one b = 15 instance. msolve's
  parametrization is itself sometimes much slower than its basis: at b = 13 on instances 2 and 3 it
  took 5.4 s against 0.9 s. Like for like, the gap is **1.8× to 2.9×, and it grows with size**.
- **Singular `std`** is 10–35× slower than both. It is a reference point only.

## 2. Same algorithm, same trace

msolve's `-v 2` round log and `f4_fp`'s run log on instance 0:

| bits | F4 rounds (msolve / f4_fp) | rounds with identical (degree, pairs selected) | total matrix rows (msolve / f4_fp) | largest matrix (msolve / f4_fp) |
|--:|--:|--:|--:|--:|
| 13 | 394 / 393 | 392 / 393 | 56,556 / 56,683 | 679 × 3055 / 771 × 3151 |
| 14 | 557 / 556 | 555 / 556 | 117,326 / 117,993 | 1169 × 4868 / 1454 × 5153 |
| 15 | 1012 / 1011 | 1010 / 1011 | 448,270 / 449,631 | 1759 × 7879 / 2157 × 8281 |

Both solvers run normal-strategy F4 with the same pair selection and produce matrices within 0.3 % of
each other in total rows. **The gap is not algorithmic.** It is in how fast each round is executed.

## 3. Where `f4_fp` spends the time

**Phase times** (`F4_DEBUG=1`, `solve`, no run log; instance 0, best of 2; [`f4_debug_phases.json`](f4_debug_phases.json)):

| bits | wall | symbolic preprocessing | matrix build | reduce | update |
|--:|--:|--:|--:|--:|--:|
| 13 | 1.64 s | 0.32 (19 %) | 0.28 (17 %) | 0.80 (49 %) | 0.11 (6 %) |
| 14 | 4.24 s | 0.77 (18 %) | 0.66 (16 %) | 2.27 (53 %) | 0.26 (6 %) |
| 15 | 21.0 s | 3.40 (16 %) | 3.09 (15 %) | 13.0 (62 %) | 0.74 (4 %) |

The reduce phase grows fastest. At b = 15, `f4_fp`'s reduce phase alone (13.0 s) takes longer than
msolve's whole run (7.1 s).

**Instruction profile** (callgrind, b = 13, instance 0, `gb` mode, so it includes the 8 % run-log
walk). Total 9.73 × 10⁹ instructions:

| share | function |
|--:|:--|
| 13.7 % | `Packed::symbolic::Interned::id` (monomial interning hash) |
| 11.8 % | `Packed::symbolic` |
| 11.5 % + 5.5 % | `reduce_pairs_fl` and its row closure (sparse reduction of pair rows) |
| 8.6 % | `memset` (zeroing dense buffers) |
| 8.0 % | `staircase_at_most::walk` (run-log instrumentation only) |
| 5.6 % | `fused_avx2::<16>` (the dense mod-p kernel) |
| ~9 % | `malloc` / `free` / `malloc_consolidate` |

**Cache simulation** (cachegrind `--cache-sim=yes`, same instance; `f4_fp` in `solve` mode, no run
log; msolve `-g 2`):

| | f4_fp | msolve | ratio |
|:--|--:|--:|--:|
| instructions | 8.93 × 10⁹ | 8.24 × 10⁹ | 1.08 |
| data references | 3.78 × 10⁹ | 3.54 × 10⁹ | 1.07 |
| data writes | 1.59 × 10⁹ | 1.00 × 10⁹ | 1.59 |
| L1 data misses | 209 × 10⁶ (5.5 %) | 71 × 10⁶ (2.0 %) | **2.95** |
| L1 data write misses | 35.7 × 10⁶ | 5.1 × 10⁶ | **7.0** |
| last-level data misses | 2.4 × 10⁶ | 0.2 × 10⁶ | both negligible (this host's L3 holds the working set) |

## Conclusion

`f4_fp` and msolve compute the same F4 trace and execute almost the same number of instructions
(within 8 %). Yet `f4_fp` takes 1.8–2.9× the time, and the gap widens with matrix width. The cost
sits in memory traffic, not arithmetic:

- 3× the L1 data misses and 7× the write misses;
- 59 % more stores;
- the sparse pair reduction and buffer zeroing in the reduce phase, which grows from 49 % to 62 % of
  wall time;
- allocation churn;
- monomial interning in symbolic preprocessing.

The dense mod-p kernel itself is only about 6 % of instructions.

**Where to look first:**
1. Avoid re-zeroing dense buffers each step (the `memset` share).
2. Keep pair rows in a contiguous, reused arena instead of per-row `Vec` allocations (`malloc`, `free`
   and `Vec::from_iter` shares).
3. Make the monomial-interning hash cache-friendlier, for example a flat open-addressing table keyed
   on the packed `u128`, or msolve-style hashing by exponent divisor masks.

These are hypotheses ranked by the profile; none has been implemented or measured here. The open
`f4_fp` speed lane in `docs/ACTIVE.md` ("f4_fp: close cool-median ≥5×@4t") is the place to act on them.

## Reproduce

```
cargo build --release --example f4_profile_semaev
cd research/unconditional_ic_fp_20261129/f4_vs_msolve
python3 profile_ab.py profile.json profile_out.json && python3 analyze_profile.py profile_out.json
./run_chain.sh   # callgrind stage (also re-runs ../split A5 stages)
./run_after.sh   # F4_DEBUG phases and cachegrind
```

Tools: msolve 0.6.5 (libneogb, Ubuntu package), Singular 4.x, valgrind 3.22, `f4_fp` at the commit of
this note.
