# Elliptic-net L[1/2] ECDLP: kernel re-run and a second ranked idea list

Date: 2026-12-17. Conductor task T-14011, PR #8545. Line: Kaiyi Zhang,
*Elliptic Curve Discrete Logarithms in L[1/2] Time*, Hexagon `2612.02490v1`.

This directory holds a re-run of the three native kernels that were already
on `main`, a second ranked idea list (`IDEAS.md`), and the Rust checks behind
it. Every result is `[pcc:unverified]`. Nothing here implements Sections 5 to
10 or Appendix A of the preprint, so nothing here bears on the `L[1/2]` bound,
on any crossover, or on any curve in use. No `PCC-*` claim is minted.

## The re-run (`transcript-kernels.txt`)

One host (Apple M4 Pro, arm64, shared, no isolation), one toolchain (rustc
1.93.1), `origin/main` at `8fe58978ce`. Wall times are practicality notes.

| Kernel | PR | Command | Tests now | What the PR recorded |
|---|---|---|---|---|
| `src/cryptanalysis/elliptic_net_lhalf.rs` | #8444, #8507 | `rustc --edition 2021 --test`, then the binary | 17 passed, 0 failed, 2 ignored, in 10.92 s | 17 passed, 0 failed, 2 ignored, in 17.9 s |
| `research/elliptic_net_lhalf_gaussian_20261216` | #8518 | `cargo test` | 11 unit (0.46 s) and 7 integration (7.76 s) passed, 1 ignored | 11 unit and 7 integration tests |
| the same, opt-in | #8518 | `--test kernel -- --ignored`, `--test diagnose -- --ignored` | ledger: `u, v, J, p0 = 22, 79, 40, 3595` (Zhang) and `22, 83, 40, 3775` (Kiltz), depth 10, 480 cosets, 3060 closest-point candidates, 45 120 doubling steps, 180 480 exponentials, 660 phases, value `0.8909807641665097 + 0.6451312167877217 i`, residual `9.020e-10`; diagnose: 4 passed in 19.35 s | the same digits |
| `research/lhalf_common_weight_truncation_20261217` | #8519 | `cargo test`, then `-- --ignored` | 11 unit (0.62 s) and 3 integration (0.30 s) passed, 2 ignored; the two ignored ones pass in 3.47 s | 11 unit and 3 integration tests |

The ledger of the Gaussian kernel prints the same digits as its README. The
counts it records are the same; only wall times differ. The two crates
recorded runs on rustc 1.99.1 and build unchanged on 1.93.1.

## The checks (`transcript.txt`)

```sh
cd research/elliptic_net_lhalf_ideas2_20261217
cargo test                                              # 7 passed, 1 ignored
cargo test --test checks ledger -- --ignored --nocapture
```

The crate has two path dependencies, the two research crates above, and
includes the exact Sections 3 and 4 port by path. No external crate, no
Python. Exact statements are checked in exact arithmetic (128-bit rationals
through the sibling crate); `f64` appears only in check 5, and in logarithms.

| # | Check | Statement | Oracle |
|---|---|---|---|
| 1 | `redundant_digits_are_a_partition_of_unity_across_levels` | Section 6.3: with redundant digits and common weights, the total weight of the representations of a target is exactly 1 | direct enumeration of every digit tuple, no induction; `(A, h) = (2, 1)` to 6 levels, `(2, 2)` to 3, `(4, 1)` to 4 |
| 2 | `the_top_ball_keeps_every_representation_and_bounds_every_tuple` | Section 6.3: the bound on the top variable, and the bound on every tuple of the common ball | enumeration of up to 506 388 267 tuples per case, ten cases |
| 3 | `characteristic_three_cleared_weights_total_three` | Example 6.2 and the example of Section 7: `(a_0, a_2, a_66)` is `(1, 0, 0)` at label 0 and `(0, 1, 48)` elsewhere; cleared by 3, every label totals 3 | enumeration of `Z^4` up to squared norm 66 |
| 4 | `least_degree_weights_are_integral_on_the_small_ladder` | the denominators of the exact least-degree weights on eleven `(A, h)` | an independent enumeration of Lemma 6.1 for `A <= 8` |
| 5 | `weighted_sums_recover_the_witness_with_fewer_gate_evaluations` | Section 4.2: on an isolating sphere, `S_t / S_0` gives the digits of the witness | the port's own `extract_witness` and `sphere_sum` on the same 7920 cells; the planted logarithm |
| 6 | `the_subsum_bound_grows_like_the_radix` | the worst case `a (2 floor(sqrt J_*) + 1)` of (4.1) against `a` | the port's parameter function |
| 7 | `the_least_excess_never_falls_below_the_denominator_bound` | Appendix A: the least excess over the minimum of four Poisson cosets, and the mass a start at `2^{J'}` would omit | the kernel's exact minimum; tails summed in logarithms on boxes of radius 6 and 12 |

What they found, with the idea of `IDEAS.md` each one serves:

- **Common weights (J1).** Every least-degree weight is a signed unit for
  `h = 1` at `A = 2, 4, 6, 8, 10, 12, 14, 16` and for `h = 2` at `A = 2, 4`.
  At `(A, h) = (6, 2)` they are not: `H_min = 40`, `D_w = 4`, denominators all
  powers of two. The preprint's weights at `(2, 2)` have `D_w = 3`.
- **Digit recovery (J3).** 16 instances over `F_47`, `F_53`, `F_59`, `F_61`;
  364 nonzero spheres, all isolating; the digits agree on all; gate evaluations
  2038 by subsums against 1074 by weighted sums, 5.60 against 2.95 per hit.
- **Section 6.3 (J4).** Both arithmetic claims hold on every target tried.
- **Start level (J2).** `[SCRATCH-UNCERTIFIED]` On the four cosets the least
  excess is `2^19.95` to `2^67.95` times `1/R`; `J'` is 22, 40, 56, 72 against
  `J` = 60, 76, 92, 112, and `p0'` is 5339, 12125, 20821, 32052 against
  `p0` = 12825, 21809, 33097, 48692 (Zhang's scheme).

Unit of check 5: one evaluation of the gate `Omega`. The cost of a weighted
sum inside the lattice routine is not measured.

## What this is not

- The start-level numbers are an `f64` diagnostic on four test cosets in rank
  2, not on the recursion path, at `s = 1` only. The routine was not run with
  `J'` in place of `J`. The shell argument that would justify it is
  `[DERIVED-UNCERTIFIED]`.
- Weights at the lemma's own degree `H_d` were computed for three small
  instances only; the other eight systems were too large for this check.
- Whether integer weights exist for every `(A, h)` is open.
- The scripts of PR #8529 (I1, I2) were not run; they are frozen evidence.
- `cargo clippy` is clean for this crate's own files. The included port module
  carries the warnings it already has on `main`; they are outside this change.

## Files

| File | What |
|---|---|
| `IDEAS.md` | the second ranked idea list, J1 to J7, and two directions considered and not recommended |
| `transcript-kernels.txt` | the re-run of the three kernels |
| `transcript.txt` | `cargo test` and the ledger of this crate |
| `src/digits.rs` | Section 6.3 in exact rationals |
| `src/weights.rs` | the denominators of the sibling crate's exact weights |
| `src/witness.rs` | subsums and weighted sums over the port's gate |
| `src/gap.rs` | the least excess and the logarithmic tails |
| `tests/checks.rs` | the seven checks and the ledger |
| `layers.svg`, `report.pdf` | the map of the preprint's stages with what has been run |

Sources checked (KB): unavailable in this runtime; the list of what was read
instead is at the end of `IDEAS.md`.
