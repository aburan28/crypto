# L4 leads (a)(b)(c) of fp_ic_p25: notes, 2026-11-30

Development checks on a shared host (4 vCPU, load average 9-11 from the other lanes, 15 GiB shared). Every number `[pcc:unverified]`. No git state touched; cargo targets in /tmp/L4. Figures: `fig_f4_degree_vs_N.{svg,png}` (a), `fig_flint_vs_baseline.{svg,png}` (b); script `make_figure.py`.

## (a) F4 solving degree at N = 16: still INCONCLUSIVE (both cells killed by the 5 GiB watchdog)

**Run.** `a_f4_n16/run_a.sh` (every command is in it and in `raw/*.meta.json`). Binary rebuilt from the current tree (`cargo build --release --example pkm_tower_pilot -j2`, CARGO_TARGET_DIR=/tmp/L4/target, 42 min under load; the X2 binary `3fd954f3...` is not on disk), SHA-256 prefix `59add23cc1da5905` (`pilot_binary.sha256`). Same flags and seeds as the X2 cells, plus `--trace` (per-step matrix sizes; does not alter the algorithm), `RAYON_NUM_THREADS=1`, `--budget 10800`. `watchdog.py` polls the process-tree RSS every 0.5 s and SIGKILLs at 5 GiB. Order: Kummer then isogeny, never concurrent, t = 2, 3, 4.

**Controls.** The rebuilt binary reproduces X2 exactly at N = 8 and 12: Kummer N=8 D=6, 1523 cols (X2 same), N=12 D=7, 16461 cols, 86,892,972,849 mult-adds (identical to X2); isogeny N=12 D=7, 16113 cols, 90,490,641,034 mult-adds (identical).

| cell | N | D (solving_degree_max) | max cols | max nnz | steps | wall (s) | peak RSS polled | status |
|---|---|---|---|---|---|---|---|---|
| kummer | 8 | 6 | 1523 | 210,573 | 27 | 0.13 | 0.0 GiB | completed |
| isogeny | 8 | 6 | 1550 | 255,836 | 27 | ~0.5 | 0.0 GiB | completed |
| kummer | 12 | 7 | 16461 | 29.9 M | 36 | 34.5 | 0.21 GiB | completed |
| isogeny | 12 | 7 | 16113 | 33.0 M | 41 | 41.0 | 0.21 GiB | completed |
| kummer | 16 | KILLED | 76837 (step 48) | 228.5 M | 48 finished | 1742 | 5.00 GiB | watchdog SIGKILL in step 49 |
| isogeny | 16 | KILLED | 76400 (step 53) | 229.0 M | 53 finished | 1874 | 5.01 GiB | watchdog SIGKILL in step 54 |

Per-degree matrix sizes (steps, max cols, max S-rows, max reducers, max nnz), from `parse_trace.out` / `steps.json`:
- Kummer N=16: deg4 (2, 24, 3, 3, 79); deg5 (5, 265, 21, 41, 2022); deg6 (4, 1354, 89, 278, 28040); deg7 (37 steps, 76837, 6524, 19494, 228,510,086).
- Isogeny N=16: deg4 (2, 24, 3, 4, 112); deg5 (8, 324, 13, 22, 2913); deg6 (9, 1735, 80, 443, 60628); deg7 (34 steps, 76400, 3452, 20588, 229,029,321).
- For comparison N=12 spends 2 steps in degree 7 and 1 in degree 8 (Kummer deg7 max cols 16461, deg8 10555); N=16 has not left degree 7 after 34-37 steps.

**Max degree reached:** 7 for both towers (steps of degree 7 finished; no degree-8 step started). The pilot's convention (`degree_reached` = D+1) gives only D >= 6 at N = 16 for both, a trivial bound; it equals the N=8 value. No statement "isogeny D at N=16 is below/equal/above Kummer's" is possible. Abort reason: watchdog at 5 GiB RSS (Kummer polled peak 5,246,984 KiB; isogeny 5,249,580 KiB); X2's unconstrained Kummer attempt peaked at 6.99 GiB, isogeny exceeded 11.8 GiB, so a decision needs >= ~12 GiB for the isogeny cell, i.e. a dedicated host (isolab-eks) not this one.
Observation (not a conclusion): the two towers' degree-7 matrices at the kill point are within 1 percent in columns (76837 vs 76400) and nnz (228.5 M vs 229.0 M).

**Fit extension to the next smaller N.** The next smaller grid point, N = 4 (t = 1), yields `rows: 0` in the pilot for both kinds (no cell is generated for m=4, t=1; `raw/*-m4-t1.stderr`), so the fit remains on N = 8, 12 (D = 6, 7; slope +1 per +4 in N for both towers, two points, no fit claimed) plus the N=16 lower bound D >= 6. Seeds for t=1 were SHA-256("fp_ic_p25:X2:0:<kind>-m4-t1")[:8].

**Open threads.** Run N=16 on a >=16 GiB isolated worker with the same flags/seeds (expect ~2 h and 8-12+ GiB Kummer, >12 GiB isogeny); use `--trace` so a kill still leaves per-step sizes; consider `--max-nnz` to make the stop clean (oversize row) instead of a SIGKILL.
**Errors.** First `-j2` build took 42 min (contention); the t=1 cells are empty (not an error of the run). No mid-run failure otherwise.

## (b) FLINT arm of the root-finder inner step: done, equality verified

**Install.** `pip install python-flint` worked (FLINT 3.6.0 bundled, per the earlier lead). Arm: `flint.nmod_poly(coeffs, p).roots()`, wall around that call only.
**Method.** `b_flint/run.py` (adapted from the earlier lead), `b_flint/harness/` (copy of the earlier cell harness: X6 `field.rs`/`poly.rs` unchanged, plus `REPS` env, sorted roots printed for rep 0, `same_as_rep0`), built with CARGO_TARGET_DIR=/tmp/L4/target_b. Pinned inputs: `x6_rootfinder/seeds.json`, same splitmix64 construction (d-2 planted roots + one irreducible quadratic; neg = d/2 irreducible quadratics). 10 reps per polynomial per arm, 5 polynomials per (p,d) => 50 calls/arm/cell; arms alternate order by cell parity. Raw: `b_flint/rows.jsonl` (960 rows, includes full root lists for the baseline rep 0), `run.log`; analysis `analyze.py`, `analyze.out`, `table.csv`.
**Identical outputs:** 48/48 cells have the baseline's root set (full list, sha16) equal to FLINT's on every rep, equal to the planted set (positive control 400/400 per arm) and empty on the 80/80 negative-control calls per arm; baseline reps identical to each other (A/A on roots, muls, invs) and FLINT reps identical. (This is a direct set comparison, which the earlier lead lacked.)

Per-call wall, polys 0-4 pooled (s) under load 9-11 (so noisy):
| p | d | baseline median (p10-p90) | FLINT median (p10-p90, max) | FLINT/baseline |
|---|---|---|---|---|
| 2^31-1 | 32 | 0.0178 (0.0135-0.0267) | 0.00067 (0.00061-0.00087, 0.0049) | 0.038 |
| 2^31-1 | 64 | 0.0507 (0.0446-0.0663) | 0.00201 (0.00182-0.00298, 0.0040) | 0.040 |
| 2^31-1 | 128 | 0.194 (0.143-0.252) | 0.00701 (0.00586-0.0122, 0.0126) | 0.036 |
| 2^31-1 | 256 | 0.767 (0.601-0.909) | 0.0364 (0.0258-0.0470, 0.0654) | 0.047 |
| 2^61-1 | 32 | 0.111 (0.081-0.140) | 0.00124 (0.00092-0.00163, 0.0056) | 0.011 |
| 2^61-1 | 64 | 0.354 (0.290-0.399) | 0.00655 (0.00384-0.0106, 0.0136) | 0.019 |
| 2^61-1 | 128 | 1.267 (1.097-1.553) | 0.0199 (0.0145-0.0306, 0.0371) | 0.016 |
| 2^61-1 | 256 | 5.519 (4.087-6.166) | 0.0614 (0.0547-0.0929, 0.107) | 0.011 |
Decision wording: "FLINT/baseline wall ratio = 0.047 at d = 256 for p = 2^31-1 (FLINT ~21x faster) and 0.011 at d = 256 for p = 2^61-1 (~90x faster)", constant factor only, wall only, medians with p10-p90 above. FLINT per-call spread at d=256 is wide (CV 0.22-0.25) because of host load; ratios agree with the earlier lead (0.036 / 0.013) within that noise (the p=2^31-1 ratio differs, 0.047 vs 0.036, plausibly load on short FLINT calls).
**Open threads.** Rerun on an isolated worker for a clean distribution; FLINT has no op counter, so no counted-unit (GAE) comparison; wiring FLINT into the Rust root-finder (FFI) is not done.
**Errors.** None; the first cell's FLINT first-call outlier (4.9 ms vs 0.7 ms median at p=2^31-1, d=32) is retained in the max column.

## (c) Prime31 graph crate closure: build fails for four independent reasons; fix patch builds and reproduces the evidence hash

**Why the build fails (checked in a copy, /tmp/L4/c/repo, `c_pins/build_logs/build_c1..c5.log`):** `cargo build --locked --release --bin prime31-graph-mitm-fast` in `research/prime31_graph_ecdlp_20261123/native`:
1. `f4-source/build.rs` pin assertions: sha256 of five whole files changed: `glv_invariant_base.rs` (32c38ce6 -> 7d68d79c), `prime_fast.rs` (0aaac6ea -> 6a9dc015), `ic_boundary.rs` (7a7ff906 -> 36feaa1a), `semaev_prime_poly.rs` (e77ebb15 -> ee4e1f9c); the earlier lead listed two of the four. First panic: "production source changed: src/cryptanalysis/glv_invariant_base.rs".
2. New F4 child module `src/cryptanalysis/f4_fp/canonical_row.rs` (declared by `reuse.rs`) is not copied by `f4_layout` => `couldn't read .../f4_fp/canonical_row.rs`.
3. `f4_fp.rs` now uses `super::fp_gemm` and the `libc` crate: neither the closure's `cryptanalysis.rs` nor its Cargo.toml has them (9 errors).
4. In the checked-out tree, `research/prime31_four_summand_20261122/native/lib.rs` lacks `mod split_selector;` and `extractor.rs` lacks the 7th argument `None,` of `extract_internal` (3 errors). Both are present on origin/main.

**Review of the pins (`c_pins/diff_ranges.py`, `diff_ranges.out`, `range_diff_*.diff`).** Pinned blobs were taken from a blobless bare clone at /tmp/L4/hist.git (the local clone is now shallow): glv@d4f4dc3799, prime_fast@1c6a3bfe94, ic_boundary@0172387735, semaev@bb3f756f6e. Extracted ranges, pinned vs current:
- semaev (1 range) and prime_fast (3 ranges): byte-identical.
- ic_boundary: 4 of 6 ranges identical; ranges 1 and 4 differ by whitespace/rustfmt and comment re-indent plus a `#[cfg(test)]` helper `iter` rewritten from `filter_map`+`then` to `filter`+`map` (test-only, same result); no code-path change.
- glv_invariant_base: range 0 identical; **range 1 (root finder, 5688 -> 11688 bytes) is a semantic rewrite** (field-operation observer, `RootOutput`, per-bit deadline checks; counts muls via events), as the earlier lead found. Not a formatting change, so a pin bump is justified only with evidence that the graph binary does not depend on it: `mitm_four_fast.rs` has 0 references to the root finder, and the rebuilt binary reproduces the evidence output (below).

**Fix, `c_pins/closure_fix.patch`** (applies with `git apply -p1` at repo root; `git apply --check` passes): (i) re-pin the four hashes (justified above); (ii) add `canonical_row.rs` to `f4_layout`'s copy list and the inventory in `build.rs`; (iii) `libc = "0.2"` in `f4-source/Cargo.toml` and `pub(crate) mod fp_gemm` in `f4-source/src/cryptanalysis.rs` (path-bound to the real file), plus the one-line `libc` entry in `native/Cargo.lock` of the graph crate; (iv) `mod split_selector;` in `lib.rs` and the `None,` argument in `extractor.rs`. Note: origin/main commit 055fe322fd (2026-11-29, "admit RR5 B677 Git-only discriminator") already contains an equivalent fix (same four re-pins, canonical_row, fp_gemm copied by build.rs rather than path-bound, libc, split_selector, `None`); this branch (PR #5859 base) predates it, so merging main supersedes the patch. The review here adds the range-level evidence that main's commit message does not record for glv range 1. Not done: the `whole_files` inventory of canonical_row/fp_gemm in my variant.

**Rebuild and output hash.** From the patched copy: `cargo build --release --bin prime31-graph-mitm-fast -j1` (Finished, 1m09s; `Cargo.lock` gained only `libc`), binary SHA-256 `a6aa812d...` (`c_pins/binary.sha256`; differs from the evidence binary 45d93e5d because `mitm_four_fast.rs` itself changed since the evidence, 736a77fa vs ed678d06 in BUILD_SHA256SUMS, and the toolchain). Running `prime31-graph-mitm-fast 40 12345678 {1,2,4}` and applying the bench_e2e.sh jq normalisation (`reproduce.out`, raw outputs `raw_out_t*.json`): hash `a3f1e8a9589e420dd5a4a0fa1af5c626ae701be8dd02868687fd3b5cba0743f8`, recovered scalar 987654321, for all three thread counts: **identical to the evidence hash in `evidence/graph-15x-e2e-20261128/EXACTNESS.txt`**. Only output equality is claimed, not binary identity or timing.
**Open threads.** Decide whether to merge main instead of the patch; rebuild with `--locked` after main's Cargo.lock; the frozen-binary claim of byte-identical build is not restorable (source changed); an independent review of glv range 1 beyond "unused by this binary" (the F4/PKM users of the root finder are outside this binary).
**Errors.** `--offline` build failed (no vendored crates; used the proxy); the first `-j1` attempts failed as described in 1-4 (retained in build_logs).
