# Split vs full Semaev decomposition systems: frozen protocol (2026-11-29)

Question: on identical decomposition instances over F_p, does the auxiliary-variable
split (S_3 chain; for m = 4 also the balanced S_3 tree) solve faster than the single
summation polynomial S_{m+1}, and how does each scale with log p?

- Factor base: x(P) in mu_k (roots of x^k - 1), k = round(2^{b/m}), p = 1 + k t prime of b bits.
- Instances: `split_ab.instance(b, m, i)`, seeded by sha256("split-ab/v1|b|m|i"); prime-order,
  non-anomalous curve; target x_R a random abscissa of a rational point. Ladder and counts: `ladder.json`.
- Arms: FULL (S_{m+1} built by Singular resultants mod p, untimed precomputation, recorded as
  build_s), CHAIN, TREE (m = 4). Same solver for all: msolve 1 thread, `-P 1`, polynomials
  expanded mod p (msolve misparses parentheses; see split_ab.expand).
- Order: arms alternate per instance (even i forward, odd i reversed); the first arm is
  re-run at the end of each instance (A/A).
- Correctness gate per instance: all arms that finish report the same solution count, equal
  to the brute-force count over mu_k^3 for m = 3, b <= 17. A failed gate voids the instance.
- Outcome: per-arm wall time (median over instances per rung), status, solution count,
  max F4 matrix size. Reported as development measurements on the shared 4-vCPU container,
  [pcc:unverified]; no comparison with rho, no speed claim, no leaderboard row. A conclusion
  "split faster" requires the paired ratio to hold on >= 3 of 4 instances on each of the top
  three finished rungs and to exceed the A/A spread.
- Kill: per-call timeout 180 s (recorded as timeout, not dropped).

## Amendment 1 (2026-11-29, written after the first 14 m=3 instances, before any mechanism data)

Observation that motivated it: at m = 3, b = 11..14, CHAIN is 1.7-3.7x slower than FULL and its
largest F4 matrix is 4-8x larger. Hypothesis H1: the factor-base equations X_i^k = 1 (degree k)
dominate when k >> 2^{m-1} (the per-variable Semaev degree), so splitting only adds variables.
Mechanism check (exploratory, labelled as such): same instance generator and seeds, but k fixed
below or near the Semaev degree, k in {3, 4, 6, 8, 12} at b = 16 (m = 3) and k in {3, 4, 6, 8} at
b = 16 (m = 4), 4 instances each, same arms, order, A/A and gate. Prediction under H1: the
CHAIN/FULL ratio decreases as k falls and reaches <= 1 for k <= 2^{m-1} (4 for m = 3, 8 for m = 4).
H1 is refuted if the ratio stays > 1 with no downward trend in k. Config: `mechanism.json`;
driver flag: instance k override (`k_override`), otherwise unchanged code.

## Amendment 2 (2026-11-30, owner instruction: use the in-house Rust F4, not msolve)

The msolve ladder was stopped at m = 3, b = 15 (instances i = 0, 1). Its 18 instances stay in
`ladder_out.json` / `ladder.log`, marked superseded and not used for the decision rule.

Solver for every arm from here on: `crypto_lib::cryptanalysis::f4_fp::solve` (degree-bounded F4 over F_p
plus substitution), driven by `examples/split_semaev_f4.rs` through `split_ab_f4.py`, with
`RAYON_NUM_THREADS=1`, grevlex, degree bound D = max_degree_mult * k + max_degree_add, and the per-call
deadline `deadline_s`. Instances, seeds, arms, arm order and the A/A repeat are unchanged.

`f4_fp.solve` returns F_p-rational solutions. The gate is therefore on X-projections:
proj(CHAIN) = proj(TREE) = {X in proj(FULL) : the S_3 chain has an F_p partial-sum witness}. The
right-hand side is checked independently in Python (`chain_witness`). The timed quantity is the
binary's in-process `wall_s` around `solve`; process start and JSON parsing are excluded and recorded
separately (`process_wall_s`). An arm that ends `undetermined` (degree bound hit) or `timeout` counts as
not finished. The decision rule and Amendment 1 (k-sweep) are unchanged and run on this solver.
Configs: `ladder_f4.json`, `mechanism_f4.json`.

## Amendment 3 (2026-11-30, stop rule; no outcome data used beyond completion status)

At m = 3, b = 18 (instance 0) both arms ended unfinished (FULL timeout x2, CHAIN timeout), so the rung
gives no paired comparison; b = 17 already had CHAIN unfinished on 4/4. The remaining m = 3 rungs
(b = 18 instances 1-3, b = 19, b = 20) are dropped. The decision rule already uses only rungs where
both arms finished, so it is unaffected. The m = 3 rows are kept in `ladder_f4_m3_out.json` / `.log`.
The run restarts with m = 4 (`ladder_f4_m4.json`, same ladder rungs, seeds and settings), then
Amendment 1's k-sweep (`mechanism_f4.json`).

## Amendment 4 (2026-11-30, same stop rule as Amendment 3)

At m = 4, b = 18 (instance 0) FULL, CHAIN and TREE all ended unfinished at 180 s, so the rung gives no
comparison. The remaining m = 4 rungs (b = 18 instances 1-3, b = 20, 22, 24) are dropped. The m = 4 rows
are kept in `ladder_f4_m4_final_out.json` / `.log`. The k-sweep (`mechanism_f4.json`) runs next, unchanged.

## Amendment 5 (2026-11-30, written before any data it governs)

Purpose: give the m = 4 decision rule three compared rungs. Only b = 12 and 14 had FULL and the split
arms both finished at the 180 s deadline.

- Runs A5a (`a5_rungs.json`): m = 4, b in {12, 13, 14, 15}, 4 instances, 180 s deadline, otherwise
  unchanged (seeds, arms, order, A/A, gate, D = 2k + 16, one thread). b = 13 gives k = 10, b = 15 gives
  k = 13. Rungs b = 12 and 14 reuse the frozen seeds, so they replay the original instances; their
  times serve as a replay check against `ladder_f4_m4_final_out.json`.
- Run A5b (`a5_long16.json`): m = 4, b = 16, 4 instances, deadline 900 s for every arm.
- Solver: unchanged source. No commit touches `src/cryptanalysis/f4_fp*`, `groebner_f4.rs`, `fx_hash.rs`,
  `Cargo.toml` or `Cargo.lock` between the original ladder and now; the example changed only by rustfmt.
  Binary sha256: 7c9cd693e014c7f5e7b5186b34c45772c997a211ba1730589b4a518245ef15bb.
- Decision rule: unchanged, applied to the A5a/A5b rows. Top three rungs where every arm finished on
  4/4 instances, split faster (or slower) on >= 3/4 per rung, median ratio beyond the A/A spread.
  A5b counts only if FULL finishes within 900 s on 4/4.
- Replay criterion: an A5a b = 12/14 instance replays if its solution projection is equal and every
  arm's wall time is within max(25 %, 3 x A/A spread) of the original.

Amendment 5 execution note (2026-11-30): the first A5a attempt overlapped a `cargo build` of the
profiling example, which recompiled the library on all cores. Its rows are retained as
`a5_rungs_CONTAMINATED_out.json` / `.log` and are excluded. A5a is re-run from scratch, unchanged,
once no build or other heavy process is running (checked with `pgrep cargo rustc` before launch).

Amendment 5 execution note 2 (2026-11-30): the first A5b attempt ended when the kernel OOM-killed
FULL at m = 4, b = 16, instance 0 (13.9 GB resident of 16 GB; dmesg) before the 900 s deadline, and
the driver crashed on the empty report. The driver now records a run with no report as unfinished
(`memory_limit` or `rcN`) and caps each solver process at SPLIT_AB_MEM_GIB = 12 GiB of address space
(RLIMIT_AS), so a run that outgrows memory fails cleanly. This changes no timing of finished runs; an
arm that hits the cap counts as not finished, like a timeout. A5b is re-run from scratch with the cap,
after the f4-vs-msolve follow-up (no overlap).
