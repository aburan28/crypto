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
