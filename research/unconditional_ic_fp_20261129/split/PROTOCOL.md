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
