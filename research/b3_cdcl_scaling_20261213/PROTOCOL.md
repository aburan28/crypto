# B3 — CDCL scaling on the direct double-and-add CNF of prime-field ECDLP

Lead: `IDEA-20261109-fec899` (B3 of `mythos-run-rho/LEADS.md`, 2026-12-12 ledger):
"Does solver time scale like `2^{s b}` with s ≈ 1 against the `2^{b/2}` generic cost?
Cheap at small b, decides whether CDCL stays an engineering baseline or becomes a
science arm." Conductor T-678. Program context: the barrier map
(`research/notes/ecdlp-general/RESEARCH_PRIME_FIELD_BARRIER_MAP_20261104.md`) already
records "CDCL(T)/SAT at m = 3 as a scientific arm: bounded by k-SUM; keep only as an
engineering baseline" — that is the arity-3 relation decomposition question; this
experiment is the different, more direct one: the scalar multiplication problem itself
encoded as one CNF.

## 1. Hypothesis

H(B3): CDCL on the direct encoding scales like `2^{s·b}` with s ≈ 1 (the search space
over the b scalar bits dominates; the curve equations give weak Boolean propagation).
Falsifier: fitted s ≤ 0.45 (the encoding carries enough algebraic structure to beat the
generic `2^{b/2}` cost).

## 2. Encoding

- Curve: `y² = x³ − 3x + b_c (mod p)`, `p = 65537 = 2^16 + 1` (Fermat prime:
  `2^16 ≡ −1 (mod p)`, so modular reduction of a product is `lo − hi` plus one
  conditional correction — cheap to bit-blast). `a = −3` matches the Jacobian doubling
  formulas used below.
- Base point P of prime order N with `N > 2^16` (search `b_c` until the curve order is
  prime and ≥ 65536), so every `k ∈ [0, 2^b)` with `b ≤ 16` is the unique solution of
  `[k]P = Q` — no multi-solution bias.
- Chain: MSB-first double-and-add from the point at O, in Jacobian coordinates
  (`Z = 0` represents O; O-ness is read off the Z bits by an OR gate, so no separate
  flag variable): `R ← 2R`, then `R ← R + P` iff bit `k_i` (the addition carries an
  O-mux so `O + P = P`; the exceptional case `R = −P` lands on `Z = 0`, which is
  correct). Final constraint: `X_b = x_Q·Z_b²`, `Y_b = y_Q·Z_b³` (projective equality,
  inversion-free) and `Z_b ≠ 0`.
- Bit-blasting: Tseitin. Modular multiply = partial products + ripple accumulation +
  the `lo − hi` reduction above; modular add/sub = ripple add + one conditional
  correction.
- Sizes: scalar bit count `b ∈ {8, 10, 12, 14, 16}`, 3 independent instances per b
  (random `b_c`, P, `k < 2^b`, `Q = [k]P`). CNF size grows ≈ linearly in b (≈ 17
  full bit-blasted multiplies per step); expect ≈ 10^5–10^6 clauses at b = 16.

## 3. Solvers and metric

- Solvers: cadical 2.1.3 (primary), CryptoMiniSat 5.11.21 (A/A arm). Single thread
  each (`--threads 1` / `-T 1`), one core, inside the `exp compute` slice on the
  non-reserved CPU pool.
- Primary metric: **conflict count** at solve (exponent-cleaner than wall time, which
  also carries CNF size). Secondary: wall time. Timeout: 300 s per instance; a
  timeout is recorded as censored with the conflict lower bound reached.
- Correctness control: every solved k is re-checked in Python (`[k]P = Q`); an
  instance whose solver output fails the check is recorded as an error, never counted.

## 4. Preregistered prediction and decision rule

- Statistic: least-squares fit of `log2(conflicts)` vs `b` over solved instances
  (≥ 4 b values, all 3 seeds; censored instances excluded from the fit and reported
  as lower bounds).
- Decision rule (frozen before the runs): fitted `s` with its standard error —
  - `s < 0.45`: CDCL is a science-arm candidate (beats the generic `2^{b/2}`);
  - `s > 0.55`: CDCL stays an engineering baseline;
  - `0.45 ≤ s ≤ 0.55`: inconclusive at these sizes.
- Expected outcome (hypothesis, not a conclusion): s ≈ 1 → engineering baseline.
- Controls: (a) correctness check above; (b) A/A arm — the same instances against
  CryptoMiniSat, reporting per-solver fits (solver-family variance); (c) positive
  control — the b = 8 cells must solve in well under the timeout, and a "hint"
  instance (true k unit-clamped) must solve instantly at every b (detects encoding or
  solver breakage).

## 5. Falsification and failure modes

- Falsified if the fit gives s ≤ 0.45 with a tight CI.
- Inconclusive if fewer than 4 b values yield solved instances (then only lower
  bounds on s can be reported at the censored sizes).
- Known failure modes: CNF generation bugs (caught by the hint control and the
  correctness check); solver variance across families (the A/A arm); memory caps at
  b = 16 (recorded, instance dropped rather than killed silently).

## 6. Classification and cost

runnable_local. Single core per solve; CNF generation is Python, seconds-to-minutes
per cell; whole panel ≪ 1 hour of wall time, < 4 GB peak. Artifacts:
`research/b3_cdcl_scaling_20261213/` (this protocol, `gen_cnf.py`, `run.py`,
`RESULT.md`, raw run status files). Results labelled `[pcc:unverified]`.