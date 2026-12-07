# Protocol: special-j solving degree at matched group order (frozen 2026-12-01)

**Card:** `backlog/XP-20261130-special-j-solving-degree`. **Status:** frozen; not yet run
under this protocol (the 2026-12-01 first pass in the parent directory was exploratory).
**Owner of the run:** a session with a built `crypto` checkout; no special hardware.

## 1. Hypothesis

At fixed group order `N`, the prime-field Semaev decomposition system of a curve with
`j = 0` or `j = 1728` has a lower **first-fall degree** (deficit profile) than a generic-j
curve of the same `N`, and a lower counted F4 cost at equal degree. The secondary
hypothesis, from the 2026-12-01 first pass, is that it does not: the degree is
membership-bound and the counted cost does not favour `j = 0`.

## 2. Frozen inputs

- Primes: `p = 1009`, `10007`, `100003` (the last only for the `m = 2`, `B = 6` cells).
- Curve classes at each `p`:
  - `j = 0`: every nonsingular `y² = x³ + b` with `1 ≤ b ≤ 8` and `b` a cubic residue or
    not, as found (at least four curves).
  - `j = 1728`: every nonsingular `y² = x³ + a x` with `1 ≤ a ≤ 8` (at least four curves).
  - generic matched: for each special curve, **three** distinct `y² = x³ + a x + b` with
    `1 ≤ a, b ≤ 200`, nonsingular, whose `#E` equals it.
- System: `S_{m+1}(x_1..x_m, z) = 0` plus `∏_{j<B}(x_i − j) = 0` per summand;
  `m ∈ {2, 3}`, `B ∈ {6, 8}`, `z ∈ {1, 2, 3}` as in the first pass, plus for every curve
  one planted target `z = x(P_1 + … + P_m)` with `P_i` in the factor base (satisfiable cell).
- Order check (independent): `N` is computed by two counters, `Σ_x` and `Σ_y` (the
  `y`-enumeration counts `1 + χ(x³+ax+b − y²)`), they must agree, `N` must lie in the Hasse
  interval, and `[N]P = O` for 20 random points. A curve failing any check is dropped and
  reported.
- Instrument: `f4_fp` (grevlex, `max_degree = B + 12`, 120 s budget) with
  `field_ops_total()`, `take_run_log()`, and a new deficit-profile function that computes
  `δ_d = dim(I ∩ F_{≤d}) − dim(⟨t·f : f ∈ G, deg(tf) ≤ d⟩)` for `d = 4..B+6` from the reduced
  basis (Gaussian ranks over `F_p`); the first-fall degree `ℓ_fd` is the largest `d` with
  `δ_d > 0`.
- Control: the brute-force solution count over the factor base; `inconsistent` must agree.

## 3. Success and stop conditions

- **Effect found:** `ℓ_fd` or the solving degree is lower for `j = 0` (or `1728`) than for
  **all three** matched generic curves at **two** primes, with the counted F4 cost not higher
  at equal `B`. Then escalate: more primes and a frozen follow-up protocol.
- **Null:** no degree difference on any cell and the cost ordering of the first pass does not
  reverse on the added curves. The lead is then closed for membership-bound sizes; the
  report says so and names the first-fall instrument's scope.
- **Stop:** a cell exceeding 120 s or 16 GB is recorded as a resource limit, not a negative;
  the run continues with the next cell. A failing order check drops the curve only.

## 4. Cost accounting

Compiled dev profile, one thread; the first pass's 96 cells took 43 s wall in total
(96 F4 runs, largest 1.5 s). The frozen protocol multiplies the curve count by about 3.5 and
adds the deficit-profile ranks; estimate 30–90 minutes and under 4 GB, no GPU. `p = 100003`
adds about 6 minutes for the `m = 2, B = 6` cells. All figures are estimates from the first
pass, not measurements.

## 5. What "done" means

`research/special_j_degree_20261130/` gains a second record directory (protocol hash, raw
JSON, command, host) with the per-cell table (`p`, curve, `N`, class, `m`, `B`, `z`, `ℓ_fd`,
`solving_degree`, `solving_degree_max`, `field_ops`, solution count, order-check result), an
independent recomputation of one cell by `f4_fp` from the recorded system, and a report stating
which hypothesis survived. No timing claim.
