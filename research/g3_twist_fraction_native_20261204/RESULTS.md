# Twist-only fraction of prime-order genus-3 curves above p = 47, native chi_18 label: results (2026-12-04)

Standing: every number here is `[pcc:unverified]` — one development host (4 vCPU),
no pcc claim filed. But unlike the reference, this study carries an **independent
replay** (gate G5, a second implementation by a separate agent that never saw
`native/`). Protocol: [`PROTOCOL.md`](PROTOCOL.md), frozen before any data above
p = 47 (`frozen.sha256`, 2026-12-04T01:37Z). Data and analysis hashes:
`data.sha256`. Instrument: the dependency-free Rust crate `native/` (binary
`g3chi18`). Continues `research/g3_affine_twist_20261121` (the "reference",
p ≤ 47), whose criterion, formulas and gates carry over. Cube-root goal item 3
(`docs/ACTIVE.md`); owner-approved native port (#6694 plan, #6729 PR).

Labels: **[lit]** literature, **[der]** derived, **[comp]** computed, **[conj]** conjecture.

## Question

For `H: y² = f(x)`, f monic irreducible septic over `F_p` with `#J(F_p)` prime,
each of the two Frobenius-stable affine-type (2,2,2) codomains `B = J/L` is a
plane-quartic Jacobian over `F_p`, its quadratic twist, or degenerate
(`chi_18 = 0`). The square class `s = kappa_p · chi(f(t)) · chi(S_L)` decides it
(LRZ/Meagher; `kappa_p = chi_p(-1)`). At p ≤ 47 the reference found coverage
(share of curves with ≥ 1 Jacobian codomain) **0.758 [0.727, 0.786]** and
per-codomain Jacobian share **r = 0.516 [0.491, 0.541]**.

**Does coverage persist at larger p?**

## Answer

**Yes — coverage persists.** Over **2,400 prime-order curves** at twelve primes
p = 97 to 509 (four per decade-scale S1≈100, S2≈250, S3≈500; 4,800 affine
codomains), pooled coverage is **0.734 [0.716, 0.751]**, which overlaps the
reference band [0.727, 0.786], and **no scale's interval lies entirely outside
it** (S1 0.724, S2 0.723, S3 0.756). Per the frozen decision rule, the result is
**persists** [comp]. The per-codomain Jacobian share is **r = 0.488 [0.474,
0.502]**, still a coin flip (P1: r ∈ [0.35, 0.65] at every scale, both labels at
every prime — holds). Twist-only fraction **0.266 [0.248, 0.284]**, about one in
four, as at p ≤ 47. Every number is calibrated by a passing positive control at
its own prime, and the labels at p = 101, 251 and 509 are reproduced by an
independent second implementation on all 360 checked codomains.

## Main arm (seed 20261204, 200 prime-order curves per prime)

| p | p mod 8 | curves | codomains | Jac | twist | degen | r (Wilson 95%) | coverage (Wilson 95%) |
|---|---|---|---|---|---|---|---|---|
| 97 | 1 | 200 | 400 | 197 | 201 | 2 | 0.495 [0.446, 0.544] | 0.730 [0.665, 0.787] |
| 101 | 5 | 200 | 400 | 186 | 209 | 5 | 0.471 [0.422, 0.520] | 0.705 [0.638, 0.764] |
| 103 | 7 | 200 | 400 | 181 | 219 | 0 | 0.453 [0.404, 0.501] | 0.715 [0.649, 0.773] |
| 107 | 3 | 200 | 400 | 192 | 205 | 3 | 0.484 [0.435, 0.533] | 0.745 [0.680, 0.800] |
| **S1** | | 800 | 1600 | 756 | 834 | 10 | **0.475 [0.451, 0.500]** | **0.724 [0.692, 0.754]** |
| 229 | 5 | 200 | 400 | 176 | 223 | 1 | 0.441 [0.393, 0.490] | 0.660 [0.592, 0.722] |
| 239 | 7 | 200 | 400 | 194 | 206 | 0 | 0.485 [0.436, 0.534] | 0.715 [0.649, 0.773] |
| 241 | 1 | 200 | 400 | 193 | 206 | 1 | 0.484 [0.435, 0.533] | 0.735 [0.670, 0.791] |
| 251 | 3 | 200 | 400 | 206 | 194 | 0 | 0.515 [0.466, 0.564] | 0.780 [0.718, 0.832] |
| **S2** | | 800 | 1600 | 769 | 829 | 2 | **0.481 [0.457, 0.506]** | **0.723 [0.691, 0.752]** |
| 457 | 1 | 200 | 400 | 222 | 177 | 1 | 0.556 [0.507, 0.604] | 0.790 [0.728, 0.841] |
| 499 | 3 | 200 | 400 | 213 | 185 | 2 | 0.535 [0.486, 0.584] | 0.775 [0.712, 0.827] |
| 503 | 7 | 200 | 400 | 186 | 214 | 0 | 0.465 [0.417, 0.514] | 0.715 [0.649, 0.773] |
| 509 | 5 | 200 | 400 | 188 | 211 | 1 | 0.471 [0.423, 0.520] | 0.745 [0.680, 0.800] |
| **S3** | | 800 | 1600 | 809 | 787 | 4 | **0.507 [0.482, 0.531]** | **0.756 [0.725, 0.785]** |
| **pooled** | | 2400 | 4800 | 2334 | 2450 | 16 | **0.488 [0.474, 0.502]** | **0.734 [0.716, 0.751]** |

Degenerate codomains (`chi_18 = 0`) are 16/4800 = 0.33%, as rare as at p ≤ 47.
The two codomains of a curve are consistent with independence: over the 2,384
curves with both codomains non-degenerate the 2×2 label table is
(JJ 572, JT 589, TJ 597, TT 626), and observed coverage 0.734 matches the
independence prediction `1 − (1 − r)² = 0.738`.

## Positive control (Smith pair type, known answer) — calibration passes at every prime

Split even models (6 per prime), all 105 pair-type kernels, seed 20261204. The
agreement between `chi(c)·chi(S_L)` and Smith's Prop. 4 fibre-norm symbol fixes
`kappa_p`; prediction **P0** is that it equals `chi_p(-1)`.

| p | p mod 8 | compared | agree | disagree | kappa_p | chi_p(−1) | P0 holds |
|---|---|---|---|---|---|---|---|
| 97 | 1 | 258 | 258 | 0 | +1 | +1 | yes |
| 107 | 3 | 278 | 0 | 278 | −1 | −1 | yes |
| 101 | 5 | 303 | 303 | 0 | +1 | +1 | yes |
| 103 | 7 | 275 | 0 | 275 | −1 | −1 | yes |
| 241 | 1 | 307 | 307 | 0 | +1 | +1 | yes |
| 251 | 3 | 303 | 0 | 303 | −1 | −1 | yes |
| 229 | 5 | 314 | 314 | 0 | +1 | +1 | yes |
| 239 | 7 | 303 | 0 | 303 | −1 | −1 | yes |
| 457 | 1 | 283 | 283 | 0 | +1 | +1 | yes |
| 499 | 3 | 290 | 0 | 290 | −1 | −1 | yes |
| 509 | 5 | 315 | 315 | 0 | +1 | +1 | yes |
| 503 | 7 | 297 | 0 | 297 | −1 | −1 | yes |

Every prime calibrates cleanly (100% or 0% agreement over ≥ 258 kernels) and
`kappa_p = chi_p(-1)` at all twelve, so **P0 holds everywhere** and all twelve
primes enter the pool. [comp]

## Gates (all reported; none failed)

- **G1 (pre-freeze):** every recorded reference row (p ≤ 47) reproduced exactly
  by `native/` — 1,600 rows, 1,680 S_L values, 800 census `#J`, 5,040 control
  Smith rows, 0 mismatches (`validation/g1_*.json`).
- **G2 (invariance):** over 6,000 main rows, S_L ∈ F_p on every stable kernel
  (0 not-in-F_p); on the 600 double-checked evaluations the fresh fourth-root
  choice, ζ8 → ζ8³, a second σ and the second affine formula all agree, and the
  label is model-independent across two values of t (0 invariance failures,
  0 model dependence).
- **G3 (control self-consistency):** the two σ per control kernel agree
  (folded into the control pass above).
- **G4 (A/A):** at p = 101, 251, 509 the main and A/A (seed 20261205) coverage
  intervals overlap at all three. [comp]
- **G5 (independent replay):** a separate agent's Python implementation, written
  without sight of `native/`, recomputes S_L and the label for the first 50
  main-arm curves at p = 101, 251 and 509 from `(p, f, L_subsets, t)` alone.
  **All 360 codomains agree** (120 per prime, 0 val/c/label mismatches), and it
  independently reproduced all 1,680 reference S_L values. It also ruled out the
  inverse placement convention (S_L left F_p on 96/96). See `replay/`. [comp]

## Figure

`fig_coverage.svg` (also embedded in `REPORT.pdf`): per-prime and per-scale coverage against the
reference band (left), r against 0.5 (middle), and the exploratory
r-vs-N1/(2p+2) binning (right).

## Data availability

The 28 raw per-curve files (main, A/A, control; 3.5 MB) belong in the artifact
store, not Git (`docs/artifacts.md`); this runtime had no store credentials, so
they were not pushed here. Git keeps the analysis (`data/summary.json`), the
integrity manifest (`data.sha256`), and the run log. The rows are deterministic
and regenerable from the frozen instrument and seeds — see `data/README.md`.

## Method (unchanged from the reference)

Odd model `y² = f(x)` → even model by `u = 1/(x − t)`; roots in
`F_{p^7} = F_p[z]/(f)`, fourth roots in a two-step quadratic tower
`K_b → K2 → K4`; `L` placed on the eight labelled Weierstrass points
(`L_subsets`); `S_L` the frozen 18-factor polynomial in 28 fourth roots from
`formulas/f_001000.json`; census `#J` from `N1, N2, N3` with the Frobenius-orbit
N3 shortcut (`native/src/census.rs`, validated in
`validation/selftest_count.jsonl`). Field size `p < 563` (|F_{p^14}| < 2^128).

## Limits (stated in advance)

Small primes only (p < 563); no asymptotic density is claimed. The decision rests
on the LRZ/Meagher criterion as used by the reference and on its analytic-to-
algebraic identity. No isogeny is computed and no quartic model is built. Even
three-quarters coverage gives exponent 1 only where the transfer step P2 can be
completed (`g3_affine_isogeny_points_20261202/COVERAGE.md` §5), which this study
does not touch.
