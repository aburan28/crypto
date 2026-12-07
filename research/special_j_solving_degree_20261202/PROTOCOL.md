# Frozen protocol: special-j solving degree on PKM Kummer-tower systems (2026-12-02)

Frozen before any panel run below. Smoke runs (seed 20261202, draw 0, m=2 t=2..8,
m=3 t=2..4, m=4 t=2) were used only to size the panel; they are not data and are not
in `runs/`.

## Question
At fixed group order N, does a j=0 (a=0) or j=1728 (b=0) curve lower the first-fall
degree, the last-fall degree d_F (mutant/HKY closure), the F4 solving degree D, or the
counted F4 / closure cost of the prime-field Semaev decomposition system, against
generic-j curves of the same N?

## System (the PKM Kummer-tower system of `examples/pkm_tower_pilot.rs`, `--controls tower`)
p = P1 = 2013265921 = 15·2^27+1. Kummer tower of height t: x = g·y_0, y_{j+1} = y_j^2,
y_{t-1}^2 = 1, so V = g·μ_{2^t}, |V| = 2^t. m = 2: S3(x1, x2, x_R); m ≥ 3: the chain
S3(x1,x2,u0), S3(u_{k-1}, x_{k+1}, u_k), S3(u_{m-3}, x_m, x_R), reduced to tower normal
form (`TowerRing::from_raw`). Random target x_R = abscissa of a random point of the arm's
curve (inconsistent with overwhelming probability; the closure's 1 ∈ V_{F,c} certifies it).

## Arms (per draw d, all sharing the tower (g, ζ) of (d, t))
- J0: y^2 = x^3 + b0, b0 uniform; N0 = #E proven (BSGS + exact point order > 4√p).
- G0a, G0b: generic a,b ≠ 0 with #E = N0 (filter [N0]P = O with ord(P) > 4√p, then
  confirmed by an independent BSGS order computation). G0a vs G0b is the A/A arm.
- J1728: y^2 = x^3 + a1x; N1 proven likewise; G1a, G1b matched to N1.
- CUSP: a = b = 0 (singular; maximal monomial drop). Detector-sensitivity arm.
- Planted control (separate run): m = 2, target x(P1 + P2) with x(P_i) ∈ V. The closure
  must never contain 1 and F4 must not refute.

## Instruments (included verbatim from `src/` by `#[path]`, no edits)
- `hky_fp_tower::fall_degrees(ring, gens, 1, cmax)`: mutant (HKY) closure V_{F,c};
  operational first fall degree `ffd`, last fall degree `dF`, closure multiply-adds.
- `f4_fp_tower::f4_tower`: F4 on the tower ring; `solving_degree_max` (D), max matrix
  rows/cols/nnz, `muladds` (the counted unit).

## Seeds (frozen)
Master seed 20261202. Streams by SplitMix64 `derive(seed, labels)`:
curves [1, d]; matched-generic search [2, d]; tower [3, d, t]; target [4, d, m, t, arm].

## Panel (each process < 10 min, cmax 10, per-run budget 120 s)
- A1: draws 0..5, m = 2, t = 2..7.   A2: draws 0..1, m = 2, t = 8.
- B1: draws 0..5, m = 3, t = 2..3.   B2: draws 0..1, m = 3, t = 4.
- C1: draws 0..5, m = 4, t = 2.      C2: draw 0, m = 4, t = 3 (kept if it finishes).
- P : draws 0..1, m = 2, t = 2..5, planted.

## Decision rules (fixed now)
Per (m, t) cell, paired by draw:
- Degree effect: any draw where J0 or J1728 has a lower dF, ffd or D than BOTH of its
  matched generics. "Degree effect present" if it holds in ≥ half the draws of a cell
  and never the reverse; "no degree effect" if the special arm equals the generics in
  every draw of every cell.
- Cost effect: ratio special/mean(generic pair) of F4 muladds and closure muladds;
  compared against the A/A ratio G0a/G0b (and G1a/G1b) as the noise floor. A cost effect
  counts in the lead's favour only if the ratio is < 1 in every draw of a cell and beyond
  the A/A spread. A constant-factor change is reported, not promoted (relabelling rules).
- Verdict: KILLED for the PKM Kummer route if no degree effect anywhere and no
  favourable cost effect; NARROWED if degree null but a favourable cost effect;
  ALIVE if a degree effect is present.

## Amendment 1 (frozen 2026-12-02, after the panel, before these runs; exploratory follow-up)
Trigger: C2 (m = 4, t = 3, draw 0) timed out after 3 arms, with J0 dF = D = 6 and both
matched generics D = 7, closure c ≤ 6 complete without 1 (so dF = 7 by dF ≤ D).
Follow-up, same binary, same seed and streams (draw d's curves, tower and targets are
unchanged), labelled post-hoc:
- F1: m = 4, t = 3, one process per draw via env SPECIALJ_DRAW_FROM (binary rebuilt with only that change; hash in FROZEN_A1.sha256). F1a: draws 1..3 at cmax 5 (D and ffd for all arms). F1b: draw 1 at cmax 6 (dF) if the compute budget allows.
Rule: "degree effect at m = 4, t = 3" if J0 (resp. J1728) has D lower than both matched
generics on every completed draw, with the A/A pair equal. One-sided by class.

## Amendment 2 (frozen after F1, before F2; exploratory)
F1 result: J0 D = 6 vs every matched generic D = 7 on draws 0..3; dF 6 vs 7 on draws 0, 1.
- F2: m = 5, t = 2, draws 0..1 (one process each), cmax 5, budget 60, timeout 240.
  Same rule as Amendment 1. Anything larger goes to PROTOCOL_NEXT.md, not run here.
