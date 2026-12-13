# T3 (subexponential) candidate — Kaarelson-engine route: argument, named heuristics, tests, gaps

Status: **candidate, not a claim.** Per `docs/ic/SUCCESS_CRITERIA.md` §3 T3:
"Measurement cannot establish T3 ... T3 rests on the argument; data can only
falsify it." This document is the argument plus the named heuristics and the
tests already run; it preregisters the remaining obligations. No pcc claim
exists; every number below is [pcc:unverified].

## 1. Family and parametrisation (as functions of N)

- Curves: ordinary prime-field curves E(F_p) with prime group order n = N ~ p,
  from the loop's curve finder (p = 2^b - 3 family and the standard panel);
  b grows with N.
- Factor base: V of size B = N^{beta} (beta ~ 1/5 in the k-SUM pricing; the
  pair-sum pipeline uses B = A*B_base points with A x B_base ~ sqrt(N)-scale).
- Decomposition objects: the upstream v2 source command `ccCmd`/`cntTop` and,
  separately, the reference Python counting network at input length
  L = log2 p. No theorem currently identifies the reference topology count
  with the source command's cost.
- The parametrisation as explicit functions of N is PARTIAL: the engine
  parameters (k, D, g) are chosen per (L, g) by the reference minimiser, not
  by a closed-form N-parametrisation — flagged as a gap (T3 item 1).

## 2. Complexity statement (two tiers)

- **Tier A (fixed-m exact-count component, Lean-stated):**
  `ECDLP.L132.countingRate_all` proves `∀ m, ECDLP109.countingRate m`.
  `countingRate` is explicitly a theorem for **every fixed m**: after m is
  fixed it supplies one finite-alphabet TM2 machine and, for every k >= 1, a
  constant C_k with time at most C_k · 2^{L/k}. The proof uses the executable
  source-command language, but this repository has not extracted and run the
  actual `ccCmd`/`cntTop` construction. The reference topology counter is not
  that extraction.
- **Tier B (full ECDLP along the family):** relation collection via walk +
  decomposition-oracle calls + linear algebra. If the number of oracle calls
  + linear algebra + descent could be subexponential only after all factors
  are uniform along one growing family. The current call-count model chooses
  `m = m(L)`, while Tier A permits its machine and constants to depend on the
  fixed m. Therefore the multiplication “growing-m call count × fixed-m
  per-call theorem” is invalid without a uniform-in-m bound. Tier B is open,
  not an established conditional total under the currently stated hypotheses.

## 3. Named heuristics and their tests

- **H1 (executable source correspondence):** extract/run `ccCmd`/`cntTop` and
  bind its `srcCost` and TM2 construction to the formal theorem on bounded
  inputs. NOT tested here; the topology mirror is a different object. Gap.
- **H2 (relation yield within a factor 2 of the predicted density):**
  RESTATED for the engine route's call structure (iteration 34,
  `research/kaarelson_mirror_20261210/tm2_call_structure.rs`): the call
  structure is `Nd = 2*(f+s)/c` draws per round (cap_bound,
  L116_Chernoff.lean:201; L119_WAlg.lean:7 plants while fewer than f rows
  are collected), with f ~ X = floor(p^{1/m}) the relation-lattice target
  (coverage side conditions: f >= X/2 >= 6m w.p. >= 1-4/X, sufficient
  L >= m*log2(12m+1)) and 1/c_m(1) = 8*16^m*c_E the Theorem-3 coverage
  constant (log2(1/c_m(1)) <= m*log2(m)+6m+log2(m)+6, check_cm.py). The
  restated yield criterion: the acceptance rate at the chosen m matches c_m
  within a factor 2 — testable only once a computable engine exists (H1
  gap). The native calculator evaluates the paper-derived model
  `log2 Nd ≈ L/m + log2(1/c_m)` on seven L values; its displayed ratio
  decreases 0.76 -> 0.013. The formula and coverage upper bound motivate the
  candidate balance `m ~ sqrt(L/log L)`, but the finite panel does not prove a
  limit and the fixed-m Lean constants are not uniform in this growing m. The
  Tier-B multiplication is therefore open. The
  pair-sum yield data (101 hits / 92160 trials ~ 0.11% at 48x32/31-bit)
  stays as the closest numeric anchor for the acceptance-rate test. Fixed-m
  reading (paper-derived, loop anchor f = X/2, s = f): log2(Nd(m=5)) - L/2
  < 0 for L >= 256 (consistent with the paper's m >= 5 rho-beating claim;
  the exact f instantiation and the paper's p^{2/m+o(1)} constant are
  paper-derived, flagged). Partially tested; the acceptance-rate test needs
  the computable engine.
- **H3 (reference topology proxy remains small):** FINITELY TESTED by the computable mirror
  (`research/kaarelson_mirror_20261210/`): gates held flat in L for g=16
  (184 for L >= 256) and slow growth for g=768 (100 -> 3168 over L = 64..
  16384, log-log slope ~0.6); all displayed finite envelopes hold. This is a
  topology-size proxy at five distinct L values, not a TM2 measurement or an
  asymptotic test. It does not meet T3 item 4 for the full algorithm.

## 4. Falsification conditions (preregistered)

- F1: the mirror's network growth becomes exponential in L at a reachable
  scale (not observed on the five-L panel through 16384; bounded non-observation
  does not establish the alternative asymptotic).
- F2: the engine-route relation yield is more than a factor 2 off the
  predicted density at a measured size (criterion restated at iteration 34:
  the acceptance rate at the chosen m vs the Theorem-3 coverage constant
  c_m; testing needs the computable engine — H1 gap).
- F3: the engine's M bound fails at a cryptographic size (untestable until
  a computable engine extraction exists — gap).

## 5. Remaining obligations to a T3 claim (preregistered)

1. Extract and execute the actual v2 source command and cost construction,
   preserving the Lean input/output correspondence (H1/F3).
2. Full-algorithm cost data at >= 8 sizes along the family with an explicit
   o(1) treatment, plus a held-out size >= 8 bits above the largest fitted,
   plus the exponential-competitor fit K·r^alpha·(ln r)^k (T3 item 4).
3. A uniform-in-m theorem for a single growing-family algorithm: bound the
   source program/machine size and the `Q`, `k0`, `cc`, and `C_k` dependencies
   when m grows with L, or keep m fixed and accept that the displayed draw
   count has a positive L exponent.
4. The yield criterion for the engine route's call structure, tested at
   every measured size (T3 item 3, H2). RESTATED at iteration 34: the
   criterion is the acceptance rate at the chosen m vs the Theorem-3
   coverage constant c_m (factor-2 band); the finite call-count model is
   evaluated natively over L = 64..262144. The
   acceptance-rate TEST needs the computable engine (H1 gap).
5. Lean: the conditional complexity theorem with H1-H3 and the uniformity
   requirement as explicit
   hypotheses (`lean-instance-gate`); partial formalization reported as
   partial (T3 item 5). Current Lean: the decomposition bound is stated
   for fixed m; the conditional full-algorithm theorem is not formalized.
6. Connect and charge relation collection, exact counting/decomposition,
   linear algebra, descent, success amplification, and verification.
7. Review as in T2 (T3 item 6).

## 6. What the loop's other evidence contributes

- Growth-law + dreg data (iteration 24, `research/prime_fall_degree_20261027/
  reports/`): the engine-scale systems' first relation is constant 4, d_F
  grows slowly (4 + floor((t-2)/4)), D_reg linear in N — these bound the
  SOLVER side of the engine route (the ideal side), not the decomposition
  oracle side; they are consistent with Tier A and do not bear on H3.
- The toy L1 gap closure (iteration 22) and the transfer verdict (iteration
  24): the toy multiplier-span law is span independence on the grid; it does
  not enter the T3 argument (different object), and is not cited as evidence
  for T3.

All statements [pcc:unverified]; no pcc ids; no benchrec record.
