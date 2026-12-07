# Follow-ups run as one workflow (2026-12-04): Smith control, twist-only study, red-team review

Standing: every number is `[pcc:unverified]`, from one session with agents that did not read each other's work. Toy sizes. No algorithm, exponent or speed claim.

## 1. Smith pair-type control, native (`native/smith-control/`, `REPORT.md` there)

A native port of the earlier study's control (`smith.py`): the rationality check and the Proposition 4 symbols on split toy curves, nothing more. It does not evaluate any isogeny on points and builds no quartic model.

- Gate G1: all 5040 recorded control rows are reproduced (maps, symbols, 13 degenerate systems); the native chi_18 value also equals the recorded value on all 5027 non-degenerate rows.
- Negative controls fail as they must: shifting one branch point reproduces only 2471 of 5040 rows; multiplying `c` by a non-square flips 1720 symbols.
- Two runs of the larger-prime subcommand give byte-identical rows (replay).
- The test of the label constant: ten primes 53 to 97, 6 curves per prime, all 105 kernels per curve, seed 20261204. `kappa_p = chi_p(-1)` holds on 2588 compared kernels and fails on none (agree for `p = 1 mod 4`, disagree for `p = 3 mod 4`, at every prime).

So the extrapolation of `kappa_p` flagged in the census is consistent with an independent known-answer control up to `p = 97`. Limits: 6 curves per prime, kernels of one curve are not independent, one `sigma` per kernel, and this is a consistency check, not a derivation. The census labels themselves still have no independent replay above `p = 47` (red-team R7).

## 2. The twist-only quarter (`TWIST_ONLY.md`, `native/twist-only/`)

- Part A (data): 264/1000 curves have no usable kernel (252 twist+twist, 12 degenerate+twist). Seventeen cheap invariants were tested against twist-only status with permutation tests; none is below 0.05 omnibus (smallest 0.080, `p mod 8`), nothing survives Bonferroni; effects of 0.10 or more would likely have been seen, effects of 0.05 or less would not. A negative result with limited power.
- Part B (routes): other `(2,2,2)` kernels need `F_{p^7}`; twisting the curve gives a group of order `P(-1)` coprime to `r`; the twist codomain's quartic over `F_p` exists but the `F_p`-line sieve works in the `+1` eigenspace while the subgroup sits in the `-1` eigenspace; anything over `F_{p^2}` costs `p^2`; odd `ell` is alive but small. One route is untested: an iterated `(2,2,2)` walk, which would need a second-step label evaluator that does not exist natively.
- A correction this study makes to its own earlier note: `COVERAGE.md` said a twist codomain "has no `F_p` plane model"; the quartic `X` over `F_p` exists with `Jac(X)` the twist, and the obstruction is the eigenspace, not the model.
- Not reconciled: the agent's necessary-condition check for a rational 3-Lagrangian passes 24% of curves at `p = 2 mod 3` where the lab reports a theorem of 0.

## 3. Red-team review (`RED_TEAM.md`)

Twenty findings (3 blocking, 10 important, 7 minor) from a reviewer that did not produce the work. The blocking ones were about scope (the 75.8% figure covers only irreducible-septic curves, about two thirds of prime-order curves), a comparison of different populations (withdrawn), and a title that said "constructive". They are corrected or carried as scope blocks in the study's documents; the full list and what was and was not edited is in `ERRATA.md` E3. The review's own verdict is that Prop 1 and its Lean statement, the P1 arithmetic at `p = 47`, and the census as data survive with their stated scope.

## 4. Net effect

No new algorithm. The label constant is better supported, the twist-only quarter has one untested route and several closed ones, and several headline statements were softened. The isogeny on points (P2) is untouched.
