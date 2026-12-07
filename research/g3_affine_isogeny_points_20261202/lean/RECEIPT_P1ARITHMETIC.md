# Proof-gate receipt: `P1Arithmetic` (the full project, 22 theorems)

Earlier receipts are unchanged. Standing `[pcc:unverified]`.

`tools/lean/proof-gate.sh research/g3_affine_isogeny_points_20261202/lean` on the committed tree:
PASS, 22 theorems, 0 trusted, standard axioms only (`receipt-p1arithmetic/`).

## What is formally verified (kernel evaluation, no `native_decide`)

- `count_C_k1`: `#C(F_47) = 41` (40 affine points plus the point at infinity).
- `count_X_k1_affine`, `count_X_k1_infinity`: `#X(F_47) = 41 + 0`.
- `power_sums`, `newton_exact`, `elementary`: from `N = (41, 2267, 103469)`, `s = (7, -57, 355)`, both Newton
  divisions exact, `e = (7, 53, 375)`.
- `orderJ_eq`, `orderJ_prime`, `weil_s1`: `#J = 90523`, prime, and the Weil bound on the trace.
- `counts_agree`: a tautology (the table `NX` repeats the literals of `N`); it is NOT evidence that C and X share `(N_1, N_2, N_3)`. Only `N_1` of both curves is tied to the actual curves. Corrected 2026-12-04 (`ERRATA.md` E3).

## What is not formally verified

- `N_2` and `N_3` (counts over `F_{47^2}`, `F_{47^3}`) are inputs. Kernel evaluation at those sizes needs more
  than `decide +kernel` allows here, and `native_decide` is restricted. Their only check is the independent native
  replay (`validation/P1_REPLAY.md`).
- The Rust replay crate and the Python harness are not verified programs `[pcc:unverified]`. Proving them correct
  would be a separate project (formalise the counting algorithm and prove a refinement).
- The link from point counts to the isogeny class is the Tate and Weil theory, assumed, not formalised.

A first draft of this file guessed the affine/infinity split of `N_1(X)` as 36 + 5; Lean disproved it and the
true split is 41 + 0, which matches the replay `[pcc:unverified]`.
