# PROTOCOL — genus-3 affine-(2,2,2) isogeny on points

Frozen 2026-12-02 before the P2 (transport) data. P1 (grounding) instrument and
data are in `src/` and `data/`. Standing `[pcc:unverified]`. Public/toy scope
only. This protocol is the controlled-experiment freeze for the lead registered
in `../../docs/ACTIVE.md` and described in `THEORY.md`.

## Objects

- `C/F_p`: genus-3 hyperelliptic, odd model `y^2 = f(x)`, `deg f = 7`, `f` monic
  squarefree, `#J(C)(F_p) = r` prime and odd. `p` odd, `p < 2^20` for toy runs.
- `K ⊂ J[2]`: an `F_p`-rational affine-type Lagrangian (`#K = 8`), per
  `research/g3_affine_twist_20261121`. The "good" kernel is one whose codomain is
  a plane-quartic Jacobian over `F_p` (`χ_18` square); the "twist" kernel is the
  negative control.
- `X/F_p`: the plane quartic from the lab model builder with `Jac(X) = J/K` (good
  kernel), or `Jac(X)^{tw}` (twist kernel).
- `G = J(F_p)` (prime order `r`); targets `D_1` a generator, `D_2 = [k]D_1` for a
  pinned secret `k`.

## Frozen inputs (P1 grounding)

- Example instance: the lab's `p = 47` kernel-0 "Jacobian" row
  (`research/g3_affine_isogeny_20261123/RESULTS.md`):
  `f = x^7 + 16x^6 + 38x^5 + 29x^4 + 5x^3 + 21x^2 + 20x + 33`;
  published `#J = 90523` (prime); `P_J = [103823,-15463,2491,-375,53,-7,1]`
  (listed `T^0..T^6`); published quartic `X` with claimed `N1,N2,N3 =
  41,2267,103469`.
- Seeds: none needed for P1 (deterministic enumeration). For P2, `k` is drawn
  `SplitMix64(20261202)` in `[2, r-1]` and recorded in `seed_manifest.json`.

## Instruments

- `src/ff.py`: exact `F_p`, `F_{p^2}`, `F_{p^3}` arithmetic (pure Python).
- `src/charpoly.py`: genus-3 Frobenius charpoly and `#J` from `N_1, N_2, N_3`
  (Newton + functional equation).
- `src/verify_p47.py`: independent point counts of `C` and `X`, charpoly, `#J`,
  primality, and the `P_X = P_J` comparison (P1).

## Measurements and gates (pre-registered)

- **G1 (P1 orders).** Independently computed `#J(C)(F_p)` equals the lab's [pcc:unverified]
  `90523`, is prime, and its L-poly equals `P_J` (up to the `T^0..T^6` vs
  `T^6..T^0` listing convention). PASS iff both hold.
- **G2 (P1 codomain order).** Independently computed `#Jac(X)(F_p)` equals
  `#J(C)(F_p)` (so `P_X = P_J`), confirming the transfer target is a prime-order
  plane-quartic DL. Over `F_p, F_p^2` the counts must match `C`'s; over `F_p^3`
  the full count must reproduce `P_X = P_J`. If the `F_p^3` quartic count is not
  completed in the wall budget, G2 is recorded PARTIAL on `N_1, N_2` (i.e. `a_1,
  a_2` match) with the shortfall noted.
- **G3 (P2 transport, next round).** On `≥ 1` verified toy instance, the chosen
  evaluation route (A theta / B correspondence) returns `Φ(D_1), Φ(D_2)` as
  classes on `X` with `[k]Φ(D_1) = Φ(D_2)` for the planted `k`, confirmed by
  brute-force DL on `Jac(X)(F_p)`. PASS iff `k` matches; else `FAIL_A`/`FAIL_B`.
- **G4 (positive control).** Smith pair-type kernel (explicit trigonal `Z`):
  G3 must PASS end to end.
- **G5 (negative control).** Twist kernel: `P_X = P_J(−T)` and no `F_p` plane
  model; G3 is not attempted (documented boundary, §4 of THEORY).
- **G6 (A/A).** An `F_p`-isomorphic remodel of `C`: identical order; transport is
  the identity up to the explicit isomorphism (noise floor).

## Decision rule

A route **advances** iff G1 ∧ G2 ∧ G3 ∧ G4 hold and G6 is trivial; the twist
boundary G5 is recorded, not gated. Any G3 `k`-mismatch on a verified instance
falsifies the route as implemented. No speed/exponent claim is made from toy
sizes; the `4/3 → 1` statement is asymptotic. Promotion of any measured number
past `[pcc:unverified]` requires an independent replay and a pcc claim, outside
this protocol.

## Stop conditions and cost

Single shared host, pure Python. P1 at `p = 47` is minutes. The `F_p^3` quartic
count is the only expensive step; if it exceeds a 25-minute wall budget it is
recorded PARTIAL (G2 on `N_1, N_2`) and the run continues. No GPU, no network.

## Scope and limits

Toy sizes; correctness and coverage only. Reuses the prior lab studies' `χ_18`
labels, kernel taxonomy and model construction, all `[pcc:unverified]`.
Out of scope: cryptographic sizes; beating `4/3` on the ~24 % twist-only curves;
any non-public target.
