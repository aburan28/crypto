# Cosset–Robert `(3,3)` over `F_p` needs `#Jac[2](F_p)=16`

- **Status:** `open`
- **Kind:** implementation gap; empirical bottleneck on the named models
- **Affected work:** [PR #7649](https://github.com/isogeny-labs/crypto/pull/7649),
  `research/hecdlp_cosset_33_20261210/`; follow-up census
  `research/hecdlp_theta2_ext_20261210/` (PR #7651); isotropy census
  [PR #7648](https://github.com/isogeny-labs/crypto/pull/7648);
  `Jac[5](F_p)` [PR #7654](https://github.com/isogeny-labs/crypto/pull/7654);
  `Jac[5](F_{p^2})` `research/hecdlp_jac5_fp2_20261210/`;
  `#Jac(F_{p^4})` 5-valuation `research/hecdlp_jac5_fp4_20261210/`;
  Cosset over `F_{p^6}` `research/hecdlp_cosset_fp6_20261210/`;
  executable Algorithm 4.3 `research/hecdlp_cosset_33_exec_20261210/`
- **Next action owner:** unassigned
- **Last updated:** 2026-12-10

## Problem

We cannot evaluate a Cosset–Robert / Bruin–Flynn–Testa `(3,3)`-isogeny
over `F_p` on the isotropic `Jac[3](F_p)` models from PR #7648, because
those models have `#Jac[2](F_p) = 2`, not 16. A rational level-2 theta
structure is missing. Honda–Tate split is not contradicted.

Authorized toy primes only. The original acceptance criterion was an
`F_p`-rational `(3,3)` image equal to a product polarisation `E1 × E2`
on an isotropic kernel of order 9.

## Evidence and uncertainty

- **Observed:** native crate `research/hecdlp_cosset_33_20261210/`, receipt
  `receipts/cosset.json`
  (`36a5429b5515c8b8bf2264ad1f84e72a2b73b3bb117655756f7e9220e431bfd1`).
  Isotropic targets `p=11` `(−3,4)`, `p=11` `(3,4)`, `p=13` `(1,6)` each
  have `Jac[3](F_p)` of order 9, isotropic, and `Jac[2](F_p)` of order 2.
  Symplectic controls `p=13` `(−1,14)` and `(5,26)` also have
  `#Jac[2]=2`. `[pcc:unverified]`
- **Derived or proved:** not established. Cosset–Robert needs an even-level
  theta structure; `#Jac[2](F_p)=16` is the rational level-2 case named
  in `isogeny_algos/docs/SURVEY.md` (odd `(ℓ,ℓ)` unimplemented).
- **Suspected explanation:** odd quintics in the no-`Δ=0` split panel have
  too few `F_p`-rational Weierstrass points for full 2-torsion (consistent
  with PR #7619: almost no `F_p`-quadratic splitting).
- **Missing capability:** Cosset-compatible **Riemann (4) affine
  differential addition** (so Example 4.4 `2.zP` matches
  `(100:23:71:98)`) and **Mumford→level-2 theta (Appendix A.4)** over
  `F_{p^6}`. Algorithm 4.3 itself is implemented
  (`research/hecdlp_cosset_33_exec_20261210/`). Laboratory
  `ThetaDoubler` doubling of Example 4.4 `P` returns `(6:43:13:42)`,
  not projective to the published double or to `P`. H-img was
  attempted and recorded false (receipt
  `research/hecdlp_cosset_33_exec_20261210/receipts/cosset_33_exec.json`).
- **What this evidence does not establish:** absence of a `(3,3)` over an
  extension; absence of Honda–Tate product isogenies; anything at
  cryptographic size.

## What would unblock it

- [ ] An executable `(3,3)` (Cosset–Robert or Bruin–Flynn–Testa) on one
      named isotropic model whose image is checked to be `E1 × E2` or a
      smooth genus-2 Jacobian, with `#Jac` matching Weil, over `F_p` or a
      named extension, with the theta-structure field recorded.
- [ ] Or a proof that no `F_p`-rational `(3,3)` with kernel `Jac[3](F_p)`
      exists on these models because `#Jac[2](F_p)<16`.

## Next discriminating action

Every named model is type `2+3` with 2-torsion field `F_{p^6}`
(PR #7651). `F_p`-rational `Jac[5]` on `p=11` `(3,4)` has order 5,
rank 1 (PR #7654). `Jac[5](F_{p^2})` on that model is also order 5,
rank 1 (`#Jac(F_{p^2})=14580`, `25 ∤ 14580`; receipt
`research/hecdlp_jac5_fp2_20261210/receipts/jac5_fp2.json`): no
`F_{p^2}` `(5,5)` kernel. `#Jac(F_{p^4})=216133920`, `v_5=1`,
`25 ∤ #Jac(F_{p^4})` (receipt
`research/hecdlp_jac5_fp4_20261210/receipts/jac5_fp4.json`): rank ≤ 1
over `F_{p^4}` too. Over `F_{p^6}` every named model has 15 Richelot
splittings (`#Jac[2](F_{p^6})=16`; receipt
`research/hecdlp_cosset_fp6_20261210/receipts/cosset_fp6.json`): the
theta2 gate opens, and the order-9 isotropic kernel is `F_p`-rational.
H-img was **attempted** (PR #7660) and recorded false: Algorithm 4.3
runs, but laboratory level-2 doubling is not Cosset-compatible on
Example 4.4, so there is no affine 9-tuple for the ker-F sum, and
Appendix A.4 conversion over `F_{p^6}` is not implemented. Next: a
`DiffAdd` that replays Example 4.4 `λ1³=93` and image null
`(38:46:71:8)`, then A.4 on a named type `2+3` model.
Stop if that `DiffAdd` cannot be completed in bound, or if a
constructed image fails to descend (same Galois pattern as PR #7641).

[pcc:unverified]
