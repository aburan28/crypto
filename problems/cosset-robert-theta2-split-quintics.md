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
  executable Algorithm 4.3 `research/hecdlp_cosset_33_exec_20261210/`;
  Riemann (4) DiffAdd `research/hecdlp_cosset_diffadd_20261210/`;
  level-4 Riemann (4) `research/hecdlp_cosset_level4_20261210/`;
  Appendix A.4 `Y_{l,m}` `research/hecdlp_cosset_a4_20261210/`;
  Thomae/Rosenhain `research/hecdlp_cosset_thomae_20261210/`;
  Thomae `F_{p^4}` `research/hecdlp_cosset_fp4_20261210/`;
  reconstructed Thomae A.4 `research/hecdlp_cosset_recon_a4_20261210/`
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
- **Missing capability:** AVIsogenies Magma replay of Example 4.4
  `2.zP`, or Appendix A.4 on a named type `2+3` isotropic model over
  `F_{p^6}` using a reconstructed Thomae null (no published-`P`
  match). Affine Thomae on Example 4.4 is executable over `F_{p^4}`:
  120 Rosenhain models, `n_qr=232`, `n_fp4=128`, `n_need_fp8=0`,
  H-fp4 holds, H-rosenhain holds (`n_rosenhain=92160`), H-recon holds
  (`n_recon=32`), H-thomae false (`n_null_hits=0`). Algorithm 4.3 is
  implemented. Van Wamelen `Y_{l,m}` identities hold (`5` `F_p`
  roots). The first 32 reconstructed inverse-checked 16-tuples were
  handed to A.4 fill of Example 4.4 `P`; none even-projects to
  published `P` (`n_p_hits=0`, `n_double_hits=0`). Level-2
  Hadamard-product returns `(52:17:9:69)`. Char-2 Riemann (4) is
  empty. Level-4 named lifts have `level4_double_hits=[]`. Magma is
  absent. Receipt
  `research/hecdlp_cosset_recon_a4_20261210/receipts/cosset_recon_a4.json`.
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
H-img was **attempted** again (this study) and recorded false.
Affine Thomae on Example 4.4 is executable over `F_{p^4}` (120
Rosenhain models; H-fp4 holds, `n_need_fp8=0`; H-rosenhain holds;
H-recon holds, `n_recon=32`; H-thomae false, `n_null_hits=0`; A.4
fill of published `P` has `n_p_hits=0`; Magma absent). Next:
AVIsogenies Magma replay of Example 4.4 `2.zP`, or A.4 on a named
type `2+3` isotropic model over `F_{p^6}` using the same
reconstructed-Thomae null (no published-`P` match required). Stop
if that conversion cannot be completed in bound, or if a
constructed image fails to descend (same Galois pattern as PR
#7641).

[pcc:unverified]
