# Protocol v1 — Cosset–Robert Appendix A.4 (`Y_{l,m}` from Mumford)

Frozen before the run. Policy `isogeny-labs/experiment-seeds/v1`.
Study id `hecdlp_cosset_a4_20261210`. Every number `[pcc:unverified]`.

Authorized scope: public toy primes `p ∈ {5,7,11,13}` plus the published
Cosset–Robert Example 4.4 control `p=109` (eprint 2011/143, not a
cryptographic target). No operational curve, wallet, or third-party key.
Follow-up to PR #7664 (level-4 Riemann (4) on Dupont pad, even-lattice
pad, and `fundamental_squares` square-root lifts:
`level4_double_hits=[]`; Magma absent). Not a discrete-log solver, not a
Jac-versus-rho ranking, not genus 3.

## Question

PR #7664 recorded that named lifts of the published level-2 4-tuples do
not replay Example 4.4 `2.zP`. Appendix A.4 converts a Mumford divisor
to theta via Van Wamelen `Y_{l,m}` (Theorem A.1). This run attempts that
missing step:

- Factor Example 4.4 `f` over `F_p` then `F_{p^2}`; compute Mumford
  points of `P = (x²+53x+28, 29x)`.
- Evaluate `Y_{l,m}` from the two points, and check
  `v(a_k) = (Y_{k,m} − Y_{k,l})/(a_l − a_m)`.
- Recover `t_k / t_∅ = ±√u(a_k)` and
  `t_{{l,m}} / t_∅` from `Y_{l,m} = c_{1,2} t_l t_m t_{{l,m}} / t_∅³`.
- Map `t_A` to Dupont `Θ0…Θ15` via `U = {1,3,5}` and `η_{U△A}`;
  constants `f_A` from each of the 64 remaining-even square-root lifts
  of `fundamental_squares` of the published null (odds 0).
- Even projection of a recovered 16-tuple of `P` is compared to
  `(35:63:68:67)` (and the 1↔2 swap). Riemann (4) at `n=4` is run only
  on 16-tuples that match `P`. Positive control: even projection of
  `θ(2P)` is projective to `λ1^4 (100,23,71,98)` and `λ1³=93`, then
  Algorithm 4.3 yields image null `(38:46:71:8)`.
- If Magma is on `PATH`, replay AVIsogenies on Example 4.4; otherwise
  record `H-magma` false.
- If that control holds, convert Mumford of a named type `2+3` kernel
  generator to level-4 theta over `F_{p^6}`, then run Algorithm 4.3.

This protocol does not invent a `(3,3)` map. If A.4 or the image cannot
be completed in bound, `H-img` is attempted and recorded false with the
exact missing step. Stop is allowed.

## Formulae (fixed)

Theorem A.1 (eprint 2011/143 Appendix A.4, Van Wamelen): for
`D = P_1 + P_2 − 2∞` with Mumford `(u,v)` and roots `{a_1,…,a_5}` of
`f`,

```
u(a_k) = t_k(z)² / t_∅(z)²
Y_{l,m} = [y_1(x_2−a_l)(x_2−a_m) − y_2(x_1−a_l)(x_1−a_m)] / (x_2−x_1)
        = c_{1,2} t_l t_m t_{{l,m}} / t_∅³
v(a_k) = (Y_{k,m} − Y_{k,l}) / (a_l − a_m)
```

Dupont numbering Appendix A.1. `t_∅` corresponds to `Θ_14`. Level-4
Riemann (4) as in PR #7664. Bound: all 5! root numberings, both signs
of `√(a_2−a_1)`, 32 signs of `{t_k}`, `c_{1,2}=±1`, 64 null lifts
(raw and `/4`). Riemann (4) only on 16-tuples whose even projection
matches published `P`.

## Hypotheses

- **H-ctrl.** An A.4 16-tuple of Example 4.4 `P` has Riemann (4) double
  whose even projection is affine-compatible with
  `2.zP = λ1^4 (100:23:71:98)` and `λ1³=93`, and Algorithm 4.3 on the
  resulting 9-tuple is projective to `(38:46:71:8)`.
- **H-ylm.** Van Wamelen `v(a_k)` identities hold for Example 4.4 `P`
  on a complete splitting of `f` in the working field.
- **H-enum.** Weil `#Jac(F_p)` equals enumerated `#Jac(F_p)` on every
  named model.
- **H-pos.** Each isotropic target still has isotropic `Jac[3](F_p)` of
  order 9.
- **H-neg.** Symplectic controls are not passed to Algorithm 4.3 as
  kernels.
- **H-theta2.** Named isotropic models still have 15 `F_{p^6}` Richelot
  splittings (replay of PR #7658 / #7660 / #7664).
- **H-magma.** Magma is present and replays Example 4.4 `2.zP`.
- **H-a4.** Appendix A.4 produces a level-2 theta-null on at least one
  named type `2+3` model over `F_{p^6}` with no zero coordinate.
- **H-img.** On each isotropic target, Algorithm 4.3 produces a
  principally polarised abelian surface whose moduli are a product
  `E1×E2` matching the Honda–Tate traces, or a smooth genus-2 Jacobian
  `Jac(C′)`.
- **H-desc.** That image is defined over `F_p`.

## Bounds (frozen)

Isotropic targets: `p=11` `(−3,4)`, `(3,4)`; `p=13` `(1,6)`.
Symplectic controls: `p=13` `(−1,14)`, `(5,26)`.
Positive control: Example 4.4, `p=109`.
Root search: `F_p` then `F_{p^2}` (109² cells). Permutations of five
roots: 120. Null lifts: 64 remaining-even signs, odds 0, raw and `/4`.
Riemann (4) only after even-projection filter.

## Stop / success

Success: H-ctrl true and H-img true on a named isotropic model.
Stop allowed: H-img attempted false with the exact missing step named.
H-ctrl is not claimed from identities alone.

## Seeds

`seeds.json`. Master = SHA-256(utf8 study_id). Exhaustive cells; PRNG
unused.
