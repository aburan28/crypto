# Protocol v1 — Appendix A.4 on a named type `2+3` model over `F_{p^6}`

Frozen before the run. Policy `isogeny-labs/experiment-seeds/v1`.
Study id `hecdlp_cosset_fp6_a4_20261210`. Every number `[pcc:unverified]`.

Authorized scope: public toy primes `p ∈ {5,7,11,13}` plus the published
Cosset–Robert Example 4.4 control `p=109` (eprint 2011/143, not a
cryptographic target). No operational curve, wallet, or third-party key.
Follow-up to PR #7674 (H-recon holds, `n_recon=32`; H-thomae false,
`n_null_hits=0`; `n_p_hits=0`; Magma absent). Not a discrete-log
solver, not a Jac-versus-rho ranking, not genus 3.

## Question

PR #7674 handed 32 reconstructed inverse-checked Thomae 16-tuples of
Example 4.4 to Appendix A.4 fill of published `P`. None even-projected
to that `P`. This run drops the Example 4.4 published-`P` match as a
gate and asks whether the same reconstructed-Thomae path produces a
level-2 theta-null (no zero coordinate) on a **named type `2+3`
isotropic model over `F_{p^6}`**, where `#Jac[2](F_{p^6})=16` and
`Jac[3](F_p)` of order 9 is already isotropic.

- On each isotropic target, take a named odd-quintic model (type
  `2+3`). Over `F_{p^6}` the 2-torsion is complete.
- Form affine Rosenhain models from `F_{p^6}`-rational Weierstrass
  points (bound 120, same numbering as PR #7674).
- Reconstruct Thomae even-square 16-tuples (§5.1/§5.2, variants A/B/C).
  Inverse-check is H-rosenhain. Dupont match to Example 4.4 is counted
  if it occurs and is not required.
- On the first 32 reconstructed nulls per target (lex order), run A.4
  `Y_{l,m}` fill of an `F_p`-rational order-3 Mumford generator of
  `Jac[3](F_p)` and even-project. Cap 32.
- H-a4: at least one such fill is a level-2 4-tuple with no zero
  coordinate.
- If H-a4 holds, run Algorithm 4.3 and record H-img / H-desc.
- If Magma is on `PATH`, replay AVIsogenies on Example 4.4; otherwise
  record `H-magma` false.

This protocol does not invent a `(3,3)` map. If A.4 or the image
cannot be completed in bound, `H-img` is attempted and recorded false
with the exact missing step. Stop is allowed.

## Hypotheses

- **H-recon.** At least one inverse-checked reconstructed 16-tuple is
  handed to A.4 fill of an `F_p`-rational order-3 Mumford generator on
  a named isotropic model (no published-`P` match required).
- **H-a4.** Appendix A.4 produces a level-2 theta-null on at least one
  named type `2+3` model over `F_{p^6}` with no zero coordinate.
- **H-rosenhain.** For a Thomae 16-tuple, the §5.2 inverse recovers
  the same `(λ, μ, ν)`.
- **H-ylm.** Van Wamelen `v(a_k)` identities hold for Example 4.4 `P`
  on a complete splitting of `f` (replay).
- **H-enum.** Weil `#Jac(F_p)` equals enumerated `#Jac(F_p)` on every
  named model.
- **H-pos.** Each isotropic target still has isotropic `Jac[3](F_p)`
  of order 9.
- **H-neg.** Symplectic controls are not passed to Algorithm 4.3 as
  kernels.
- **H-theta2.** Named isotropic models still have 15 `F_{p^6}`
  Richelot splittings.
- **H-magma.** Magma is present and replays Example 4.4 `2.zP`.
- **H-img.** On each isotropic target, Algorithm 4.3 produces a
  principally polarised abelian surface whose moduli are a product
  `E1×E2` matching the Honda–Tate traces, or a smooth genus-2
  Jacobian `Jac(C′)`.
- **H-desc.** That image is defined over `F_p`.

## Bounds (frozen)

Isotropic targets: `p=11` `(−3,4)`, `(3,4)`; `p=13` `(1,6)`.
Symplectic controls: `p=13` `(−1,14)`, `(5,26)`.
Positive control: Example 4.4, `p=109` (replay only; published-`P`
match is not a gate).
Rosenhain numberings: 120. Thomae `(Θ8/Θ0)⁴` variants: A, B, C.
A.4: first 32 reconstructed inverse-checked 16-tuples per target.
Magma absent is recorded, not skipped.

## Stop / success

Success: H-a4 true and H-img true on a named isotropic model.
Stop allowed: H-img attempted false with the exact missing step named.
A published-`P` miss on Example 4.4 is not a stop by itself.

## Seeds

`seeds.json`. Master = SHA-256(utf8 study_id). Exhaustive cells; PRNG
unused. The "first 32" cap is lex order, not a PRNG sample.

## Sources checked (KB)

KB unavailable (`scripts/research-kb`: no executable). Fallback:
eprint 2011/143 Appendix A.4 and §5.1–5.2, PR #7674 receipt
`receipts/cosset_recon_a4.json`
(`7ada54a0649accd53b793053d678dcdb05cc08f718843cd05c72a830125b74d3`),
`research/hecdlp_fp6_2torsion_20261210` `Fp6`,
`problems/cosset-robert-theta2-split-quintics.md`.
