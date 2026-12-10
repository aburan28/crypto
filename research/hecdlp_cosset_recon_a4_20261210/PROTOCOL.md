# Protocol v1 — Appendix A.4 on a reconstructed Thomae 16-tuple of Example 4.4

Frozen before the run. Policy `isogeny-labs/experiment-seeds/v1`.
Study id `hecdlp_cosset_recon_a4_20261210`. Every number `[pcc:unverified]`.

Authorized scope: public toy primes `p ∈ {5,7,11,13}` plus the published
Cosset–Robert Example 4.4 control `p=109` (eprint 2011/143, not a
cryptographic target). No operational curve, wallet, or third-party key.
Follow-up to PR #7670 (H-fp4 holds, `n_need_fp8=0`; H-rosenhain holds;
H-thomae false, `n_null_hits=0`; Magma absent). Not a discrete-log
solver, not a Jac-versus-rho ranking, not genus 3.

## Question

PR #7670 reconstructed inverse-checked Thomae even-square 16-tuples in
`F_{p^4}` for all 120 affine Rosenhain models of Example 4.4. None was
projective to Dupont `fundamental_squares` of published `(2:97:44:70)`.
This run asks whether those reconstructed tuples can still serve as a
working level-4 null for Appendix A.4 and Riemann (4), without a Dupont
match gate.

- Replay the 120 affine Rosenhain models and Thomae §5.1/§5.2
  reconstruction of PR #7670 (including `F_{p^4}` fourth roots).
- A 16-tuple that inverse-checks is a **reconstructed null**. It is
  not required to match `fundamental_squares` of the published
  level-2 4-tuple.
- On the first 32 reconstructed nulls (lex order: numbering, variant
  A/B/C, fourth-root tuple, remaining-even signs), run A.4 `Y_{l,m}`
  fill of Example 4.4 `P`, even-project, and Riemann (4). Cap Riemann
  (4) at those 32.
- Comparison of an even projection to published `P` / `2.zP` is
  recorded, but a miss does not skip A.4.
- If Magma is on `PATH`, replay AVIsogenies on Example 4.4; otherwise
  record `H-magma` false.
- If H-ctrl holds, A.4 on a named type `2+3` model over `F_{p^6}`,
  then Algorithm 4.3.

This protocol does not invent a `(3,3)` map. If A.4 or the image
cannot be completed in bound, `H-img` is attempted and recorded false
with the exact missing step. Stop is allowed.

## Hypotheses

- **H-ctrl.** An A.4 16-tuple of Example 4.4 `P` built from a
  reconstructed Thomae null has Riemann (4) double whose even
  projection is affine-compatible with `2.zP = λ1^4 (100:23:71:98)`
  and `λ1³=93`, and Algorithm 4.3 on the resulting 9-tuple is
  projective to `(38:46:71:8)`.
- **H-recon.** At least one inverse-checked reconstructed 16-tuple is
  handed to A.4 fill of `P` (no Dupont match required).
- **H-rosenhain.** For a Thomae 16-tuple, the §5.2 inverse recovers
  the same `(λ, μ, ν)` (replay of PR #7670).
- **H-fp4.** Fourth roots of the 128 PR #7669 `need_fp4` cells exist
  in `F_{p^4}` (replay of PR #7670).
- **H-ylm.** Van Wamelen `v(a_k)` identities hold for Example 4.4 `P`
  on a complete splitting of `f`.
- **H-enum.** Weil `#Jac(F_p)` equals enumerated `#Jac(F_p)` on every
  named model.
- **H-pos.** Each isotropic target still has isotropic `Jac[3](F_p)`
  of order 9.
- **H-neg.** Symplectic controls are not passed to Algorithm 4.3 as
  kernels.
- **H-theta2.** Named isotropic models still have 15 `F_{p^6}`
  Richelot splittings.
- **H-magma.** Magma is present and replays Example 4.4 `2.zP`.
- **H-a4.** Appendix A.4 produces a level-2 theta-null on at least
  one named type `2+3` model over `F_{p^6}` with no zero coordinate.
- **H-img.** On each isotropic target, Algorithm 4.3 produces a
  principally polarised abelian surface whose moduli are a product
  `E1×E2` matching the Honda–Tate traces, or a smooth genus-2
  Jacobian `Jac(C′)`.
- **H-desc.** That image is defined over `F_p`.

## Bounds (frozen)

Isotropic targets: `p=11` `(−3,4)`, `(3,4)`; `p=13` `(1,6)`.
Symplectic controls: `p=13` `(−1,14)`, `(5,26)`.
Positive control: Example 4.4, `p=109`.
Rosenhain numberings: 120. Thomae `(Θ8/Θ0)⁴` variants: A, B, C.
A.4 / Riemann (4): first 32 reconstructed inverse-checked 16-tuples
in lex order. Magma absent is recorded, not skipped.

## Stop / success

Success: H-ctrl true and H-img true on a named isotropic model.
Stop allowed: H-img attempted false with the exact missing step named.
H-ctrl is not claimed from identities alone. A Dupont miss is not a
stop by itself.

## Seeds

`seeds.json`. Master = SHA-256(utf8 study_id). Exhaustive cells; PRNG
unused. The "first 32" cap is lex order, not a PRNG sample.

## Sources checked (KB)

KB unavailable (`scripts/research-kb`: no executable). Fallback:
eprint 2011/143 §5.1–5.2 / Example 4.4 / Appendix A.4, PR #7670
receipt `receipts/cosset_fp4.json` (`n_need_fp8=0`, `n_null_hits=0`),
`isogeny_algos/src/theta.rs` `fundamental_squares`.
