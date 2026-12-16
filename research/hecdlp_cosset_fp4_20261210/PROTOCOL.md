# Protocol v1 — Thomae fourth roots in `F_{p^4}` of Example 4.4 Rosenhain models

Frozen before the run. Policy `isogeny-labs/experiment-seeds/v1`.
Study id `hecdlp_cosset_fp4_20261210`. Every number `[pcc:unverified]`.

Authorized scope: public toy primes `p ∈ {5,7,11,13}` plus the published
Cosset–Robert Example 4.4 control `p=109` (eprint 2011/143, not a
cryptographic target). No operational curve, wallet, or third-party key.
Follow-up to PR #7669 (affine Thomae executable; H-rosenhain holds;
H-thomae false, `n_null_hits=0`; `n_need_fp4=128`; Magma absent).
Not a discrete-log solver, not a Jac-versus-rho ranking, not genus 3.

## Question

PR #7669 enumerated 120 affine Rosenhain models of Example 4.4 and
evaluated Thomae §5.1 fourth powers over `F_{p²}`. 232 numbering/variant
cells had fourth roots in `F_{p²}`; 128 did not (`need_fp4`). No
reconstructed even-square 16-tuple was projective to
`fundamental_squares` of published `(2:97:44:70)`.

This run adjoins a quadratic `F_{p^4} = F_{p²}[z]/(z²−δ)` with `δ` a
nonsquare in `F_{p²}`, and asks whether fourth roots of those 128
cells (and, as a replay, the 232) exist in `F_{p^4}` and whether any
reconstructed 16-tuple matches the published null.

- Replay the 120 affine Rosenhain models of PR #7669
  (`φ(x)=(x−a0)/(a1−a0)`, remaining three roots as `(λ,μ,ν)`).
- Thomae §5.1 ratios and three frozen OCR readings A/B/C of
  `(Θ8/Θ0)⁴` (same formulae as PR #7669).
- Nested square roots in `F_{p^4}` (Tonelli–Shanks). A ratio whose
  fourth roots are empty in `F_{p^4}` is counted as `need_fp8` and
  skipped (`F_{p^8}` named, not implemented).
- Reconstruct remaining even squares from the §5.2 inverse; inverse
  check is H-rosenhain. Comparison to `fundamental_squares` of
  published `(2:97:44:70)`, projective over `F_{p^4}`, is H-thomae.
- Map Mumford `P` through affine `φ` (`X=φ(x)`, `Y=y`) then twist `k`.
  A.4 `Y_{l,m}` then even-projects against published `P` only after a
  null hit. Riemann (4) only after even-projection filter, on at most
  the first 32 null hits.
- If Magma is on `PATH`, replay AVIsogenies on Example 4.4; otherwise
  record `H-magma` false.
- If H-ctrl holds, A.4 on a named type `2+3` model over `F_{p^6}`,
  then Algorithm 4.3.

This protocol does not invent a `(3,3)` map. If Thomae or the image
cannot be completed in bound, `H-img` is attempted and recorded false
with the exact missing step. Stop is allowed.

## Hypotheses

- **H-ctrl.** An A.4 16-tuple of Example 4.4 `P` built from an
  `F_{p^4}` Thomae null has Riemann (4) double whose even projection
  is affine-compatible with `2.zP = λ1^4 (100:23:71:98)` and
  `λ1³=93`, and Algorithm 4.3 on the resulting 9-tuple is projective
  to `(38:46:71:8)`.
- **H-thomae.** At least one Rosenhain numbering and fourth-root
  choice in `F_{p^4}` produces a 16-tuple whose even squares are
  projective over `F_{p^4}` to `fundamental_squares` of the published
  level-2 null.
- **H-fp4.** At least one of the 128 PR #7669 `need_fp4` cells has a
  fourth root in `F_{p^4}` for every Thomae ratio of that cell.
- **H-rosenhain.** For a Thomae 16-tuple, the §5.2 inverse recovers
  the same `(λ, μ, ν)`.
- **H-ylm.** Van Wamelen `v(a_k)` identities hold for Example 4.4 `P`
  on a complete splitting of `f` (replay of PR #7666 / #7669).
- **H-enum.** Weil `#Jac(F_p)` equals enumerated `#Jac(F_p)` on every
  named model.
- **H-pos.** Each isotropic target still has isotropic `Jac[3](F_p)`
  of order 9.
- **H-neg.** Symplectic controls are not passed to Algorithm 4.3 as
  kernels.
- **H-theta2.** Named isotropic models still have 15 `F_{p^6}`
  Richelot splittings (replay of PR #7658 / #7669).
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
Fourth-root tuples: up to 256 per numbering/variant whose four
ratios have fourth roots in `F_{p^4}`. Remaining-even signs: both
square roots of each reconstructed square (up to 2⁵). Riemann (4)
only after even-projection filter, first 32 null hits.
A numbering whose fourth powers are not QR in `F_{p^4}` is counted
as `need_fp8` and skipped.

## Stop / success

Success: H-ctrl true and H-img true on a named isotropic model.
Stop allowed: H-img attempted false with the exact missing step named.
H-ctrl is not claimed from identities alone.

## Seeds

`seeds.json`. Master = SHA-256(utf8 study_id). Exhaustive cells; PRNG
unused.

## Sources checked (KB)

KB unavailable (`scripts/research-kb`: no executable). Fallback:
eprint 2011/143 §5.1–5.2 / Example 4.4, PR #7669 receipt
`receipts/cosset_thomae.json` (`n_need_fp4=128`),
`isogeny_algos/src/theta.rs` `fundamental_squares`,
`research/hecdlp_fp2_2torsion_20261209` Tonelli–Shanks in `F_{p²}`.
