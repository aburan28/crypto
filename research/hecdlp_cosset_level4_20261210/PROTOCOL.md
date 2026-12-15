# Protocol v1 — Cosset–Robert level-4 Riemann (4) DiffAdd

Frozen before the run. Policy `isogeny-labs/experiment-seeds/v1`.
Study id `hecdlp_cosset_level4_20261210`. Every number `[pcc:unverified]`.

Authorized scope: public toy primes `p ∈ {5,7,11,13}` plus the published
Cosset–Robert Example 4.4 control `p=109` (eprint 2011/143, not a
cryptographic target). No operational curve, wallet, or third-party key.
Follow-up to PR #7663 (Hadamard-product DiffAdd of Example 4.4 `P` is
`(52:17:9:69)`, not the published affine double; char-2 Riemann (4)
linear system empty). Not a discrete-log solver, not a Jac-versus-rho
ranking, not genus 3.

## Question

PR #7663 recorded that the level-2 Hadamard-product form and a char-2
specialisation of equation (4) do not replay Example 4.4 `2.zP`. The
paper introduces (4) with “Assume we are in level 4” (16 Dupont
coordinates, eprint 2011/143 Appendix A.1). This run attempts that
missing step:

- Riemann relations (4) with `n=4`, `g=2`: 16 unknowns, 2-torsion
  `t ∈ {0, n/2}^2`, characters of `(Z/2Z)^2`.
- Named lifts of the published level-2 4-tuples to 16-tuples:
  Dupont pad (first four coords, rest 0), even-lattice pad, and
  square-root lifts of `fundamental_squares` (duplication
  `∑_c (-1)^{b·c} n_c n_{c+a}`) with odds of the null set to 0.
- If Magma is on `PATH`, replay AVIsogenies on Example 4.4; otherwise
  record `H-magma` false.
- Positive control: Example 4.4 even projection of `θ(2P)` is
  projective to `λ1^4 (100,23,71,98)` and `λ1³=93`, then Algorithm 4.3
  yields image null `(38:46:71:8)`.
- If that control holds, convert Mumford of a named type `2+3` kernel
  generator to level-2 theta (Appendix A.4) over `F_{p^6}`, then run
  Algorithm 4.3.

This protocol does not invent a `(3,3)` map. If the level-4 DiffAdd or
Appendix A.4 cannot be completed in bound, `H-img` is attempted and
recorded false with the exact missing step. Stop is allowed.

## Formulae (fixed)

Level-4 theta 16-tuples, Dupont numbering `Θ0…Θ15` (Appendix A.1).
Equation (4) with `n=4`. Even characteristics
`{0,1,2,3,4,6,8,9,12,15}`; odd `{5,7,10,11,13,14}` vanish at the null
point of a hyperelliptic Jacobian. The laboratory duplication
`fundamental_squares` (`isogeny_algos/src/theta.rs`) produces the 16
quadratic forms used for the square-root lift. Level-2 projection is
the first four Dupont coordinates `(Θ0:Θ1:Θ2:Θ3)`.

## Hypotheses

- **H-ctrl.** A named level-4 lift of Example 4.4 `P` has Riemann (4)
  double whose even projection is affine-compatible with
  `2.zP = λ1^4 (100:23:71:98)` and `λ1³=93`, and Algorithm 4.3 on the
  resulting 9-tuple is projective to `(38:46:71:8)`.
- **H-enum.** Weil `#Jac(F_p)` equals enumerated `#Jac(F_p)` on every
  named model.
- **H-pos.** Each isotropic target still has isotropic `Jac[3](F_p)` of
  order 9.
- **H-neg.** Symplectic controls are not passed to Algorithm 4.3 as
  kernels.
- **H-theta2.** Named isotropic models still have 15 `F_{p^6}` Richelot
  splittings (replay of PR #7658 / #7660 / #7663).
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
Square-root search: all 64 sign patterns of the six remaining even
null coordinates with odds 0 and `Θ0…Θ3` fixed; all 64 sign patterns
of the six remaining even coordinates of `P` with `Θ0…Θ3` fixed and
odds from the lex-first square root of `fundamental_squares(P)`; plus
the two named zero-pads. No `(5,5)`, no genus 3, no cryptographic size.

## Seeds

`seeds.json`. Master `SHA-256(utf8 study_id)`. Cells are exhaustive on
the named models; the PRNG is unused. Holdout: symplectic `p=13`
`(5,26)`.

## Stop / success

Stop if `H-enum` fails, if `#Jac[3]` is not a power of 3, or if a
completed level-4 DiffAdd on Example 4.4 disagrees with both the
published double and `P`. Success is a recorded true/false for each
hypothesis. A negative or in-bound implementation stop is a valid
outcome. `H-img` is attempted.
