# Protocol v1 — Thomae fourth-root constants of a Rosenhain model of Example 4.4

Frozen before the run. Policy `isogeny-labs/experiment-seeds/v1`.
Study id `hecdlp_cosset_thomae_20261210`. Every number `[pcc:unverified]`.

Authorized scope: public toy primes `p ∈ {5,7,11,13}` plus the published
Cosset–Robert Example 4.4 control `p=109` (eprint 2011/143, not a
cryptographic target). No operational curve, wallet, or third-party key.
Follow-up to PR #7666 (Appendix A.4 `Y_{l,m}` identities hold;
`n_p_hits=0`; Magma absent). Not a discrete-log solver, not a
Jac-versus-rho ranking, not genus 3.

## Question

PR #7666 recovered Van Wamelen `Y_{l,m}` on Example 4.4 but no Dupont
16-tuple even-projected to published `P`, because `f_A` was taken from
a pad of the published level-2 4-tuple. This run attempts the named
missing step: put Example 4.4 in Rosenhain form, evaluate Thomae fourth
powers, extract roots for the level-4 theta-null, and rebuild A.4
16-tuples from that null (so `f_A` is not a pad).

- Factor Example 4.4 `f` over `F_p`. Five `F_p` roots (replay of PR #7666).
- Example 4.4 is an odd quintic, so `∞` is already a Weierstrass point
  (six Weierstrass points = five finite roots + `∞`). Rosenhain
  `y² = x(x−1)(x−λ)(x−μ)(x−ν)` keeps `∞` at `∞`. For every ordered pair
  of distinct finite roots `(a0, a1)`, the affine map
  `φ(x) = (x−a0)/(a1−a0)` sends `a0↦0`, `a1↦1`, and the remaining three
  roots to `(λ, μ, ν)` in all 6 orders. Bound: `5·4·6 = 120` Rosenhain
  models over `F_{109}`. (A finite root sent to `∞` would be a degree-6
  model, not this Rosenhain.)
- Thomae (eprint 2011/143 §5.1), ordering `{0, 1, λ, μ, ν}`:

```
(Θ4/Θ0)⁴ = μ / (λ ν)
(Θ1/Θ0)⁴ = μ (ν−1) (λ−1) / (λ ν (μ−1))
(Θ2/Θ0)⁴ = μ (λ−1) (ν−μ) / (λ (μ−1) (ν−λ))
```

  Three frozen readings of the OCR'd `(Θ8/Θ0)⁴` identity (the printed
  line duplicates a `μ`):

  - A (primary): `μ (ν−1) (λ−μ) / (λ ν (μ−1) (λ−ν))`
  - B: `μ (ν−1) (λ−μ) / (ν (μ−1) (λ−ν))`
  - C: `μ² (ν−1) (λ−μ) / (ν (μ−1) (λ−ν))`

- Fourth roots in `F_{p²}` (degree at most 4 for level-4; `F_{p²}` is
  the first working field). Two nested square roots; 4 roots per
  ratio; 4⁴ = 256 choices of `(Θ1, Θ2, Θ4, Θ8)` with `Θ0 = 1`.
- Reconstruct remaining even squares from the §5.2 inverse (homogeneous
  of degree one in the squares `s_i = Θ_i²`; the printed §5.1 products
  `Θ0² Θ2² Θ4² / ν` are degree three and are not used), odds of the
  null 0:

```
s6  = s0 s2 / (ν s4)
s12 = s0 s8 / (λ s4)
s3  = (ν−1) s4 s6 / s1
s9  = (λ−1) s4 s12 / s1
s15 = (s0 s3 − s1 s2) / s12
```

  Inverse (§5.2): `λ = Θ0² Θ8² / (Θ4² Θ12²)`,
  `μ = Θ8² Θ2² / (Θ12² Θ6²)`, `ν = Θ2² Θ0² / (Θ6² Θ4²)`.
- Compare those 16-tuple squares, projectively on even Dupont indices,
  to `fundamental_squares` of published `(2:97:44:70)`.
- Map Mumford `P` through affine `φ` (`X = φ(x)`, `Y = y`) onto the
  Rosenhain model, then a constant twist `k` so both points satisfy
  `Y² = X(X−1)(X−λ)(X−μ)(X−ν)`. Affine `φ` sends `∞↦∞`, so
  `√(a2−a1)` is 1. A.4 `Y_{l,m}` then even-projects against
  published `P` and Riemann (4) against `λ1⁴ (100:23:71:98)`.
- If Magma is on `PATH`, replay AVIsogenies on Example 4.4; otherwise
  record `H-magma` false.
- If that control holds, A.4 on a named type `2+3` model over
  `F_{p^6}`, then Algorithm 4.3.

This protocol does not invent a `(3,3)` map. If Thomae or the image
cannot be completed in bound, `H-img` is attempted and recorded false
with the exact missing step. Stop is allowed.

## Hypotheses

- **H-ctrl.** An A.4 16-tuple of Example 4.4 `P` built from a Thomae
  null has Riemann (4) double whose even projection is affine-compatible
  with `2.zP = λ1^4 (100:23:71:98)` and `λ1³=93`, and Algorithm 4.3 on
  the resulting 9-tuple is projective to `(38:46:71:8)`.
- **H-thomae.** At least one Rosenhain numbering and fourth-root choice
  produces a 16-tuple whose even squares are projective to
  `fundamental_squares` of the published level-2 null.
- **H-rosenhain.** For a Thomae 16-tuple, the §5.2 inverse recovers the
  same `(λ, μ, ν)`.
- **H-ylm.** Van Wamelen `v(a_k)` identities hold for Example 4.4 `P`
  on a complete splitting of `f` (replay of PR #7666).
- **H-enum.** Weil `#Jac(F_p)` equals enumerated `#Jac(F_p)` on every
  named model.
- **H-pos.** Each isotropic target still has isotropic `Jac[3](F_p)` of
  order 9.
- **H-neg.** Symplectic controls are not passed to Algorithm 4.3 as
  kernels.
- **H-theta2.** Named isotropic models still have 15 `F_{p^6}` Richelot
  splittings (replay of PR #7658 / #7660 / #7666).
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
Rosenhain numberings: 120. Thomae `(Θ8/Θ0)⁴` variants: A, B, C.
Fourth-root tuples: 256 per numbering whose four ratios are QR in
`F_{p²}`. Remaining-even signs: both square roots of each reconstructed
square (up to 2⁵). Riemann (4) only after even-projection filter.
A numbering whose fourth powers are not QR in `F_{p²}` is counted as
`need_fp4` and skipped (level-4 field degree at most 4; `F_{p⁴}` is
named, not implemented).

## Stop / success

Success: H-ctrl true and H-img true on a named isotropic model.
Stop allowed: H-img attempted false with the exact missing step named.
H-ctrl is not claimed from identities alone.

## Seeds

`seeds.json`. Master = SHA-256(utf8 study_id). Exhaustive cells; PRNG
unused.

## Sources checked (KB)

KB unavailable (`scripts/research-kb`: no executable). Fallback:
eprint 2011/143 §5.1–5.2 / Example 4.4 / Theorem A.1, Dupont numbering
Appendix A.1, PR #7666 receipt `receipts/cosset_a4.json`,
`isogeny_algos/src/theta.rs` `fundamental_squares` / `rosenhain`.
