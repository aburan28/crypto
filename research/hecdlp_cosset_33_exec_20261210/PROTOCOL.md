# Protocol v1 — executable Cosset–Robert `(3,3)` over `F_{p^6}`

Frozen before the run. Policy `isogeny-labs/experiment-seeds/v1`.
Study id `hecdlp_cosset_33_exec_20261210`. Every number `[pcc:unverified]`.

Authorized scope: public toy primes `p ∈ {5,7,11,13}` plus the published
Cosset–Robert Example 4.4 control `p=109` (eprint 2011/143, not a
cryptographic target). No operational curve, wallet, or third-party key.
Follow-up to PR #7658 (theta2 gate opens over `F_{p^6}`). Not a
discrete-log solver, not a Jac-versus-rho ranking, not genus 3.

## Question

PR #7658 recorded 15 `F_{p^6}` Richelot splittings on every named model
(`#Jac[2](F_{p^6})=16`) and an `F_p`-rational isotropic kernel of order 9.
Odd `(ℓ,ℓ)` remained unimplemented. This run attempts the published map:

- Cosset–Robert Algorithm 4.3 (g=2, n=2, `ℓ=3`, matrix `F` for
  `3=0²+1²+1²+1²`) on a named isotropic kernel, after Mumford→level-2
  theta conversion (paper §5 / Appendix A).
- Image reconstructed from the codomain theta-null (Rosenhain / even
  theta squares). Product polarisation iff `split_j` sees exactly one
  vanishing even theta constant.
- Descent: image Rosenhain (or Igusa) lies in `F_p`.

The published Example 4.4 over `F_{109}` is the positive control for the
formulae: image theta-null `(38:46:71:8)` and curve `y²=x⁶+108`.

## Formulae (fixed)

Level-2 theta 4-tuples as in Cosset–Robert §A.1 / laboratory `Th=[E;4]`.
Affine doubling recovers `λ^ℓ` from `2P=−P` on order-3 points (Example
4.4: `λ1³=93`). Kernel of `F` is summed in `F_p[λ1,λ2,λ12]/(λi³=αi)`.
Mumford conversion uses `u(a_k)=t_k²/t_∅²` on Weierstrass roots; for
type `2+3` those roots live in `F_{p^6}`.

This protocol does not invent a `(3,3)` map. If Algorithm 4.3 or the
Mumford conversion cannot be completed in bound, `H-img` is attempted
and recorded false with the exact missing step. Stop is allowed.

## Hypotheses

- **H-ctrl.** Example 4.4 replays: image null projectively
  `(38:46:71:8)`.
- **H-enum.** Weil `#Jac(F_p)` equals enumerated `#Jac(F_p)` on every
  named model.
- **H-pos.** Each isotropic target still has isotropic `Jac[3](F_p)` of
  order 9.
- **H-neg.** Symplectic controls are not passed to Algorithm 4.3 as
  kernels.
- **H-theta2.** Named isotropic models still have 15 `F_{p^6}` Richelot
  splittings (replay of PR #7658).
- **H-img.** On each isotropic target, Algorithm 4.3 produces a
  principally polarised abelian surface whose moduli are a product
  `E1×E2` matching the Honda–Tate traces, or a smooth genus-2 Jacobian
  `Jac(C′)`.
- **H-desc.** That image is defined over `F_p`.

## Bounds (frozen)

Isotropic targets: `p=11` `(−3,4)`, `(3,4)`; `p=13` `(1,6)`.
Symplectic controls: `p=13` `(−1,14)`, `(5,26)`.
Positive control: Example 4.4, `p=109`.
No `(5,5)`, no genus 3, no cryptographic size.

## Seeds

`seeds.json`. Master `SHA-256(utf8 study_id)`. Cells are exhaustive on
the named models; the PRNG is unused. Holdout: symplectic `p=13`
`(5,26)`.

## Stop / success

Stop if `H-enum` fails, if `#Jac[3]` is not a power of 3, or if Example
4.4 disagrees with the published null. Success is a recorded true/false
for each hypothesis. A negative or in-bound implementation stop is a
valid outcome. `H-img` is attempted.
