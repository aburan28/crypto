# Protocol v1 — Cosset–Robert Riemann (4) affine DiffAdd

Frozen before the run. Policy `isogeny-labs/experiment-seeds/v1`.
Study id `hecdlp_cosset_diffadd_20261210`. Every number `[pcc:unverified]`.

Authorized scope: public toy primes `p ∈ {5,7,11,13}` plus the published
Cosset–Robert Example 4.4 control `p=109` (eprint 2011/143, not a
cryptographic target). No operational curve, wallet, or third-party key.
Follow-up to PR #7660 (Algorithm 4.3 implemented; laboratory
`ThetaDoubler` doubling is not Cosset-compatible). Not a discrete-log
solver, not a Jac-versus-rho ranking, not genus 3.

## Question

PR #7660 recorded that `H(S(X)/H(S(null)))/null` on Example 4.4 `P`
returns `(6:43:13:42)`, not projective to the published affine double
`(100:23:71:98)` and not projective to `P`. Algorithm 4.3 therefore had
no affine 9-tuple. This run attempts the published missing step:

- Riemann relations (4) (eprint 2011/143, Corollary 3.2 special case):
  affine differential addition `DiffAdd(˜x, ˜y, ˜x−y)` in level 2,
  as used by AVIsogenies. For doubling, `x=y=P` and `x−y=0`.
- Positive control: Example 4.4 `2.zP = λ1^4 (100,23,71,98)` and
  `λ1³=93`, then the ker-F sum yields image null `(38:46:71:8)`.
- If that control holds, convert Mumford of a named type `2+3` kernel
  generator to level-2 theta (Appendix A.4) over `F_{p^6}`, then run
  Algorithm 4.3.

This protocol does not invent a `(3,3)` map. If DiffAdd or Appendix A.4
cannot be completed in bound, `H-img` is attempted and recorded false
with the exact missing step. Stop is allowed.

## Formulae (fixed)

Level-2 theta 4-tuples. Paper numbering `Θ0,Θ1,Θ2,Θ3` versus laboratory
index `2 c1 + c2` (swap 1↔2). Characters `χ ∈ Ẑ(2)`. Equation (4):

```
(∑_t χ(t) θ_{i+t}(x+y) θ_{j+t}(x−y)) · (∑_t χ(t) θ_{k+t}(0) θ_{l+t}(0))
  = (∑_t χ(t) θ_{−i'+t}(y) θ_{j'+t}(y)) · (∑_t χ(t) θ_{k'+t}(x) θ_{l'+t}(x))
```

The g=2 n=2 specialization used by AVIsogenies is the Hadamard-product
form (Gaudry 2007 / Lubicz–Robert 2010): `H(x+y)_i H(x−y)_i` related to
`H(x)_i H(y)_i`, which is `S∘H` rather than the laboratory `H∘S`
duplication. Affine lifts are required; projective doubling is not
enough.

## Hypotheses

- **H-ctrl.** Example 4.4 DiffAdd of `P` with itself given the null
  point is affine-compatible with `2.zP = λ1^4 (100:23:71:98)` and
  `λ1³=93`, and Algorithm 4.3 on the resulting 9-tuple is projective
  to `(38:46:71:8)`.
- **H-enum.** Weil `#Jac(F_p)` equals enumerated `#Jac(F_p)` on every
  named model.
- **H-pos.** Each isotropic target still has isotropic `Jac[3](F_p)` of
  order 9.
- **H-neg.** Symplectic controls are not passed to Algorithm 4.3 as
  kernels.
- **H-theta2.** Named isotropic models still have 15 `F_{p^6}` Richelot
  splittings (replay of PR #7658 / #7660).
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
No `(5,5)`, no genus 3, no cryptographic size.

## Seeds

`seeds.json`. Master `SHA-256(utf8 study_id)`. Cells are exhaustive on
the named models; the PRNG is unused. Holdout: symplectic `p=13`
`(5,26)`.

## Stop / success

Stop if `H-enum` fails, if `#Jac[3]` is not a power of 3, or if a
completed DiffAdd on Example 4.4 disagrees with both the published
double and `P`. Success is a recorded true/false for each hypothesis.
A negative or in-bound implementation stop is a valid outcome.
`H-img` is attempted.
