# Results — Thomae fourth-root constants of a Rosenhain model of Example 4.4

Protocol v1, seeds in `seeds.json`. Producer run; receipt
`receipts/cosset_thomae.json`
(`e5b2395b812c0a888412c4f3f92bea0d1213b039edbbc079a3acde082f11264a`).
`[pcc:unverified]`. Toy primes only. Example 4.4 control `p=109`.

## Controls

| check | outcome |
|:--|:--|
| H-ylm Van Wamelen `v(a_k)` on Example 4.4 `P` | **holds** (5 roots in `F_p`, Mumford points on the curve) |
| Affine Rosenhain numberings of the odd quintic | 120 (`5·4·6`; `n_twist_fail=0`) |
| Thomae fourth-powers QR in `F_{p²}` | `n_qr=232`; `n_need_fp4=128` (named, not implemented) |
| H-rosenhain §5.2 inverse recovers `(λ, μ, ν)` | **holds** (`n_rosenhain=59392`) |
| H-thomae 16-tuple even squares projective to `fundamental_squares` of published `(2:97:44:70)` | **false** (`n_null_hits=0`) |
| H-ctrl Example 4.4 affine double and image null | **false** |
| H-ctrl-double A.4 16-tuple Riemann (4) even projection matches `(100:23:71:98)` / `λ1³=93` | **false** (`n_p_hits=0`, `n_double_hits=0`) |
| H-ctrl identities (sample monomial `73`, swapped-double `×93=P`, Mumford order 3, `t∈ker F`) | holds |
| Lab `H∘S` doubling equals paper double or `P` | **false** (replay of PR #7660) |
| H-magma AVIsogenies Magma replay | **false** (`magma` not on `PATH`) |
| H-enum / H-pos / H-neg / H-theta2 | hold |
| H-a4 Appendix A.4 over `F_{p^6}` | **not reached** (H-ctrl false) |
| H-img Algorithm 4.3 image is `E1×E2` or `Jac(C′)` | **attempted, false** |
| H-desc | **false** (no image) |

Example 4.4 is an odd quintic: five finite `F_p` Weierstrass points
plus `∞`. Affine `φ(x)=(x−a0)/(a1−a0)` enumerates 120 Rosenhain models.
Thomae §5.1 fourth powers with three frozen OCR readings of
`(Θ8/Θ0)⁴` (A/B/C) reconstruct remaining even squares from the §5.2
inverse. That inverse recovers `(λ, μ, ν)` on 59392 tuples. None of
those 16-tuples is projective on even Dupont indices to
`fundamental_squares` of the published level-2 null. `[pcc:unverified]`

## Frozen census (arm A)

| p | (t,s) | role | jac3 | iso | n_split | theta2 | img attempted | product | a4 |
|---:|:--|:--|---:|:--|---:|:--|:--|:--|:--|
| 11 | (−3, 4) | isotropic-target | 9 | yes | 15 | yes | **yes** | no | no |
| 11 | (3, 4) | isotropic-target | 9 | yes | 15 | yes | **yes** | no | no |
| 13 | (1, 6) | isotropic-target | 9 | yes | 15 | yes | **yes** | no | no |
| 13 | (−1, 14) | symplectic-control | 9 | no | 15 | yes | no | — | — |
| 13 | (5, 26) | symplectic-control | 9 | no | 15 | yes | no | — | — |

Missing step, named: Thomae Rosenhain inverse holds; no 16-tuple
squares match `fundamental_squares` of the published null; 128
numberings need fourth roots in `F_{p⁴}` (named, not implemented);
Magma absent. Honda–Tate split is not contradicted.

## What this does not say

- Not a HECDLP algorithm, not a cost, not a Jac-versus-rho ranking.
- Not genus 3. P2 remains the live g=3 isogeny lead.
- Does not claim the published Example 4.4 formulae are wrong.
- Does not claim Thomae is false: H-rosenhain holds. H-thomae is the
  comparison to this paper's published 4-tuple under Dupont
  `fundamental_squares`.

## Next discriminating step

AVIsogenies Magma replay of Example 4.4 `2.zP` (Magma absent here), or
Thomae fourth roots in `F_{p⁴}` for the 128 skipped numberings, then
A.4 on a named type `2+3` model over `F_{p^6}`. Named obstruction:
`problems/cosset-robert-theta2-split-quintics.md`.

[pcc:unverified]
