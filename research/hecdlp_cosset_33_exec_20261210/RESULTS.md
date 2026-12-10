# Results — executable Cosset–Robert Algorithm 4.3 over `F_{p^6}`

Protocol v1, seeds in `seeds.json`. Producer run; receipt
`receipts/cosset_33_exec.json`
(`3b6aca4fbfe825e823e77963d47e44ec3b03ffe7932e47d343da619de48b47d8`).
`[pcc:unverified]`. Toy primes only. Example 4.4 control `p=109`.

## Controls

| check | outcome |
|:--|:--|
| H-ctrl Example 4.4 image null `(38:46:71:8)` | **false** — not replayed |
| H-ctrl identities (sample monomial `87·27·43≡73`, `93·(100:71:23:98)=P`, Mumford generators order 3, published `t∈ker F`) | holds |
| Lab `ThetaDoubler` affine double equals paper `(100:23:71:98)` or `P` | **false** |
| H-enum Weil `#Jac(F_p)` equals enumerated `#Jac` | holds |
| H-pos isotropic targets `Jac[3](F_p)` order 9, rank 2, isotropic | holds |
| H-neg symplectic controls rank 2 and not isotropic | holds |
| H-theta2 15 `F_{p^6}` Richelot splittings | holds |
| H-img Algorithm 4.3 image is `E1×E2` or `Jac(C′)` | **attempted, false** |
| H-desc that image is defined over `F_p` | **false** (no image) |

## Frozen census (arm A)

| p | (t,s) | role | #Jac | jac3 | iso | n_split | theta2 | img attempted | product |
|---:|:--|:--|---:|---:|:--|---:|:--|:--|:--|
| 11 | (−3, 4) | isotropic-target | 162 | 9 | yes | 15 | yes | **yes** | no |
| 11 | (3, 4) | isotropic-target | 90 | 9 | yes | 15 | yes | **yes** | no |
| 13 | (1, 6) | isotropic-target | 162 | 9 | yes | 15 | yes | **yes** | no |
| 13 | (−1, 14) | symplectic-control | 198 | 9 | no | 15 | yes | no | — |
| 13 | (5, 26) | symplectic-control | 126 | 9 | no | 15 | yes | no | — |

Cells are exhaustive; the PRNG is unused. Algorithm 4.3 (ker-F sum,
`F` for `3=0²+1²+1²+1²`) is implemented. It was not fed an affine
9-tuple of Example 4.4 or of a named model.

Missing step, named: **Riemann (4) affine differential addition** and
**Mumford→level-2 theta (Cosset–Robert Appendix A.4)** over `F_{p^6}`.
Laboratory doubling of Example 4.4 `P=(35:63:68:67)` on null
`(2:97:44:70)` returns `(6:43:13:42)`, not projective to the published
`(100:23:71:98)` and not projective to `P`. Protocol stop is allowed.

Honda–Tate split is not contradicted.

## What this does not say

- Not a HECDLP algorithm, not a cost, not a Jac-versus-rho ranking.
- Not genus 3. P2 remains the live g=3 isogeny lead.
- Does not construct a `(3,3)` image or a Gal-descended product
  polarisation.
- Does not claim the published Example 4.4 formulae are wrong; it
  records that the laboratory level-2 convention does not execute them.

## Next discriminating step

A Cosset-compatible affine differential addition (Riemann (4) / AVIsogenies
`DiffAdd`) that reproduces Example 4.4 `2.zP=λ1⁴(100:23:71:98)` and
`λ1³=93`, then the ker-F sum to `(38:46:71:8)`, then Appendix A.4 on a
named type `2+3` model over `F_{p^6}`. Named obstruction:
`problems/cosset-robert-theta2-split-quintics.md`.

[pcc:unverified]
