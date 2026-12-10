# Results — Cosset–Robert level-4 Riemann (4) DiffAdd

Protocol v1, seeds in `seeds.json`. Producer run; receipt
`receipts/cosset_level4.json`
(`537d9ff4ea4bb9cea936aea527a232a9ac452e7e09b33b0ddcd8dffb64ae8a04`).
`[pcc:unverified]`. Toy primes only. Example 4.4 control `p=109`.

## Controls

| check | outcome |
|:--|:--|
| H-ctrl Example 4.4 affine double and image null | **false** |
| H-ctrl-double level-4 Riemann (4) even projection matches `(100:23:71:98)` / `λ1³=93` | **false** (`level4_double_hits=[]`) |
| H-ctrl identities (sample monomial `73`, swapped-double `×93=P`, Mumford order 3, `t∈ker F`) | holds |
| Lab `H∘S` doubling equals paper double or `P` | **false** (replay of PR #7660) |
| Odd `fundamental_squares` of the published null vanish | holds |
| H-magma AVIsogenies Magma replay | **false** (`magma` not on `PATH`) |
| H-enum / H-pos / H-neg / H-theta2 | hold |
| H-a4 Appendix A.4 over `F_{p^6}` | **not reached** (H-ctrl false) |
| H-img Algorithm 4.3 image is `E1×E2` or `Jac(C′)` | **attempted, false** |
| H-desc | **false** (no image) |

Named lifts of Example 4.4 4-tuples to 16-tuples: Dupont pad, even-lattice
pad, and all 64 remaining-even square-root sign patterns of
`fundamental_squares` (raw and `/4`), with odds of the null set to 0.
No lift produced a Riemann (4) double whose even projection matched
the published affine `2.zP`. `[pcc:unverified]`

## Frozen census (arm A)

| p | (t,s) | role | jac3 | iso | n_split | theta2 | img attempted | product | a4 |
|---:|:--|:--|---:|:--|---:|:--|:--|:--|:--|
| 11 | (−3, 4) | isotropic-target | 9 | yes | 15 | yes | **yes** | no | no |
| 11 | (3, 4) | isotropic-target | 9 | yes | 15 | yes | **yes** | no | no |
| 13 | (1, 6) | isotropic-target | 9 | yes | 15 | yes | **yes** | no | no |
| 13 | (−1, 14) | symplectic-control | 9 | no | 15 | yes | no | — | — |
| 13 | (5, 26) | symplectic-control | 9 | no | 15 | yes | no | — | — |

Missing step, named: AVIsogenies Magma replay of Example 4.4 `2.zP`
(Magma absent in this runtime) or a complete Mumford→level-4 conversion
(Appendix A.4, Van Wamelen `Y_{l,m}`) over `F_{p^6}`. Honda–Tate split
is not contradicted.

## What this does not say

- Not a HECDLP algorithm, not a cost, not a Jac-versus-rho ranking.
- Not genus 3. P2 remains the live g=3 isogeny lead.
- Does not claim the published Example 4.4 formulae are wrong.

## Next discriminating step

Complete Appendix A.4 (`Y_{l,m}` from Mumford of Example 4.4 `P`) so
the 16-tuple is taken from the published conversion rather than from
square-root lifts of `fundamental_squares`, or obtain Magma and replay
AVIsogenies. Named obstruction:
`problems/cosset-robert-theta2-split-quintics.md`.

[pcc:unverified]
