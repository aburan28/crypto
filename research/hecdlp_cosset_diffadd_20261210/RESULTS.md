# Results — Cosset–Robert Riemann (4) affine DiffAdd

Protocol v1, seeds in `seeds.json`. Producer run; receipt
`receipts/cosset_diffadd.json`
(`a0319594eeb236df32a59b4fd7fee47bc5df9abe9af12412b34eeb7ecdc90ee4`).
`[pcc:unverified]`. Toy primes only. Example 4.4 control `p=109`.

## Controls

| check | outcome |
|:--|:--|
| H-ctrl Example 4.4 affine double and image null | **false** |
| H-ctrl-double AVIsogenies `H(Hx.*Hy./Hxm)` or Riemann (4) linear system matches `(100:23:71:98)` / `λ1³=93` | **false** |
| H-ctrl identities (sample monomial `73`, swapped-double `×93=P`, Mumford order 3, `t∈ker F`) | holds |
| Lab `H∘S` doubling equals paper double or `P` | **false** (replay of PR #7660) |
| Named Hadamard-product scalings (4 formulae) hit the paper double | **none** (`named_double_hits=[]`) |
| Riemann (4) linear system for `θ(2P)` | **None** (inconsistent or rank ≠ 3/4 under laboratory index) |
| H-enum / H-pos / H-neg / H-theta2 | hold |
| H-a4 Appendix A.4 over `F_{p^6}` | **not reached** (H-ctrl false) |
| H-img Algorithm 4.3 image is `E1×E2` or `Jac(C′)` | **attempted, false** |
| H-desc | **false** (no image) |

Hadamard-product DiffAdd of Example 4.4 `P` is defined and returns
`(52:17:9:69)` (lab and paper Hadamard agree). That 4-tuple is not
projective to `(100:23:71:98)`, to the 1↔2 swap, or to `P`. Algorithm
4.3 on the DiffAdd 9-tuple returns `(93:35:70:83)`, not
`(38:46:71:8)`. `[pcc:unverified]`

## Frozen census (arm A)

| p | (t,s) | role | jac3 | iso | n_split | theta2 | img attempted | product | a4 |
|---:|:--|:--|---:|:--|---:|:--|:--|:--|:--|
| 11 | (−3, 4) | isotropic-target | 9 | yes | 15 | yes | **yes** | no | no |
| 11 | (3, 4) | isotropic-target | 9 | yes | 15 | yes | **yes** | no | no |
| 13 | (1, 6) | isotropic-target | 9 | yes | 15 | yes | **yes** | no | no |
| 13 | (−1, 14) | symplectic-control | 9 | no | 15 | yes | no | — | — |
| 13 | (5, 26) | symplectic-control | 9 | no | 15 | yes | no | — | — |

Missing step, named: a DiffAdd whose affine output on Example 4.4 is
`λ1^4(100:23:71:98)` (the Hadamard-product form and the char-2
Riemann (4) linear system are not that map), then Appendix A.4 over
`F_{p^6}`. Honda–Tate split is not contradicted.

## What this does not say

- Not a HECDLP algorithm, not a cost, not a Jac-versus-rho ranking.
- Not genus 3. P2 remains the live g=3 isogeny lead.
- Does not claim the published Example 4.4 formulae are wrong.

## Next discriminating step

Level-4 theta (the paper introduces (4) “in level 4”) or an external
AVIsogenies replay of Example 4.4, so the affine scale is taken from
the published Magma package rather than a char-2 specialization.
Named obstruction: `problems/cosset-robert-theta2-split-quintics.md`.

[pcc:unverified]
