# Results — Cosset–Robert Appendix A.4 (`Y_{l,m}` from Mumford)

Protocol v1, seeds in `seeds.json`. Producer run; receipt
`receipts/cosset_a4.json`
(`26f3edc1aba94e61a34ab45665f08e2f1d3946f4790934a0a5d1842daacf2e33`).
`[pcc:unverified]`. Toy primes only. Example 4.4 control `p=109`.

## Controls

| check | outcome |
|:--|:--|
| H-ylm Van Wamelen `v(a_k)` on Example 4.4 `P` | **holds** (5 roots in `F_p`, Mumford points on the curve) |
| H-ctrl Example 4.4 affine double and image null | **false** |
| H-ctrl-double A.4 16-tuple Riemann (4) even projection matches `(100:23:71:98)` / `λ1³=93` | **false** (`n_p_hits=0`, `n_double_hits=0`) |
| H-ctrl identities (sample monomial `73`, swapped-double `×93=P`, Mumford order 3, `t∈ker F`) | holds |
| Lab `H∘S` doubling equals paper double or `P` | **false** (replay of PR #7660) |
| H-magma AVIsogenies Magma replay | **false** (`magma` not on `PATH`) |
| H-enum / H-pos / H-neg / H-theta2 | hold |
| H-a4 Appendix A.4 over `F_{p^6}` | **not reached** (H-ctrl false) |
| H-img Algorithm 4.3 image is `E1×E2` or `Jac(C′)` | **attempted, false** |
| H-desc | **false** (no image) |

Example 4.4 quintic splits completely over `F_109` (5 `F_p` roots).
Mumford `P = (x²+53x+28, 29x)` gives two affine points on the curve.
Theorem A.1 `Y_{l,m}` identities hold on every numbering of those roots.
No Dupont 16-tuple built from those `t_A` and `f_A` of a remaining-even
square-root lift of `fundamental_squares` of the published null
even-projects to `(35:63:68:67)`. `[pcc:unverified]`

## Frozen census (arm A)

| p | (t,s) | role | jac3 | iso | n_split | theta2 | img attempted | product | a4 |
|---:|:--|:--|---:|:--|---:|:--|:--|:--|:--|
| 11 | (−3, 4) | isotropic-target | 9 | yes | 15 | yes | **yes** | no | no |
| 11 | (3, 4) | isotropic-target | 9 | yes | 15 | yes | **yes** | no | no |
| 13 | (1, 6) | isotropic-target | 9 | yes | 15 | yes | **yes** | no | no |
| 13 | (−1, 14) | symplectic-control | 9 | no | 15 | yes | no | — | — |
| 13 | (5, 26) | symplectic-control | 9 | no | 15 | yes | no | — | — |

Missing step, named: A.4 `Y_{l,m}` identities hold; no 16-tuple
even-projects to published `P` (`f_A`/Thomae numbering), or an
AVIsogenies Magma replay of Example 4.4 `2.zP` (Magma absent).
Honda–Tate split is not contradicted.

## What this does not say

- Not a HECDLP algorithm, not a cost, not a Jac-versus-rho ranking.
- Not genus 3. P2 remains the live g=3 isogeny lead.
- Does not claim the published Example 4.4 formulae are wrong.

## Next discriminating step

Thomae fourth-root theta constants of a Rosenhain model of Example 4.4
(so `f_A` is not taken from a pad of the published level-2 null), or
obtain Magma and replay AVIsogenies. Named obstruction:
`problems/cosset-robert-theta2-split-quintics.md`.

[pcc:unverified]
