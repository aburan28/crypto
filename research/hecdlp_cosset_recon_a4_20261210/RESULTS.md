# Results — Appendix A.4 on a reconstructed Thomae 16-tuple of Example 4.4

Protocol v1, seeds in `seeds.json`. Producer run; receipt
`receipts/cosset_recon_a4.json`
(`7ada54a0649accd53b793053d678dcdb05cc08f718843cd05c72a830125b74d3`).
`[pcc:unverified]`. Toy primes only. Example 4.4 control `p=109`.

## Controls

| check | outcome |
|:--|:--|
| H-ylm Van Wamelen `v(a_k)` on Example 4.4 `P` | **holds** (5 roots in `F_p`) |
| Affine Rosenhain numberings of the odd quintic | 120 (`5·4·6`; `n_twist_fail=0`) |
| H-fp4 fourth roots in `F_{p^4}` of the 128 skipped cells | **holds** (`n_fp4=128`, `n_need_fp8=0`) |
| H-rosenhain §5.2 inverse recovers `(λ, μ, ν)` over `F_{p^4}` | **holds** (`n_rosenhain=92160`) |
| H-recon first 32 inverse-checked reconstructed 16-tuples handed to A.4 fill of `P` | **holds** (`n_recon=32`) |
| H-thomae 16-tuple even squares projective to `fundamental_squares` of published `(2:97:44:70)` | **false** (`n_null_hits=0`; Dupont match not required) |
| H-ctrl Example 4.4 affine double and image null | **false** |
| H-ctrl-double A.4 16-tuple Riemann (4) even projection matches `(100:23:71:98)` / `λ1³=93` | **false** (`n_p_hits=0`, `n_double_hits=0`) |
| H-ctrl identities (sample monomial `73`, swapped-double `×93=P`, Mumford order 3, `t∈ker F`) | holds |
| Lab `H∘S` doubling equals paper double or `P` | **false** (replay of PR #7660) |
| H-magma AVIsogenies Magma replay | **false** (`magma` not on `PATH`) |
| H-enum / H-pos / H-neg / H-theta2 | hold |
| H-a4 Appendix A.4 over `F_{p^6}` | **not reached** (H-ctrl false) |
| H-img Algorithm 4.3 image is `E1×E2` or `Jac(C′)` | **attempted, false** |
| H-desc | **false** (no image) |

The first 32 lex reconstructed inverse-checked Thomae 16-tuples were
handed to Appendix A.4 fill of Example 4.4 `P` (remaining-even signs
32 × `tsign` 32 × `csign` 2). None even-projects to published `P`.
Dupont match remains unused as a gate. `[pcc:unverified]`

## Frozen census (arm A)

| p | (t,s) | role | jac3 | iso | n_split | theta2 | img attempted | product | a4 |
|---:|:--|:--|---:|:--|---:|:--|:--|:--|:--|
| 11 | (−3, 4) | isotropic-target | 9 | yes | 15 | yes | **yes** | no | no |
| 11 | (3, 4) | isotropic-target | 9 | yes | 15 | yes | **yes** | no | no |
| 13 | (1, 6) | isotropic-target | 9 | yes | 15 | yes | **yes** | no | no |
| 13 | (−1, 14) | symplectic-control | 9 | no | 15 | yes | no | — | — |
| 13 | (5, 26) | symplectic-control | 9 | no | 15 | yes | no | — | — |

Missing step, named: reconstructed Thomae 16-tuples handed to A.4;
none even-project to published `P` (cap 32); Magma absent.
Honda–Tate split is not contradicted.

## What this does not say

- Not a HECDLP algorithm, not a cost, not a Jac-versus-rho ranking.
- Not genus 3. P2 remains the live g=3 isogeny lead.
- Does not claim the published Example 4.4 formulae are wrong.
- Does not claim Thomae is false: H-rosenhain, H-fp4, and H-recon hold.
  H-thomae is the comparison to this paper's published 4-tuple under
  Dupont `fundamental_squares`.

## Next discriminating step

AVIsogenies Magma replay of Example 4.4 `2.zP` (Magma absent here), or
Appendix A.4 on a named type `2+3` isotropic model over `F_{p^6}`
using the same reconstructed-Thomae null (no published-`P` match
required). Named obstruction:
`problems/cosset-robert-theta2-split-quintics.md`.

[pcc:unverified]
