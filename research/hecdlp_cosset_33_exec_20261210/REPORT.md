# Report — executable Cosset–Robert Algorithm 4.3 over `F_{p^6}`

Study `hecdlp_cosset_33_exec_20261210`. Protocol v1. `[pcc:unverified]`.

## What was asked

PR #7658 opened the level-2 theta gate over `F_{p^6}` (15 Richelot
splittings) on every named isotropic model, with an `F_p`-rational
order-9 kernel. Odd `(ℓ,ℓ)` remained unimplemented. This run attempts
Cosset–Robert Algorithm 4.3 (eprint 2011/143) with Example 4.4 as
H-ctrl, then the named panel.

## Outcome

H-enum, H-pos, H-neg, H-theta2, and the Example 4.4 *identities*
(sample monomial `73`, Mumford generators order 3, published
`t∈ker F`, `93` times the 1↔2-swapped double recovers `P`) hold.
H-ctrl (image null `(38:46:71:8)`) is **false**: laboratory
`ThetaDoubler` doubling is not Cosset-compatible on those 4-tuples.
H-img is **attempted** on all three isotropic targets and recorded
false. H-desc is false. Missing step: Riemann (4) affine differential
addition plus Mumford→level-2 theta (Appendix A.4) over `F_{p^6}`.

Receipt `receipts/cosset_33_exec.json`
(`3b6aca4fbfe825e823e77963d47e44ec3b03ffe7932e47d343da619de48b47d8`).

Honda–Tate split still holds.

## Visual

`figures/cosset_33_exec.svg` — gold = `(3,3)` attempted, no product
image; grey = symplectic control. `REPORT.pdf` carries the same table.
PNG was not rendered (`convert` / `rsvg-convert` absent).

## Sources checked (KB)

KB unavailable (`scripts/research-kb`: no executable; no MCP).
Fallback: Cosset–Robert eprint 2011/143 Algorithm 4.3 / Example 4.4
(cached extract), `isogeny_algos/src/theta.rs` `ThetaDoubler`,
PR #7658 RESULTS, `problems/cosset-robert-theta2-split-quintics.md`.

[pcc:unverified]
