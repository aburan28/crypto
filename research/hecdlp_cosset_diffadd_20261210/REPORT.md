# Cosset–Robert Riemann (4) DiffAdd over `F_{p^6}`

Study `hecdlp_cosset_diffadd_20261210`. Follow-up to PR #7660.
`[pcc:unverified]`. Authorized toy primes plus Example 4.4 (`p=109`).

## What was measured

The published missing step after PR #7660: affine differential addition
from Riemann relations (4) (eprint 2011/143), then Algorithm 4.3 on the
affine 9-tuple, then Appendix A.4 on a named type `2+3` model.

## Outcome

H-enum, H-pos, H-neg, H-theta2 hold. H-ctrl identities hold. H-ctrl
(Example 4.4 affine double and image null) is **false**. Laboratory
`H∘S` doubling still disagrees. The AVIsogenies Hadamard-product form
`H(H(x).*H(y)./H(x−y))` is defined on Example 4.4 `P` and returns
`(52:17:9:69)`, not projective to `(100:23:71:98)` or to `P`. Four
named scalings of that form hit nothing. A char-2 linear system for
equation (4) returns no solution. Algorithm 4.3 on the product-form
9-tuple returns `(93:35:70:83)`, not `(38:46:71:8)`. H-a4 is not
reached. H-img is attempted and recorded false. H-desc is false.
Missing step: a DiffAdd that replays `λ1^4(100:23:71:98)`, then A.4
over `F_{p^6}`.

Receipt `receipts/cosset_diffadd.json`
SHA-256 `a0319594eeb236df32a59b4fd7fee47bc5df9abe9af12412b34eeb7ecdc90ee4`.
PNG not rendered (`convert` absent). SVG+PDF committed.

## Sources checked (KB)

KB unavailable (`scripts/research-kb` / MCP). Fallback: eprint 2011/143
equation (4) / Algorithm 4.3 / Example 4.4 / Appendix A.4, AVIsogenies
DiffAdd (Gaudry 2007 / Lubicz–Robert 2010 Hadamard product),
`isogeny_algos/src/theta.rs`, PR #7660.

Honda–Tate split is not contradicted. Not a HECDLP solver, not a
Jac-versus-rho ranking, not genus 3.

[pcc:unverified]
