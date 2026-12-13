# Report — Thomae fourth-root constants of a Rosenhain model of Example 4.4

Study `hecdlp_cosset_thomae_20261210`. Protocol v1. `[pcc:unverified]`.

## Question

PR #7666 recovered Van Wamelen `Y_{l,m}` on Cosset–Robert Example 4.4
but no Dupont 16-tuple even-projected to published `P`, because `f_A`
was taken from a pad of the published level-2 4-tuple. This run puts
the odd quintic in affine Rosenhain form, evaluates Thomae fourth
powers over `F_{p²}`, and asks whether any reconstructed even-square
16-tuple is projective to `fundamental_squares` of published
`(2:97:44:70)`.

## Method

Native Rust crate. Affine Rosenhain: for each ordered pair of distinct
finite roots `(a0, a1)`, `φ(x)=(x−a0)/(a1−a0)` and the remaining three
roots permute as `(λ, μ, ν)` (bound 120). Thomae §5.1 ratios for
`Θ1, Θ2, Θ4, Θ8` with `Θ0=1`; three frozen OCR readings of
`(Θ8/Θ0)⁴`. Nested square roots in `F_{p²}`; 256 fourth-root tuples
when all four ratios are quadratic residues. Remaining even squares
from the §5.2 inverse (homogeneous of degree one). Inverse check is
H-rosenhain. Comparison to `fundamental_squares` of the published
null is H-thomae. A.4 `Y_{l,m}` and Riemann (4) run only after a
null hit. Magma is recorded false if absent.

Seeds: master
`a70b5815de3e19636860feaa37767e48174dc67e4c36f7f700d642a3eada9ee1`.
Exhaustive cells; PRNG unused.

## Outcome

Receipt `receipts/cosset_thomae.json`
(`e5b2395b812c0a888412c4f3f92bea0d1213b039edbbc079a3acde082f11264a`).

- `n_numberings=120`, `n_twist_fail=0`, `n_qr=232`, `n_need_fp4=128`.
- H-rosenhain **true** (`n_rosenhain=59392`).
- H-thomae **false** (`n_null_hits=0`).
- H-ctrl **false**; `n_p_hits=0`, `n_double_hits=0`.
- H-magma **false**. H-img **attempted, false**. H-a4 not reached.

The Thomae reconstruction is internally consistent on Example 4.4 and
does not match this paper's published level-2 null under Dupont
`fundamental_squares`. Honda–Tate split is not contradicted. Not a
DLP solver.

## Sources checked (KB)

KB unavailable (`scripts/research-kb`: no executable). Fallback:
eprint 2011/143 §5.1–5.2 / Example 4.4 / Theorem A.1, Dupont numbering
Appendix A.1, PR #7666 receipt `receipts/cosset_a4.json`,
`isogeny_algos/src/theta.rs` `fundamental_squares`.

## Visuals

`figures/cosset_thomae.svg` and `REPORT.pdf`. PNG not rendered
(`convert` / `rsvg-convert` absent).

[pcc:unverified]
