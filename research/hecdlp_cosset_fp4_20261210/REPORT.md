# Report — Thomae fourth roots in `F_{p^4}` of Example 4.4 Rosenhain models

Study `hecdlp_cosset_fp4_20261210`. Protocol v1. `[pcc:unverified]`.

## Question

PR #7669 enumerated 120 affine Rosenhain models of Cosset–Robert
Example 4.4 and evaluated Thomae §5.1 fourth powers over `F_{p²}`.
232 numbering/variant cells had fourth roots in `F_{p²}`; 128 did
not. No reconstructed even-square 16-tuple was projective to
`fundamental_squares` of published `(2:97:44:70)`. This run adjoins
`F_{p^4}=F_{p²}[z]/(z²−δ)` with `δ` a nonsquare in `F_{p²}` and asks
whether those 128 cells have fourth roots in `F_{p^4}` and whether
any reconstructed 16-tuple then matches the published null.

## Method

Native Rust crate. Affine Rosenhain: for each ordered pair of distinct
finite roots `(a0, a1)`, `φ(x)=(x−a0)/(a1−a0)` and the remaining three
roots permute as `(λ, μ, ν)` (bound 120). Thomae §5.1 ratios for
`Θ1, Θ2, Θ4, Θ8` with `Θ0=1`; three frozen OCR readings of
`(Θ8/Θ0)⁴`. Nested square roots in `F_{p²}` when they exist; otherwise
Tonelli–Shanks in `F_{p^4}` (`s` updated each outer iteration). A
ratio empty in `F_{p^4}` is counted as `need_fp8` and skipped.
Remaining even squares from the §5.2 inverse. Inverse check is
H-rosenhain. Comparison to `fundamental_squares` of the published
null, projective over `F_{p^4}`, is H-thomae. A.4 `Y_{l,m}` and
Riemann (4) run only after a null hit. Magma is recorded false if
absent.

Seeds: master
`2b3220faacc1806558828568d8755381a8a263276026912c7897ec78fb3cf29b`.
Exhaustive cells; PRNG unused.

## Outcome

Receipt `receipts/cosset_fp4.json`
(`df6d0af6c6281ebf41b647f6a80aa206bea01c06a3f4d8f653516fdc22b203bb`).

- `n_numberings=120`, `n_twist_fail=0`, `n_qr=232`, `n_fp4=128`,
  `n_need_fp8=0`.
- H-fp4 **true**.
- H-rosenhain **true** (`n_rosenhain=92160`).
- H-thomae **false** (`n_null_hits=0`).
- H-ctrl **false**; `n_p_hits=0`, `n_double_hits=0`.
- H-magma **false**. H-img **attempted, false**. H-a4 not reached.

Fourth roots of every skipped PR #7669 cell exist in `F_{p^4}`. The
Thomae reconstruction remains internally consistent and still does
not match this paper's published level-2 null under Dupont
`fundamental_squares`. Honda–Tate split is not contradicted. Not a
DLP solver.

## Sources checked (KB)

KB unavailable (`scripts/research-kb`: no executable). Fallback:
eprint 2011/143 §5.1–5.2 / Example 4.4, PR #7669 receipt
`receipts/cosset_thomae.json` (`n_need_fp4=128`),
`isogeny_algos/src/theta.rs` `fundamental_squares`,
`research/hecdlp_fp2_2torsion_20261209` Tonelli–Shanks in `F_{p²}`.

## Visuals

`figures/cosset_fp4.svg` and `REPORT.pdf`. PNG not rendered
(`convert` / `rsvg-convert` absent).

[pcc:unverified]
