# Report — Appendix A.4 on a reconstructed Thomae 16-tuple of Example 4.4

Study `hecdlp_cosset_recon_a4_20261210`. Protocol v1. `[pcc:unverified]`.

## Question

PR #7670 reconstructed inverse-checked Thomae even-square 16-tuples in
`F_{p^4}` for all 120 affine Rosenhain models of Cosset–Robert
Example 4.4. None was projective to Dupont `fundamental_squares` of
published `(2:97:44:70)`. This run asks whether those reconstructed
tuples can still serve as a working level-4 null for Appendix A.4 and
Riemann (4), without a Dupont match gate.

## Method

Native Rust crate. Replay of PR #7670 Rosenhain/Thomae reconstruction
over `F_{p^4}`. A 16-tuple that inverse-checks is a reconstructed
null; it is not required to match `fundamental_squares` of the
published level-2 4-tuple. On the first 32 reconstructed nulls (lex
order: numbering, variant A/B/C, fourth-root tuple), remaining-even
signs, `tsign`, and `csign` feed A.4 `Y_{l,m}` fill of Example 4.4
`P`, even-project, and Riemann (4). Comparison to published `P` /
`2.zP` is recorded but does not skip A.4. Magma is recorded false if
absent. If H-ctrl holds, A.4 on a named type `2+3` model over
`F_{p^6}`; it did not.

Seeds: master
`6c58be84af82458ba259b46c7d8407138e4483c71a46eec952a057b5818acf16`.
Exhaustive cells; PRNG unused.

## Outcome

Receipt `receipts/cosset_recon_a4.json`
(`7ada54a0649accd53b793053d678dcdb05cc08f718843cd05c72a830125b74d3`).

- `n_numberings=120`, `n_twist_fail=0`, `n_qr=232`, `n_fp4=128`,
  `n_need_fp8=0`, `n_rosenhain=92160`.
- H-fp4 **true**. H-rosenhain **true**.
- H-recon **true** (`n_recon=32`).
- H-thomae **false** (`n_null_hits=0`).
- H-ctrl **false**; `n_p_hits=0`, `n_double_hits=0`.
- H-magma **false**. H-img **attempted, false**. H-a4 not reached.

The Dupont miss is no longer the stop. A.4 ran on 32 reconstructed
nulls and none even-projects to published `P`. Honda–Tate split is
not contradicted. Not a DLP solver.

## Sources checked (KB)

KB unavailable (`scripts/research-kb`: no executable). Fallback:
eprint 2011/143 Appendix A.4 and §5.1–5.2 / Example 4.4, PR #7670
receipt `receipts/cosset_fp4.json`
(`df6d0af6c6281ebf41b647f6a80aa206bea01c06a3f4d8f653516fdc22b203bb`),
`isogeny_algos/src/theta.rs` `fundamental_squares`.

## Visuals

`figures/cosset_recon_a4.svg` and `REPORT.pdf`. PNG not rendered
(`convert` / `rsvg-convert` absent).

[pcc:unverified]
