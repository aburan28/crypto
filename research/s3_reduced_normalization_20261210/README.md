# Reduced-S₃ normalization for the Kummer m=2 tower — study index

Fixes the broken S₃ measurement of PR #7622 (prime-field IC loop): the
elimination form `f_elim` carries the double-diagonal component `(x₂−x₁)²`
beyond the reduced S₃, and the frozen rank function overcounts at saturation.
This study identifies and verifies the reduced-S₃ normalization
`f_red = (a−e₂)² − 4·e₁·(e₃+b)` over F₁₇ and re-measures D_sol on the
reduced system on the frozen script's grid. All numbers `[pcc:unverified]`;
toy tier; local host only.

- [NOTES.md](NOTES.md): derivation of the normalization for the exact tower
  object, the sign/branch convention, the exact factorization
  `f_elim = (x₂−x₁)²·f_red`, why the naive candidate `e₂−a` failed
  (`e₂−a = −2mc`: horizontal or origin-passing lines only), and the rank-bug
  diagnosis.
- [RESULTS.md](RESULTS.md): re-measurement. D_sol (rank = K² threshold):
  f_red = 6 (t=2), none (t=3), none (t=4); corrected f_elim = none at every
  t; the frozen 5/10/>12 are withdrawn (5 and 10 are rank-overcount
  artifacts). No t-dependent D_sol growth survives; the gap card A4/H_T
  stays open.
- [REPORT.md](REPORT.md): run report (scope, findings, classification
  `accounting`, sources checked incl. the KB receipt, reproduction).
- [LEAN_STATUS.md](LEAN_STATUS.md) + [lean/](lean/): formalization in
  `aburan28/crypto-lean` (PR #53, module `CryptoLean/Semaev/S3Reduced.lean`),
  `#print axioms` receipts.
- [S3_RANK.svg](S3_RANK.svg) / [REPORT.pdf](REPORT.pdf): visual record
  (frozen buggy vs corrected rank curves, per t).
- [src/](src/): standalone pure-std Rust crate (F₁₇, group law, f_red/
  f_elim, zero test, correct RREF rank, frozen-buggy transcription, SHA-256,
  JSON); 30 tests.
- [receipts/](receipts/): raw zero-test and re-measurement JSON +
  SHA256SUMS; deterministic regeneration via `cargo run --release`.
- [gen_svg.py](gen_svg.py), [render_report.py](render_report.py):
  document-generation glue only (no arithmetic).

## Rebuild everything

```sh
cargo test --release && cargo run --release   # tests + receipts
python3 gen_svg.py && python3 render_report.py # SVG + PDF
sha256sum -c SHA256SUMS                        # (from this directory)
```
