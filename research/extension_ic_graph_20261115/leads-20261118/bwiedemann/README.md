# bwiedemann — nagao-nof4 REDTEAM F5: block Wiedemann (option c4)

Every quantitative statement here is `[pcc:unverified]`.

## Question (REDTEAM F5, `../nagao-nof4/dev/REDTEAM.md`)

The frozen nagao-nof4 record dismissed **block Wiedemann (option c4)** for the
zero-dim linear stage as "within ±5%" / "about neutral unless matrix BM < 5e4".
F5 showed the record's own numbers put the break-even at a matrix-BM cost of
**7.4e4 macs**, not 5e4, and that c4 "may be positive, not a negative result".
The cheapest discriminating test F5 named: *a count-only prototype of matrix BM
on t0000's six sequences.*

## What c4 is

The nagao zero-dim linear stage is a transposed Krylov pass: one random right
vector `w` (n = 1) and `m` read functionals `NF(1), NF(x_i)`. The current
pipeline uses **m = 1** (scalar Berlekamp–Massey on the `NF(1)` sequence).
c4 = the **m = 6** block ("the 6 read functionals") with a **matrix BM**: the
6 left functionals let BM determine the recurrence from a shorter sequence
(`⌈N/6⌉ + N` terms instead of `2N`), cutting the matvecs to ≈ 0.58×, at the
cost of a matrix (σ-basis) BM instead of a scalar one.

## Method

A count-only harness (`dev/harness/`) drives the **canonical** block Wiedemann
over `F_p`, `src/cryptanalysis/large_prime_graph/block_wiedemann.rs` (pinned
byte-for-byte in `SOURCES.sha256`, compiled via `#[path]`), whose `BwStats`
already count `generator_mults` (field muls in the σ-basis = the matrix BM),
`sequence_spmv` (matvecs) and `projection_mults` (functional reads). We run it
at the recorded quotient dimension **N = δ = 70** (and 64, 76 for scaling),
representative density (≈ 17 nonzeros/row, matching the record's ≈ 1.1e3 nnz),
for block schedules (m,n) = (1,1) … (6,1), over 8 independent matrices.
`generator_mults` is deterministic in `(N, m, n)` (near-zero variance), so the
N = 70 count **is** t0000's matrix-BM cost — no per-target sequence is needed.

## Result (`runs/analysis.json`)

- **Measured matrix BM at m = 6, N = 70: ≈ 2.67e5 macs — about 3.6× F5's 7.4e4
  break-even.** The σ-basis cost grows ≈ quadratically in m and swamps the
  matvec saving.
- In the record's per-residual units, c4 (m = 6) costs **≈ 2.28× the current
  scalar Krylov+BM+projection** (+2.2e5 macs/residual ≈ **+42% of the nagao
  baseline**), not a reduction.
- The matvec part does fall to 0.608× (F5 expected 0.577×; the extra=8 sequence margin accounts for the gap); it is the matrix BM
  (and the 6× functional reads) that make c4 a net loss.
- Block-schedule sweep: no schedule is a robust reduction of the actual
  pipeline. Small m (m = 2, 3) look near-even only against the harness's looser
  σ-basis(1,1) baseline; against the pipeline's tight scalar BM (the ~1.2e4-mac
  slack) that edge disappears.

An independent red-team review (`dev/REDTEAM_INDEPENDENT.md`) CONFIRMED the
verdict, re-derived every number from `runs/raw.jsonl`, and noted the record-
unit break-even is in fact ≈ 4.8e4 macs (the block's 6× functional reads cost
extra), so the measured 2.67e5 is ≈ 5.5× it — the "3.6× over break-even"
headline uses F5's own generous 7.4e4 and is conservative. `[pcc:unverified]`

**F5 is resolved: NEGATIVE.** Block Wiedemann c4 is not a reduction; the
record's dismissal stands, though both the record and F5 underestimated the
matrix-BM cost ≈ 3.6×. This is a measured, identity-preserving *closure* of an
open red-team item, **not** a measured gain over the index-calculus baseline
(no leaderboard or `benchmarks/` row): there is no gain to report.

Reproduce: `bash run.sh`.
