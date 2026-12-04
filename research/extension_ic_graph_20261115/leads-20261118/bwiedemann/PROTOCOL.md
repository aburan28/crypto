# PROTOCOL — bwiedemann F5 (frozen)

`[pcc:unverified]` throughout. Count-only; no wall-clock, no randomness in the
verdict (σ-basis op counts are deterministic in `(N, m, n)`).

## Primary endpoint

The field-multiplication count of the matrix Berlekamp–Massey (σ-basis) at the
nagao zero-dim linear-stage parameters **N = δ = 70, m = 6, n = 1**, compared to
REDTEAM F5's break-even of **7.4e4 macs**. Secondary: the per-residual
Krylov+BM+projection ratio c4(m=6) / current(m=1) in the record's units
(`../nagao-nof4/dev/estimates.json`), and a block-schedule sweep (m = 1..6).

## Instrument (pinned)

`src/cryptanalysis/large_prime_graph/block_wiedemann.rs` at the sha256 in
`SOURCES.sha256`, compiled unchanged via `#[path]` by `dev/harness/`
(serde 1.0, rayon 1.10 — the crypto crate's versions). `BwStats` fields read:
`generator_mults` (σ-basis field muls = matrix BM), `sequence_spmv` (matvec
count, n·L), `projection_mults` (functional reads, m·n·N·L), `generator_degree`,
`sequence_length`. Each counted mul is paired with an add/sub in the source, so
all three are mul+add macs, the same unit as the record's `mac`.

## Fixed inputs

- `p = 1009` (nagao-nof4 dev prime, b = 10).
- `N ∈ {64, 70, 76}` (70 primary = recorded δ; others for scaling).
- density `k ∈ {12, 17, 24}` nonzeros/row (17 primary ≈ record's ≈ 1.1e3 nnz).
- schedules `(m,n) ∈ {(1,1),(2,1),(3,1),(4,1),(6,1)}`; `extra = 8` fixed.
- 8 independent matrices (`mat_seed 0..7`), each singular by a zero row-sum so
  `kernel_vector` terminates; entries generic (cyclic, as t0000 is).

## Verdict rule

- c4(m=6) is a **net loss** if measured matrix BM > F5 break-even 7.4e4 macs
  AND the record-unit ratio c4/current > 1.
- A block schedule is a **reduction of the pipeline** only if its total
  Krylov+BM+projection is below the pipeline's *tight* scalar baseline (record
  `krylov_and_bm`), not merely below the harness σ-basis(1,1) baseline (which
  overstates the scalar BM by the measured slack). Relabelling/accounting are
  not a gain.

## Freeze

Frozen at the commit that adds this file; `run.sh` rebuilds the pinned harness,
reruns, and regenerates `runs/analysis.json` and `runs/report/`.
