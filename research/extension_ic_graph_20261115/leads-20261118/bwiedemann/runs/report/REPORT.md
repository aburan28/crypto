# Block Wiedemann for the nagao zero-dim linear stage — REDTEAM F5

**Lead:** `research/extension_ic_graph_20261115/leads-20261118/bwiedemann`
· cube-root goal 2a (round b) · PR #6845. Every quantitative statement is
`[pcc:unverified]`. This is a **negative result**: a measured closure of an open
red-team item, not a reduction over the index-calculus baseline.

## Question

nagao-nof4 REDTEAM finding F5 held that block Wiedemann (option c4 — the m = 6
"read functionals" with a matrix Berlekamp–Massey, n = 1) might be a net
reduction of the zero-dim linear stage, and that the record's dismissal rested
on an under-stated break-even. F5 placed the break-even at a matrix-BM cost of
**7.4e4 macs** and asked for a count-only prototype of matrix BM at the nagao
parameters. This lead supplies it. `[pcc:unverified]`

## Method (one paragraph)

A count-only harness drives the repository's canonical block Wiedemann over
`F_p` (`src/cryptanalysis/large_prime_graph/block_wiedemann.rs`, pinned
byte-for-byte in `SOURCES.sha256`, compiled unchanged via `#[path]`). Its
`BwStats` already count `generator_mults` (σ-basis field muls = the matrix BM),
`sequence_spmv` (matvecs) and `projection_mults` (functional reads); each
counted multiply is paired with an add/sub in the source, so all are mul+add
macs — the record's unit. We run at the recorded quotient dimension
**N = δ = 70** (and 64, 76), density ≈ 17 nonzeros/row (≈ the record's ≈ 1.1e3
nnz), block schedules (m, n) = (1,1) … (6,1), over 8 independent matrices.
`generator_mults` is deterministic in `(N, m, n)` (variance ≈ 0 across seeds),
so the N = 70 count is t0000's matrix-BM cost. `[pcc:unverified]`

## Result

The matvec count does fall to **0.608×** at m = 6 as F5 expected, but the
σ-basis **matrix BM grows ≈ quadratically in m** and overwhelms that saving.

![matrix-BM vs m](fig1_matrixbm_vs_m.png)

*Figure 1. Matrix-BM (σ-basis) field macs vs left block size m at N = 70. At
m = 6 the matrix BM is ≈ 2.67e5 macs — about 3.6× F5's 7.4e4 break-even (blue
dashed). `[pcc:unverified]`*

In the record's per-residual units, c4 (m = 6) costs about **2.28×** the current
scalar Krylov + Berlekamp–Massey + functional-read work — an increase of
≈ 2.2e5 macs per residual, ≈ **+42% of the nagao `7.137e8`-bitop baseline**.

![breakdown](fig2_breakdown.png)

*Figure 2. Per-residual breakdown (record units): current scalar (m = 1) vs
c4 (m = 6). The smaller matvec stack does not offset the much larger matrix BM
and the 6× functional reads. `[pcc:unverified]`*

The net loss is robust across every size and density tested.

![robustness](fig3_robustness.png)

*Figure 3. R_kb = c4(m=6) / scalar for Krylov+BM+projection, across N ∈ {64,70,
76} and density k ∈ {12,17,24}. Every point is above the scalar baseline (grey
dashed); 95% bootstrap CIs are near-zero-width because σ-basis counts are
deterministic. `[pcc:unverified]`*

### Block-schedule sweep

No schedule is a robust reduction of the actual pipeline. Smaller blocks (m = 2,
3) read as near-even, but only against the harness's σ-basis(1,1) baseline,
which overstates the scalar Berlekamp–Massey by ≈ 1.2e4 macs; against the
pipeline's tight scalar BM that margin disappears, so those near-wins are
withheld (not a measured gain — relabelling and accounting do not count).

## Conclusion

An independent red-team (`dev/REDTEAM_INDEPENDENT.md`) confirmed this, re-deriving every figure from `runs/raw.jsonl`; it notes the record-unit break-even is ≈ 4.8e4 macs, so the measured matrix BM is ≈ 5.5× it (the 3.6× headline uses F5's own generous 7.4e4). `[pcc:unverified]`

**F5 is resolved: NEGATIVE.** Block Wiedemann c4 at the specified m = 6 is a
net loss of the zero-dim linear stage; the record's decision to keep the scalar
path stands, although both the record and F5 under-counted the matrix-BM cost by
≈ 3.6×. No `benchmarks/` or leaderboard row follows, because there is no gain to
report. The distance to the matched rho reference is therefore unchanged by this
lead. `[pcc:unverified]`

Remaining cube-root goal 2a items (isolated-host wall A/A + A/B, which needs an
isolated host / EKS; and the 6-of-236 non-canonical-mask nagao-nof4 targets) are
tracked in `docs/ACTIVE.md` and not addressed here.
