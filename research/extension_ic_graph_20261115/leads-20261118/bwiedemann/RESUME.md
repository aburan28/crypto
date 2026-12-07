# RESUME — bwiedemann F5

`[pcc:unverified]`.

## State: COMPLETE (negative result)

Resolves nagao-nof4 REDTEAM F5. Block Wiedemann c4 (m=6,n=1) measured as a net
loss; no block schedule is a robust reduction of the pipeline. Nothing is
left running. PR #6845 (cube-root goal 2a, round b).

## To reproduce from scratch

1. `cd research/extension_ic_graph_20261115/leads-20261118/bwiedemann`
2. `bash run.sh` — checks the pinned canonical source, builds the harness
   (serde 1.0 + rayon 1.10, offline if cached), runs it (≈ seconds), and
   regenerates `runs/analysis.json`. Then `runs/report/make_figures.py` for the
   figures/PDF.

## Key facts a fresh session needs

- Instrument: canonical `src/cryptanalysis/large_prime_graph/block_wiedemann.rs`
  (sha256 in `SOURCES.sha256`), compiled unchanged via `#[path]`.
- Primary point: N = δ = 70, m = 6, n = 1; F5 break-even = 7.4e4 macs.
- Headline: matrix-BM(m=6) ≈ 2.67e5 macs (3.6× break-even); record-unit
  c4/current ≈ 2.2×; +42% of the nagao baseline. `generator_mults` is
  deterministic in (N,m,n).
- Record source for the per-residual units: `../nagao-nof4/dev/estimates.json`.

## Remaining cube-root goal 2a items (NOT this lead)

- Isolated-host HOOKS=0 wall A/A + A/B — needs an isolated host / EKS (AWS
  route; the OIDC AssumeRole block seen on other lanes may apply).
- The 6 of 236 nagao-nof4 targets that certified a live-row set other than the
  dev mask — analysis of the merged nagao-nof4 run data.
