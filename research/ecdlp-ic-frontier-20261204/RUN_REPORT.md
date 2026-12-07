# Run report — prime-field ECDLP IC frontier (2026-12-04)

Descriptive record of the investigation; it sits beside the notes and does not
promote any hypothesis. Harness: OpenCode, model GLM-5.4. No solver, no speedup
and no PCC claim is made; every finding below is negative or conditional.

## Question
Is there a novel O(p^{1/3}) or O(p^{2/5}) index-calculus algorithm with low
memory for prime-field ECDLP?

## What was run (commands and artifacts)
- `sage ae_check2.sage` — 12 smallest-x points at p = 2^31-1: 132 signed pair
  sums, 132 distinct, 0 collisions (one representative per x).
- `sage mitm_bench.sage` — MITM 3+3 6-sum finder, p = 2^20..2^32, B = 3p^{1/6}:
  ops/decomposition 5,018 -> 300,323, fitted exponent 0.487 (MITM_BENCH.md).
- `./disp_sweep 2000 <bits>` — additive energy E/E0 of signed pair-sum sets for
  13 queryable bases at 31/36/42 bits: all 1.000-1.002; anchor [t]G 1330x
  (DISPERSION_SWEEP.md, scripts/disp_sweep.c).
- `python3 ic_sweep3.py` — table IC frontier (m+1)/(2m) -> 1/2 and oracle
  frontier 2/m; 2-LP and 3-LP grid optima both n^{1/2} (= Engine 1E).
- `python3 check_s6.py` — independent check of rank(S6(3|3)) = 68 over F_65537
  (variety rank 69, C44 rank 70, isotropy 0, restricted rank 68).

## Findings (including negative and inconclusive)
- Cold relation-collision theorem: conditional; its alpha = 0.5 evidence is
  design-circular (AUDIT_BARRIER.md).
- MNT k=3 L_p[1/3]: not measured at the sizes run (MNT_NEXT.md).
- 6-sum decomposition: birthday (0.487), a p^{1/3} gap to the n^{1/6} budget.
- Queryable factor bases: uniformly dispersed; the structured base is
  membership-hard, so the dispersion evasion is closed.
- LP grids and tables: floor n^{1/2}; no parameter choice goes below.

## Graphs and benchmark record
No new verified, graphable finding: every measured curve is either a known
birthday scaling (0.487) or a null result (E/E0 = 1.000). The `benchmarks/`
PDF/SVG record was therefore not produced for this run; the tables above carry
the measured values.

## Status
Blocked on an m-sum decomposition oracle at cost n^{1/m} (m = 6 for 1/3, m = 5
for 2/5), or a factor base that is both queryable and additively structured.
Neither is known; the only sub-birthday decomposition is the galactic
tensor-contraction engine.
