# REDTEAM_INDEPENDENT — bwiedemann F5 (independent adversarial review)

`[pcc:unverified]`. Independent red-team of the frozen count-only result that
resolves nagao-nof4 F5 "NEGATIVE". Reviewer did not edit evidence, rerun the
harness, or change any status. Numbers below re-derived from
`runs/raw.jsonl` alone (360 rows, all ok; 3 N x 3 k x 8 seeds x 5 schedules).

## Verdict: CONFIRMED (net loss stands; one harmless accounting wrinkle)

Every headline number reproduces exactly from the raw rows:
matrix_bm_macs_m6 = 266714.125; over-breakeven = 3.604; R_linear = 2.2151;
nagao_fraction_added = 0.4166; seq_matvec_ratio = 0.6081; sigma11 slack =
12407.6. `kb_macs = sequence_spmv*nnz + projection_mults + generator_mults`
for all 360 rows (0 mismatches). analyze.py arithmetic is correct.

## Q1 generator_mults as the matrix-BM cost, in record macs
- `generator_mults` (block_wiedemann.rs line 361) is a per-cleared-column
  FORMULA `count*(m*(big_l-k)+s*(delta[piv]+1))`, i.e. the DENSE op count of
  `eliminate_column`. The executed loop skips `t==0` coefficients and performs
  one extra bare `mul` (the `c=mul(res_j[r][k],pinv,p)` at line 233) that the
  formula omits. For the generic, full-degree sequences here the residual
  coefficients in `[k..]` are dense, so the formula is tight and, if anything,
  a slight OVER-count -> conservative against the block. Each counted mul is
  paired with a `sub` (lines 237/247) -> mul+add = the record's mac. Unit OK.
- Record-unit mapping is sound with one wrinkle: `current_total` adds
  `rec_proj` (9031 macs ~ 5%) on TOP of `rec_krylov`, into which the record
  already folds projection (dev/REDTEAM R4). That double-counts the scalar
  projection and INFLATES `current_total`, which DEFLATES R = c4/current ->
  biases FOR the block. Correcting it raises the m=6 loss (R 2.215 -> 2.279),
  so it cannot threaten the net-loss verdict.

## Q2 matvec ratio and N=70 identification
- seq_length = L = ceil(N/m)+ceil(N/n)+extra: m6 L=90, m1 L=148 -> 90/148 =
  0.6081, purely structural. (F5's 0.577 omits extra=8; including it makes the
  block's matvec saving slightly SMALLER, i.e. conservative against it.)
- N=70 is the recorded delta. generator_degree = N-1 exactly for every
  (N,m,seed) (63/69/75) -> the singular test matrices exercise the cyclic
  full-degree minpoly case t0000 is in. generator_mults CV < 0.5% across seeds
  and is density-independent (266508/266714/266576 at k=12/17/24). R6's
  "N=70 count IS t0000's matrix BM" is well supported; a real-sequence run is
  unnecessary for this count.

## Q3 could the verdict flip under a choice F5 would accept? No.
- Tight record-unit model (not the loose sigma11 baseline) for every schedule:
  m2 R=1.03, m3 R=1.21, m4 R=1.47, m6 R=2.22 — all LOSS. The m2/m3 "WIN vs
  sigma11" in the sweep are correctly WITHHELD: m2's tight break-even matrix BM
  is 42007 macs but measured is 47713 (1.14x over). "No block schedule is a
  robust reduction" holds.
- The true record-unit break-even matrix BM for m=6 is ~48109 macs (lower than
  F5's 7.4e4, because the block's 6x functional reads add cost); measured
  266714 is 5.5x that. The lead's "3.6x over break-even" is CONSERVATIVE — it
  uses F5's own generous 7.4e4.
- Quadratic sigma-basis is the matched instrument: the record's scalar
  bm_only (8323 macs ~ N^2) is also quadratic, and a subquadratic poly-matrix
  generator does not pay at N=70, L=90..113 (crossover is far higher). R1 holds.
  extra=8 inflates generator_mults ~(90/82)^2 ~ 20%; even at extra=0 matrix BM
  ~2.2e5 >> break-even.

## Q4 arithmetic defects: none found.
All five sweep ratios, the primary block, CIs (degenerate zero-width CIs are
correct — kb_macs is deterministic given (N,k,m)), and the baseline caveat
reproduce.

## Residual gaps (do not change the verdict)
1. Projection double-count in `current_total` (~5%, pro-block; see Q1).
2. "matvec falls to 0.608 as F5 expected" slightly overstates agreement
   (F5 expected 0.577; extra=8 raises it to 0.608).
3. No run on real extracted t0000 sequences (justified by generator_degree=N-1
   + CV<0.5% + density-independence; acknowledged in dev/REDTEAM residuals).

Cheapest settling check for the one load-bearing assumption (quadratic vs
subquadratic sigma-basis): confirm the record's scalar bm_only is quadratic
(~N^2 = 8.3e3 at N=70) — it is — which makes the quadratic sigma-basis the
apples-to-apples instrument, so F5 should accept it.
