# Protocol R14: exponent of the plane-quartic Diem arm `2lp-sfb-sge-nofb`, q = 4099 ... 262147

Status: **FROZEN (freeze 1, 2026-12-05)** by `frozen.sha256` over `PROTOCOL.md analyze.py render.py run_*.sh seeds.json`,
before any Panel A run or search run (see `FREEZE_LOG.md`). Every number is `[pcc:unverified]`. Local development
measurement on the shared 4-vCPU container, pre-gate (no replay certificate, validator report or matched measured rho;
no EKS/isolab route). Study owner: one directory, `research/quartic_diem_exponent_nofb_20261205/`.

Parents: `research/quartic_diem_exponent_20261122` (R13-A: older arm, 1.032 [0.930, 1.132], q = 262147 not measured, top-octave
la_mul local exponent 2.48 because Wiedemann attempts rose from 1-2 to 3-19), `research/quartic_diem_la_20261123`
(`2lp-sfb-sge`), `research/quartic_diem_nofb_20261126` (`2lp-sfb-sge-nofb`; panel and flags reused here).

## 1. Question

How does the counted cost of the best current plane-quartic Diem arm scale with q, now including the new top cell
q = 262147, and does it keep separating from negation rho (r about q^3, so sqrt(r) about q^1.5)?

## 2. Arms and flags

One binary (`genus_ladder`, built from the current merged tree; hash and source state in `binary.sha256`, `source_state.txt`
written before any run). Both arms in one invocation as in the parent: `2lp-sfb-sge-nofb` (primary) and `2lp-sfb-sge`
(paired reference). Flags identical to the parent: `--quartic --quartic-arms 2lp-sfb-sge,2lp-sfb-sge-nofb --quartic-inhom 4
--quartic-sge 8,1.5,64 --qc 3.0 --max-h 1 --rho-cap 1 --threads 1`, `--genera 2 --arms - --curve-seeds p=1` (disables the
hyperelliptic cell), `--quartic-seeds p=...` (known prime-order quartics, no search), `--curves N --seeds 4`.

## 3. Panels

- **Panel A (replication, C0 anchor).** The parent's 20 instances (`seeds.json`), solver seeds 1-4, both arms, q = 4099, 16411,
  65537, 131101: 160 runs. `run_panelA.sh` (one thread; the search runs concurrently on 3 threads, so Panel A wall is
  contended and recorded as such).
- **C0 (Q1).** Every one of the 160 rows must equal the parent's row (`../quartic_diem_nofb_20261126/raw/run.jsonl` and
  `run131101.jsonl`) on the counted fields in `analyze.py` `C0_FIELDS` (certified, ok, recovered, group_ops, cantor_mul,
  cantor_inv, rel_mul, rel_add, la_mul, la_add, relations, rels_by_lp, decomp_trials, attempts, core_rows, core_cols,
  core_nnz, idx_lookups, idx_inserts, idx_points, fb_samples, la_fallbacks, sq_dim, sq_nnz, la_fallback_rescues,
  la_fallbacks_skipped, t_secret, r, order), with no missing and no extra key. Wall time is not compared. **If C0 fails the
  merged tree changed the arm: that is the headline, no q = 262147 run is made (the search results are kept), and the
  analysis is limited to what differs.**
- **Panel B.** q = 262147: curve seed 92 (h = 1, r = 18032410521391421, known) plus curves admitted by the search of section 4;
  solver seeds 1-4, both arms. Curve list in `seeds_panelB.json`, frozen with `run_panelB.sh` (freeze 2). One thread.

## 4. Instance search at q = 262147 (`run_search.sh`)

Curve seeds 1..91 were rejected at this prime (`quartic_diem_exponent_20261122/p2_aborted_search.jsonl`), 92 is admitted.
The binary has no start-seed option, but `--quartic-seeds 262147=s1/s2/s3` tries exactly those seeds in order, so the search
passes explicit seed lists. `--seeds 0` makes the invocation admission-only (no solver run, no 262147 cost data before the
prediction is frozen). Chunk c covers seeds 93+3c .. 95+3c, worker w in {0,1,2} takes chunks with c mod 3 = w, 3 workers = 3
threads. No new chunk starts after 3 h 50 min; a hard `timeout` ends everything 4 h 00 min after the start. Whatever curves were
admitted are used (at least curve 92). A chunk killed by the timeout has an unknown tested range inside it; any instance record it
emitted is kept. The search is not charged to any arm. The rejected seeds and reasons come from the chunks' cell records.

## 5. Stage structure and freezes

1. Freeze 1 (this file, `analyze.py`, `render.py`, `run_*.sh`, `seeds.json`) before any Panel A or search run.
2. Run Panel A (parallel to the search). `analyze.py stage1` runs C0 and the fit.
3. **Frozen prediction.** Only if C0 holds: fit ln(mean per prime) on ln q over the four primes (OLS, 2 degrees of freedom) for
   the nofb arm's `total_1.0` (GAE at w = 1: `group_ops + rel_mul + rel_add + la_mul + la_add + idx_lookups + idx_inserts`,
   as the parent's `analyze.py`), `total_0.1`, `total_0.0` (= group_ops), `la` (`la_mul`), `la_all` (`la_add + la_mul`, not
   named in the brief; added because `la_add` is the larger count), `rel` (rel_mul + rel_add), `pic` (Pic steps = `group_ops`,
   the counted group operations of this arm; the older arm's `cantor_mul + 10 cantor_inv` is not used), `attempts`, `wall`.
   Point prediction and 95% prediction interval (Student t, 2 df, 4.3027) at q = 262147 go to `PREDICTION.md` (written by
   `analyze.py stage1`) and `prediction.json`. Their hashes, with the Panel B scripts, are appended to `frozen.sha256` (freeze 2)
   before any Panel B run. `FREEZE_LOG.md` keeps dated entries of both freezes.
4. Run Panel B. `analyze.py full` writes `analysis.json`, `tables.md`; `render.py` writes `fig_r14_exponent.svg`.

## 6. Rho reference

Ideal negation rho: sqrt(pi r / 4) group additions per run, uncharged native work, from each run's `r`. No rho measurement
(a measured rho at 262147 is out of reach here). **The rho exponent on the grid is therefore analytic** (slope of ln mean model
rho on ln q; about 1.5). The arm/rho slope is the arm's slope minus that analytic slope, and its interval comes from the arm's
bootstrap alone. The R13-A measured/model band 0.67 to 1.15 (R13-A `tables.md` T6) is reported as the uncertainty of the rho
side: per-q ratios with the band, and the slope shift ln(1.15/0.67)/ln(q_top/q_bottom) if the factor fell from 1.15 to 0.67.
AGENTS.md 5a: totals are reported at w = 1, 0.1, 0.

## 7. Statistics

Exponent = OLS slope of ln(mean per q) on ln q over the q present: window "all" (4099..262147, 5 cells) and "w131101"
(4099..131101, 4 cells); local top-octave exponent ln(m_262147/m_131101)/ln(q ratio). Intervals: 95% percentile, 4000 replicates,
numpy `default_rng(20261205)`, **run-level** (runs resampled within q) and **curve-level** (curves resampled within q, all of a
curve's runs kept). At 262147 the curve-level resampling has few curves and, with one curve, none to resample (reported as is).
Caveat for Q3: Panel B has few curves, so its mean is noisier than the stage-1 per-prime means (20 runs, 5 curves) that the
prediction interval describes; an outside value is read with that in mind but still scored as stated.

## 8. Questions and falsification criteria (as predictions)

- **Q1.** C0 holds: 160 of 160 rows identical on the counted fields. Falsified by any mismatch.
- **Q2.** nofb `total_1.0` exponent, window 4099..262147: the upper 95% bound is below 1.30 (run-level and curve-level) and the
  interval excludes rho's slope 1.5. Falsified if either upper bound is at least 1.30.
- **Q3.** The 262147 means of `total_1.0`, `la` and `attempts` fall inside the stage-1 prediction intervals. Falsified if the
  total lies above its interval; "not confirmed" if any of the three lies outside otherwise.
- **Q4.** Mean attempts per run at 262147 is at most the upper bound of the attempts prediction interval (R13-A retry question
  for this arm). Min, max reported.
- **Q5.** The `la` (`la_mul`) local exponent 131101 -> 262147 is at most 1.5 (point estimate; the interval is reported).

## 9. Integrity and reporting

Every row certified with `recovered == t_secret`; both arms paired; rescues and attempt differences between the arms reported.
Failures are reported as failures. `run_totals`, per-q tables, exponent tables, the arm/rho slope and the scorecard are in
`analysis.json` and `tables.md`. Out of scope and not done: leaderboard, benchmark record, session log, ACTIVE.md, git.
Raw files over 60 KB are gzipped (`gzip -9 -n`); `data.sha256` holds hashes of the decompressed files. Contention (uptime, ps)
is written before each stage to `raw/ctx_*.txt`.
