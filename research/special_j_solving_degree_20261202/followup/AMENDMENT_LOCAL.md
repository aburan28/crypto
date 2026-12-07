# Amendment LOCAL: running PROTOCOL_NEXT.md on a 4-core / 15 GB host (frozen 2026-12-03)

Written and hashed (`FROZEN_LOCAL.sha256`) **before any run in `followup/runs/`**. Every number
produced under it is [pcc:unverified]. Toy/public parameters only (p = P1 = 2013265921, random
synthetic curves). The owner asked for this run to be local although the host is smaller than
PROTOCOL_NEXT's (>= 8 cores, >= 32 GB, 24 GB per process).

## 0. What is unchanged

- Question, system, arms (J0, G0a, G0b, J1728, G1a, G1b, CUSP), instruments
  (`hky_fp_tower::fall_degrees`, `f4_fp_tower::f4_tower`, included verbatim by `#[path]`; engine
  hashes as in `../FROZEN.sha256`, re-checked today: f4 `61b80bce…`, hky `bf6337c4…`).
- Master seed **20261202** and streams: curves [1,d], generic search [2,d], tower [3,d,t],
  target [4,d,m,t,arm] (arm index 0..6 in the order above). The planted target uses the same
  target stream [4,d,m,t,arm].
- PROTOCOL_NEXT's decision rules and verdict mapping, copied unchanged in section 5.
- **Deterministic draws.** The panel showed every count (ffd, dF, D, multiply-adds, matrix sizes) is
  the same on every draw of a cell: the counts depend on the support, not the random coefficients.
  Draws are therefore near-deterministic copies, and the **effective n is the number of distinct
  cells, not cells x draws**. Draws are still run, as a replication check of that claim, not as
  independent evidence.

## 1. Host, memory cap and concurrency

- Host: 4 vCPU Intel Xeon @ 2.10 GHz, 15 GB RAM, no swap, Linux 6.18.44 (cloud VM, no isolation).
- Per process: `prlimit --as=6000000000` (about 6 GB address space) and `RAYON_NUM_THREADS=2`.
- At most **2 concurrent processes** (2 x 2 threads = 4 cores).
- Graceful limits inside the tool so that a limit censors instead of aborting the process:
  closure echelon cap `SPECIALJ_HKY_MAX_ENTRIES=350000000` (8 B/entry, about 2.8 GB) and F4 reducer
  block cap `SPECIALJ_F4_MAX_DENSE=500000000` (4 B/entry, 2 GB). A run that hits them reports
  `hky_censored = "max_entries"` / `f4_oversize = true`.
- Budgets (PROTOCOL_NEXT's 3600 s per closure is not affordable locally; this is a deviation):
  | cell | cmax | closure budget per c | F4 budget | process timeout |
  |---|---|---|---|---|
  | m=6 t=2, m=5 t=3, m=4 t=4, m=4 t=5 | 7 | 300 s | 600 s | 1800 s |
  | m=4 t=3 replication, planted m=4 t=3 | 6 | 600 s | 600 s | 1800 s |
- **Censored cells are reported as censored, never dropped.** A closure stopped by a limit gives
  dF >= (that c), unknown otherwise; an F4 run stopped by budget/oversize gives D censored. A process
  killed by `timeout`, `prlimit` or a crash leaves a status row (exit code, signal, seconds) in
  `runs/status.jsonl`, its stderr in `runs/<label>.log`, and its partial stdout kept.

## 2. Tool

The planted control at m = 4 needs a chain-consistent target, which the frozen binary builds only
for m = 2. A copy of the Amendment-1 tool sits in `followup/tool/` with **additive** changes only
(diff in `followup/tool_variant.diff`):

1. `SPECIALJ_ARMS` runs a subset of arms; the arm index (hence the target stream) is unchanged.
   Every process runs **one (draw, cell, arm)**, so a timeout or crash censors one arm only.
2. `planted` with m >= 3: target x(P1+...+Pm) with x(Pi) in V and every partial sum != O, so the
   chain has the solution u_k = x(P1+...+P_{k+2}).
3. `SPECIALJ_HKY_BUDGET_S`, `SPECIALJ_HKY_MAX_ENTRIES`, `SPECIALJ_F4_MAX_DENSE` (section 1).
4. Extra JSON fields `variant`, `limits`, `arm_s`; `planted` is now true for planted m >= 3 rows.

Equivalence gate (first runs, before the plan; label `REPLAY`): the variant must reproduce
bit-identically (curves, N, g, zeta, x_R, ffd, dF, D, falls, both multiply-add counts, closure dims,
matrix sizes) (a) `../runs_f1/F2_d0.jsonl` (m=5 t=2 draw 0, cmax 5, budget 60, all 7 arms) and
(b) the draw-0 rows of `../runs/P.jsonl` at m = 2, t = 2..3 (planted, cmax 10, budget 120). If the
gate fails, no further cell is run and the failure is the result. The comparison is `followup/gate.py` (frozen
with this file).

Binary hashes are in `FROZEN_LOCAL.sha256`. No msolve/Singular/Magma/Sage on the host (checked with
`which`): D values depend on this repo's F4 selection strategy and are not cross-checked externally.

## 3. Cell order (owner) and scheduling

Owner order: **m=6 t=2 first, then the m=4 t=3 dF replication on draws 4..9, then m=5 t=3, m=4 t=4,
m=4 t=5**; the planted control is run right after the replication (it is at the same cell).
Draw lists are PROTOCOL_NEXT's. To make sure every cell gets data inside the wall budget, the queue
runs in **two passes, each in the owner's cell order**:

- Pass 1: C62 (m=6,t=2) draws 0,1 -> R43 (m=4,t=3) draws 4,5 -> PL43 (planted m=4,t=3) draws 0,1 ->
  C53 draws 0,1 -> C44 draws 0,1 -> C45 draws 0,1.
- Pass 2: C62 draws 2..5 -> R43 draws 6..9 -> PL43 draws 2,3 -> C53 draws 2..5 -> C44 draws 2..5 ->
  C45 draws 2,3.

Inside a draw the arms run in the order J0, G0a, G0b, J1728, G1a, G1b, CUSP (planted: J0, G0a, G0b).

**Wall budget:** about 5 h (18000 s) from the start of the REPLAY gate. After that no new process is
launched; processes already running finish (each <= 1800 s). Every queued (draw, cell, arm) not
launched is listed as **not run**.

## 4. Planted control (consistent systems) at m = 4, t = 3

Arms J0, G0a, G0b (G0a/G0b is the A/A pair), draws 0..1 (pass 1) and 2..3 (pass 2), cmax 6.
- Sanity (must hold on every row): `planted_ok`, closure never contains 1, F4 never reports
  `inconsistent`. A violation invalidates the instrument for this cell and is reported.
- Rule: "the J0 drop holds on consistent systems" if D(J0) < D(G0a) = D(G0b) on every completed
  planted draw; "does not hold" if D(J0) >= min(D(G0a), D(G0b)) on any completed draw; censored
  rows make it "undecided" if no completed draw exists. Here D is F4's `solving_degree_max` for the
  full Groebner basis of a consistent system (no refutation), so it is reported beside, not merged
  with, the random-target D.

## 5. Decision rules (PROTOCOL_NEXT, unchanged) and the J1728 rule

Per cell, paired by draw, the A/A pair must agree exactly:
- "persistent": D(J0) < D(G0a) = D(G0b) on every draw of every cell at m = 4 with t >= 3, and dF
  likewise where measured.
- "growing": the gap D(G) - D(J0) is >= 2 in some cell.
- "threshold shift": D(J0) = D(G) at m = 4, t = 4 or 5 (the gap closes).
- Cost: F4 muladds J0/G per cell; only a ratio < 0.9 on every draw of a cell, together with a
  persistent degree gap, would justify an IC-pipeline (ecbench) test of j = 0 bases.
- Verdict mapping: threshold shift => KILL the lead for PKM Kummer bases; persistent but cost-neutral
  => NARROWED (degree curiosity); growing or cost < 0.9 => ALIVE, next the matched-rho IC pipeline test.
- Local addition (interpretation, not a new rule): a branch whose cells are censored or not run is
  "undecided"; if neither KILL nor ALIVE is reached, the review's NARROWED verdict stands.
- Matched-rho caveat: rho on J0 (J1728) gains sqrt(3) (sqrt(2)) from Aut(E), which the Kummer
  factor base does not use, so any J0/J1728 cost ratio is set against that handicap.

**Pre-registered J1728 cost-trend rule** (written before reading m = 6):
"J1728 counts as a cost lead only if F4 J1728/G1 < 0.9 at m=6, t=2 on every draw AND the trend over
m=3..6 is monotone decreasing; even then it must beat the sqrt(2) Aut advantage of matched rho, i.e.
it is only a constant-factor note unless the ratio < 1/sqrt(2) = 0.707."
The m = 3..5 (t = 2) values are the recorded ones (0.973, 0.929, 0.896; `../runs/B1`, `../runs/C1`,
`../runs_f1/F2_*`); m = 6 comes from C62. G1 = mean of G1a, G1b.

## 6. Outputs

`followup/runs/<label>.jsonl|log` (raw, one file per process), `runs/status.jsonl`,
`runs/queue.log`; `followup/RESULTS.md`; `followup/ratio_vs_mt.svg` (from recorded values only).
Orchestration: `followup/run_local.sh` (bash). Summaries: `followup/summarise.py` (reads JSONL,
writes tables and the SVG; no measurement).
