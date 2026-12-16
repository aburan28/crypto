# Spec A — pinning the PKM `m = 3` F4 wall on both axes at `fp20`

Status: **complete, with §7 amending §6 after an independent review.** Read
§7 alongside §6: it withdraws §6.4's verdict and qualifies several readings.
This section was written before any
outcome of this directory's runs (`docs/experiment-seeds.md`, policy
`isogeny-labs/experiment-seeds/v1`). Results and the verdict are appended
below it, never substituted for it.

Tracking: `docs/ACTIVE.md`, PR #8423. Spec: Spec A of
`research/prime_field_best_lead_runspecs_20261210/README.md` (landed in
PR #7688), which in turn comes from
`isogeny-labs/workspace:docs/notes/prime-field-lead-assessment-20261121.md`
("Pin the F4 wall on BOTH axes: solving-degree gap *and* roofline — *do this
first*").

Standing: this is a **stage diagnostic of the solver axis** only
(`AGENTS.md` §2, and the instrument's own header). It prices no pipeline,
reports no `S`, claims no improvement over matched negation-map Pollard rho,
and decides nothing on its own. Every figure here is `[pcc:unverified]`
unless it carries a pcc claim id. Targets are public 20-bit toy/synthetic
parameters only.

## 1. The question, and the exact gap in the corpus

The lead is the PKM / radical-symmetric tower solving-degree question — the
best live prime-field ECDLP lead in these repositories, and the quantity
every sub-√p claim on this formulation reduces to. Factor base
`V = {x : L(x) = 0}` with `L` a composite of degree-2 maps, `|V| = 2^t`.

Spec A's fork: is the ~5e9-op F4 wall behind every falsified prime-field
algebraic arm an **algebraic** cost (the terminating degree already sits at
the governing bound, so the Macaulay matrix is intrinsically that large) or
an **implementation** gap (the degree runs above the bound, and/or the solver
runs far below the machine's roofline)? The two have opposite fixes, and the
corpus does not currently separate them at `m = 3`, because **the two sides
were measured on different primes**:

| Side | Where it was measured | Prime | `m = 3` cells |
| --- | --- | --- | --- |
| Observed terminating solving degree (`--engine f4`) | `research/pkm_tower_pilot_20260924/runs/A2-kummer-m3-tower.jsonl`, `R3-repro-m3-b4.jsonl` | **`p = 786433`** (`fp20`) | `t = 2, 3, 4` |
| The bound side: Hilbert function, `D_reg`, syzygy first fall degree (`--engine dreg`) | `research/prime_fall_degree_20261027/results/A36/kummer-m3.jsonl` (Amendment 36) | **`p = 2013265921`** (`P1`, 31-bit) | `t = 2, 3, 4, 5` |

No committed row pairs them on one prime at `m = 3`. That pairing is this
directory's whole contribution; it is deliberately narrow.

### What the corpus already establishes (not re-measured here)

Read before running, and reproduced verbatim from the committed rows
(`[pcc:unverified]`, as the rows carry no pcc id):

- Observed, `m = 3` Kummer `tower`, `p = 786433`, `--engine f4`:
  `solving_degree_max` = **5, 6, 6** at `t = 2, 3, 4`. The `t = 4` row
  (`N = 12`, `n_vars` 13, `n_equations` 14) has `degree_reached` 7,
  `max_rows` 182911, `max_cols` 52253, `max_cols_to_solution` 12482,
  `steps` 25, `basis_len` 18, `ms` 301886.8, and **`timed_out: true`** — it
  hit its 300 s budget.
- `t = 5` (`N = 15`) at `m = 3` **aborted on allocation failure** in the
  dense `f4_fp` in 13 GB after ~3.5 min
  (`pkm_tower_pilot_20260924/README.md`, run `C1`), leaving an empty
  `.jsonl`.
- The bound side, `m = 3` Kummer at `P1` (Amendment 36): **`dreg: null`** at
  every `t`, `dreg_reached` 14, with the Hilbert function *plateauing*
  (`t = 4`: `[1, 13, 79, 298, 781, 1509, 2232, 2610, 2517, 2149, 1801, 1612,
  1549, 1537, 1536]`). So **there is no degree of regularity at `m = 3`**:
  the top-degree ideal is positive-dimensional at infinity. This confirms
  Amendment 36's own pre-data prediction ("No `D_reg` at `m ≥ 3`") and
  `research/ic_next10_20261014/03-pkm-degree/README.md` §2.4.
- Therefore the governing bound at `m = 3` is **not** `D_reg` but the
  syzygy-based first fall degree, which Amendment 36 measured as
  **`ffd_syz_koszul = ffd_syz_koszul_plus = 4`** at `t = 4`.

Taken across primes that already suggests the observed degree (6) sits
**above** the first fall degree (4) with no `D_reg` ceiling in between. Spec
A's job is to check that on one prime rather than across two, and to record
the Macaulay shape that the comparison rests on.

A note on the standing caveat: over `F_p` the field equation `x^p − x` has
degree `p`, so last-fall-degree machinery does not port directly
(`research/notes/index-calculus/RESEARCH_INDEX_CALCULUS_FACTOR_BASE.md`
§3.2–3.3). That is exactly why the syzygy first fall degree in `R^top`, and
not an imported LFD bound, is the quantity being read.

## 2. Pinned parameters (frozen before outcomes)

- **Prime: `p = 786433 = 3·2^18 + 1`**, 20 bits, `2^18 | p − 1`. This is not
  hand-picked: it is `P0` of `research/prime_fall_degree_20261027/run.sh`
  and the prime of every committed `m = 3` pilot row, which is what makes
  this run comparable to them. Spec A's step 2 asks for the exact rung from
  the registry rather than a hand choice; `docs/ic/STANDARD_PANEL.md`'s
  smallest registered prime alias is `P24a`, so `fp20` sits below the panel's
  alias ladder and `P0` is the corpus's pinned 20-bit rung. It is a toy
  parameter, publicly derived, with no challenge standing.
- **Systems:** `--kinds kummer --m 3 --controls tower`, matching the
  committed rows exactly.
- **Engines:** both, on the same systems and the same seed — `--engine f4`
  (observed) and `--engine dreg` (bound). Pairing them is the point.
- **Seed:** the instrument's default stream, unchanged, so the drawn curve,
  tower and targets match the committed runs' construction; `--planted 0
  --random 2` and `--ladder-t none` as in `run.sh`'s `common0`.
- **Heights:** `t = 2, 3` first (cheap, and they reproduce committed
  degrees, so they are the instrument-agreement check), then `t = 4` (the
  committed frontier, which timed out), then `t = 5` only if `t = 4`
  completes inside the budget and memory.
- **Limits:** `--budget` per cell, `--hky-cmax 14` and `--dreg-syz-max 8`
  for the `dreg` arm (Amendment 36's limits, so the rows are comparable).

**Host capacity, recorded before running:** 4 cores, **15 GB total RAM**,
~5 GB free while the build held memory. The committed `t = 5` cell died at
13 GB. So `t = 5` is expected to be out of reach in this container, and a
censored or OOM-killed cell is **retained and reported as a bound, never
re-rolled or replaced** (Amendment 36's rule, and `docs/experiment-seeds.md`).

## 3. Kill rule and how the fork is decided (fixed before outcomes)

From Spec A, applied to what `m = 3` actually admits:

- **"Algebraic / fundamental for this formulation"** requires the observed
  terminating degree to sit *at* the governing bound **and** the solver to
  run above ~50% of the host's peak on a sparse or block-Wiedemann path. At
  `m = 3` there is no `D_reg`, so "at the bound" is read against the syzygy
  first fall degree measured on the same prime.
- **"Implementation gap"** if the observed degree runs above that bound, or
  the attainment is far below peak. `[pcc:unverified]`
- Either verdict is a valid recorded outcome. Neither is an improvement over
  rho, and neither licenses a claim about the full pipeline.

## 4. Axis 2 and its blockers

Axis 2 (machine attainment) is **partly blocked in this container, and the
blockers are recorded rather than worked around**:

| Need | Tool | State here |
| --- | --- | --- |
| %-of-peak with hardware counters | `perf` | **absent** |
| Reference F4 on the byte-identical system | Magma / `msolve` / `cocoa5` | **all absent** |
| Roofline / counted-ops attainment | `tools/optlevel/run.sh` | present; PMU-free fallback untested |

So Axis 2 here is limited to counted operations (`muladds`) and wall time
from the instrument's own rows, plus a `--export-magma-rows` artifact that an
off-host reference solver can run later. The reference-solver arm is
**exported, not executed**; `%`-of-peak against a measured roofline is
**not attempted** in this container. That is a gap in Spec A's Axis 2, stated
as such.

### Resume-checkpoint blocker (recorded, not bypassed silently)

`scripts/checkpoint.sh gate` cannot pass in this container. Verbatim:

```
checkpoint: no way to upload: no AWS profile 'ecc-challenges-new', no CHECKPOINT_UPLOAD_TOKEN, no /root/.config/checkpoint/upload-token
checkpoint: cannot upload, so nothing was checkpointed
```

Three independent causes, each checked: no `CHECKPOINT_UPLOAD_TOKEN` in the
environment; no `/root/.config/checkpoint/upload-token`; no `aws` executable
(so even the script's ambient-keys branch, which requires `command -v aws`,
cannot be taken), and the ambient `AWS_ACCESS_KEY_ID` / `AWS_SECRET_ACCESS_KEY`
are the agent proxy's `proxy-…` placeholders, with S3 not among the proxy's
authenticated hosts. This is the same blocker recorded in
`research/h113_binary_trinary_winding_20261117/RUN_BLOCKED.md` and
`research/full_jacobian_ic_rp_20261114/PROGRESS.md`.

What was done instead, so the requirement's *purpose* is still met:
`.resume/RESUME.md` was rewritten for this effort and **committed to Git**
(commit `17896a5125`) and pushed, so a fresh session can resume Spec A from
it. That is the durable medium available here — and note the checkpoint
token is write-only by design (`scripts/checkpoint.sh`: it "can write (not
read, list or delete)"), so a session like this one could not have *restored*
from S3 in any case. The run itself carries `CHECKPOINT_SKIP=<reason>`, which
appends a bypass entry to `pcc/ledger.jsonl` via `tools/pcc/pcc.py`, so the
skip is recorded and not invisible (`docs/SABOTAGE_RESISTANCE.md`, I6).

## 5. Sources checked

- `research/prime_field_best_lead_runspecs_20261210/README.md` (Spec A).
- `isogeny-labs/workspace:docs/notes/prime-field-lead-assessment-20261121.md`.
- `research/notes/index-calculus/RESEARCH_PKM_TOWER_ORACLE.md` §5.2 (the
  pre-registered measurement this instrument runs), §11 (tower engine).
- `research/pkm_tower_pilot_20260924/` (README and `runs/`, the committed
  `m = 3` observed rows), `research/pkm_tower_round2_20260925/`.
- `research/prime_fall_degree_20261027/PREREGISTRATION.md` Amendment 36 and
  `results/A36/kummer-m3.jsonl` (the committed bound rows).
- `research/ic_next10_20261014/03-pkm-degree/README.md` §2.4.
- `research/notes/index-calculus/RESEARCH_INDEX_CALCULUS_FACTOR_BASE.md`
  §3.2–3.3 (why LFD does not port over `F_p`).
- `examples/pkm_tower_pilot.rs` (instrument header and `measure_dreg`).

## 6. Results

Run 2026-12-15 in this container. Seed **1347112276** on every row,
`p = 786433`, `m = 3`, `kummer`, `tower` control, `--verify` passing with
`planted_violations: 0` on every invocation. Full tables: `TABLES.md`
(regenerate with `python3 tabulate.py`). Rows: `dreg-m3-fp20.jsonl`,
`f4-m3-fp20-t2t3.jsonl`, `f4-m3-fp20-t4.jsonl`,
`tower-m3-fp20-t4-trace.jsonl`, `tower-m3-fp20-t5.jsonl`. Host roofline:
`host-roofline.json`. Reference-solver scripts: `magma/`. Figure:
`spec-a-ladder.svg` and `.pdf`, regenerated by `figure.py` from the
rows alone (the raster render is `--png PATH`, deliberately not committed: a
`.png` over 64 KiB is a data file under `.artifacts/config.json` and belongs
in the object store, which this container cannot write to for want of `aws`) (the censored dense `t = 5` cell is drawn as the series running
off the panel, never as a point, because it has no measured value).

All figures `[pcc:unverified]`.

### 6.1 Axis 1 — the paired ladder at one prime

| `t` | `N` | `D_obs` | engine | `ffd_syz^K` | `D_reg` | `D_obs − ffd` |
| --- | --- | --- | --- | --- | --- | --- |
| 2 | 6 | **5** | `f4_fp` | 4 | none (HF flat at 24) | 1 |
| 3 | 9 | **6** | `f4_fp` | 4 | none (HF flat at 192) | 2 |
| 4 | 12 | **6** | `f4_fp`, and `f4_fp_tower` agrees | 4 | none (HF settling at 1536) | 2 |
| 5 | 15 | **7** | `f4_fp_tower` | 4 | `> 14`, censored | 3 |

Three things follow, and the first is the lead's central question.

1. **The solving degree grows with tower height; it does not plateau.** The
   ladder is 5, 6, 6, 7. `D_obs = 4 + ⌈t/2⌉` reproduces all four cells
   exactly — stated as a fit on four points, not a law. An earlier reading of
   this directory's `t ≤ 4` rows as a plateau at 6 was wrong, and `t = 5` is
   what corrected it.
2. **The syzygy first fall degree does not predict it.** `ffd_syz^K` is
   **flat at 4** across `t = 2…5` while `D_obs` climbs, so the gap *widens*
   (1, 2, 2, 3). This bears on Amendment 36's H-SYZ question for the `m = 3`
   Kummer ladder, in the negative.
3. **There is no `D_reg` to be at.** At `t = 2, 3, 4` the Hilbert function
   settles at a positive value (24, 192, 1536), i.e. the top-degree ideal is
   positive-dimensional at infinity, so no degree of regularity exists. At
   `t = 5` `HF` is still falling at the `--hky-cmax 14` cutoff
   (`… 13937 > 12821 > 12406`), so that cell is reported as a **bound**,
   `D_reg > 14`, and nothing is concluded from it.

So Spec A's "degree already sits at the governing bound" branch is **not**
satisfied: the observed degree runs 1–3 above the only bound that exists,
and the bound does not track it.

### 6.2 New: `t = 5` has a row now

`research/pkm_tower_pilot_20260924/README.md` run `C1` recorded `m = 3`,
`t = 5` (`N = 15`) as **aborted on allocation failure** in the dense `f4_fp`
in 13 GB, with an empty `.jsonl` and no row. Both are reproduced and
extended here:

- Dense `f4_fp` at `t = 5`: **still dies**, under a deliberate
  `ulimit -v 13500000` so the blow-up fails cleanly instead of OOM-killing
  the container. Controlled: the *same cap* leaves `t = 4` finishing normally
  in 2.8 s, so the `t = 5` failure is the system's size and not the cap.
  Reported as a censored cell; no row.
- Sparse `f4_fp_tower` at `t = 5`: **completes** — 303 s, 31 steps,
  `D_obs = 7`, `degree_reached` 8, `max_rows` 52129, `max_cols` 35617,
  `max_cols_to_solution` 31397, `basis_len` 18, inside the same cap. At
  `t = 4` that engine peaks at **112 MB** against dense F4's multi-GB
  footprint.

That cell is this directory's one genuinely new measurement, and it is the
cell that overturned the plateau reading.

Caveat, stated rather than smoothed: the `t = 5` draw is a **consistent**
system (`inconsistent: false`, a real decomposition) while `t = 2…4` here are
**refutations**. The committed A2 rows show the same degree for planted and
inconsistent targets at a given `t`, so the confound looks small, but it is
not controlled in this directory and one draw is one draw.

### 6.3 Axis 2 — attainment, as far as it can be taken here

From the `--trace` step stats at `t = 4` (`tower-m3-fp20-t4-trace.jsonl`),
summed over all 18 steps:

- **1.0596e10 counted multiply-adds in 2.617 s = 4.05e9 ops/s.**
- The degree-6 steps carry **81.9%** of all operations; one step (step 15,
  904 ms) carries **47%**.
- **The solve is essentially serial**: `RAYON_NUM_THREADS=1` takes 3604 ms
  against 2617 ms on 4 threads, a 1.38× scaling. So single-core is the right
  ceiling to compare against.

What the counter counts was read from the source rather than assumed:
`f4_fp_tower::sub` returns `b.len()` and `axpy`s into a `u64` accumulator
(`acc: &mut [u64]`), so one counted operation is a **`u64` multiply-accumulate
with deferred reduction**, not a full modular multiply-add. For a 20-bit
prime that is the right model — products are 40 bits and many accumulate
before a reduction. The matching ceiling from `host-roofline.json` is
`muladd_u64`, **1.004e10 ops/s/core**:

> **4.05e9 / 1.004e10 = 40.3% of the host's single-core `u64` multiply-add
> ceiling.**

For contrast, the same rate against `modmuladd_p31` (3.86e9/core) would read
105%, which is how it was noticed that the counter is not a modular-op
counter. Quoting the `modmuladd_p31` figure would have been wrong.

Blockers on this axis, unresolved and not worked around:

- `perf` is absent (`optlevel probe`: `no working perf binary`), so there is
  no PMU cross-check of the counted-op rate; the host also reports
  `VIRTUALIZED` and `CLOCK_UNSTABLE`, so the ceiling itself is approximate.
- Magma, `msolve` and `cocoa5` are absent, so the reference-solver arm is
  **exported and not executed**: `magma/` holds the two generated scripts for
  the `t = 4` rows (`pkm_kummer_p786433_m3_t4_x151379`,
  `…_x130557`), ready to run off-host. Their `ours_muladds` is `null`,
  because the dense `f4_fp` arm reports no operation count at all — only the
  tower engine does.
- Thread pinning, repeats and an A/A check were not done; 40.3% is one
  measurement on one cell, not an interval.

### 6.4 Verdict on Spec A's fork

**Neither branch as the spec states them, and that is the finding.**

- Not "already at the bound": the terminating degree runs 1–3 above the
  syzygy first fall degree, and no `D_reg` exists to be pinned at (§6.1).
- Not a gross implementation gap either: the inner loop is at ~40% of the
  host's single-core ceiling for the operation it actually performs (§6.3).
  Perfect vectorisation of that loop is worth a factor of about 2.5, not
  orders of magnitude.

What binds is a third mechanism the fork does not name: **both the degree and
the width grow with tower height at once.** `max_cols` at the terminating
degree runs 368 → 3285 → 12314 on dense F4 (`t = 2, 3, 4`, ≈ ×3.7 per level)
and 5019 → 35617 on the tower engine (`t = 4, 5`, ×7.1), while the degree
itself creeps up by about 1 per two levels. Cost at the top degree scales
like a power of the width, so the two compound. Reducing the solver's
constant does not touch either.

The practical consequence for the lead, and the honest limit of it: the
sparse tower engine buys **one more tower level** at `m = 3` on this host:
`t = 5` completes on it inside a 13.5 GB cap in 303 s, where dense F4 cannot
allocate at all. (Its own peak memory was not recorded — `--trace` was off
for that run; the `t = 4` trace peaks at 112 MB.) `[pcc:unverified]` One level is worth having
and is not a change in the exponent. Nothing here beats, or
bears on, matched negation-map Pollard rho; nothing here is a pipeline
result; no `S` is reported.

### 6.5 What would move this next

In the order a following session should take them, given what is now known:

1. Extend the ladder to `t = 6, 7` on `f4_fp_tower` to test
   `D_obs = 4 + ⌈t/2⌉` where it predicts 7 and 8. Four points do not fix a
   trend, and this is the cheapest decisive test of the lead's central
   question.
2. Control the consistent/refutation confound at one `t` (both target kinds,
   several draws), so §6.1's ladder is not read off mixed system types.
3. Run the exported `magma/` scripts on a host that has Magma or `msolve`,
   to price this engine against a reference F4 on the byte-identical system.
4. Re-run Axis 2 with `perf` present, pinned threads and repeats, for an
   attainment interval rather than a point.
5. Raise `--hky-cmax` above 14 at `t = 5` to decide `D_reg` there instead of
   bounding it.

## 7. Review response and interpretation qualifications (2026-12-15, post-outcome)

Appended after an independent protocol review on PR #8423
(comment 7753100934, pinned at `0c7a8ac0d3`). §1–6 above are left as
written, including the parts this section corrects; the corrections live
here so the frozen record and its amendment stay separable. The review's
points are taken in order, each checked rather than accepted. Everything
below is `[pcc:unverified]`.

### 7.1 The decision rule was wrong, and §6.4's verdict with it — sustained

The review holds that a syzygy first fall degree is **not** a bound on the
terminating solving degree, so a gap between them licenses no conclusion. It
gives a counterexample; I reproduced it independently in a CAS rather than
taking it on trust. With inputs `x²`, `x² + y`, `a² − b`, `ab − 1` in
degree-compatible grevlex (`a` before `b`), the reduced basis is

    {a² − b,  ab − 1,  b² − a,  x²,  y}

`x²` and `x² + y` drop to `y` at degree **2**, so the first fall is 2; but
`b² − a` arises only from `b(a² − b) − a(ab − 1) = a − b²`, a degree-**3**
combination, and no degree-2 Macaulay row combination produces a leading
monomial `b²`. So first fall 2, solving degree 3, with nothing wrong with the
solver. The inference is invalid in general, and §6.4's

> "Not 'already at the bound': the terminating degree runs 1–3 above the
> syzygy first fall degree"

does **not** establish that the wall is not fundamental. **§6.4's verdict is
withdrawn and replaced by: Axis 1's fork is _inconclusive_.** The kill rule
needs an upper bound on the solving degree; at `m = 3` no `D_reg` exists to
supply one, and `ffd_syz` cannot stand in for it. Deciding the fork needs a
genuine upper bound (a Hilbert-series or geometric certificate), which this
directory does not have.

What survives untouched is the measurement, which is what the review itself
says it does not dispute: **`D_obs` = 5, 6, 6, 7 at `t` = 2, 3, 4, 5** on the
Kummer arm at `p = 786433`, seed 1347112276, with `t = 2, 3` reproducing the
committed A2 rows and both engines agreeing at `t = 4`. The §6.1 claim that
the degree grows with tower height rests on those four numbers, not on the
`ffd` comparison, and §7.5 qualifies how far it generalises.

### 7.2 The Hilbert-function plateau is evidence, not proof — sustained

§6.1 called `t ≤ 4` "positive-dimensional at infinity". A finite non-zero
Hilbert function through `d = 14` does not prove non-vanishing at every
higher degree; that needs a Hilbert-series or geometric certificate, which
was not computed. `[pcc:unverified]` What is true is narrower: by Amendment 36's own
pre-registered reading rule ("reads *no D_reg* where `HF` does not reach 0
and is non-decreasing over its last three degrees"), these cells read as
no `D_reg`. That is a **reading rule applied to a bounded computation**, not
a theorem. Read every "none" in §6.1's `D_reg` column that way. The `t = 5`
cell was already reported as a bound, which §7 leaves as the correct
treatment.

### 7.3 Axis 2's reference arm does not meet the spec — sustained

Spec A asks for a reference-solver op-count "on the byte-identical **Macaulay
matrix**". `--export-magma-rows` rebuilds the *polynomial system* from the
row's parameters and emits a Magma `GroebnerBasis` script
(`examples/pkm_tower_pilot.rs` header lines 79–85, implementation ≈4075–4142).
It does not export an F4 round matrix. So `magma/` is a **system-level**
reference, not the matrix-level reference the spec names, and even executed
off-host it would not discharge that requirement. §6.3 called it "the
byte-identical system", which is accurate for what it is and was the wrong
thing to offer against a requirement written about the matrix. Recorded as
**not met**, with no substitute claimed.

### 7.4 The attainment figure is indicative, not a verified %-of-peak — sustained in part

The counted operations and the wall time are both measured, and the ceiling
is measured by `tools/optlevel/run.sh calibrate`, so 40.3% is not inferred
"from wall time alone". But the step that maps the instrument's counter onto
the `muladd_u64` kernel class is an **inference from reading
`f4_fp_tower::sub`**, not a verified equivalence: the counter increments by
the row length, and whether each such increment costs one of optlevel's
`muladd_u64` operations is not established. `[pcc:unverified]` With no PMU, one cell, one run
and no interval, treat 40.3% as **indicative of order, not a verified
attainment figure**. It is not strong enough to carry the ">50% of peak"
half of the kill rule in either direction — which §7.1 has already made moot.

### 7.5 A sibling arm reports a different degree at the same cell — important

Not raised in the review; found while checking it, and it bears directly on
§6.1. `research/prime_field_pkm_tower_m3_n21_20261214/` (PR #8313,
2026-12-14) ran `examples/pkm_symmetric_tower --p 786433 --m 3 --t-min 5
--t-max-m3 5 --random 2 --arms symmetric` — the **same prime, same `m`, same
`t`, same `N` = 15** — and recorded `D = 6, 6` on two targets with
`max_cols = 10,532`. This directory's Kummer arm records `D = 7` with
`max_cols = 35,617`.

These are different systems (the symmetric arm versus the Kummer tower
presentation), so both can be correct, and the Dec-14 report frames the
lab's open question as precisely "`D = 6` (bounded) against `D = 7` (the
staircase continues)". Three things follow, and they narrow §6.1:

- The ladder 5, 6, 6, 7 is **arm-specific**. It is the Kummer tower arm's
  ladder, not "the PKM solving degree".
- A sibling arm at the same cell sits at 6, so this directory must not be
  read as having settled that question for the lead as a whole.
- The two runs also differ in draw count (two targets there, one here) and
  in satisfiability (their `t = 5` draws against this one, which is a
  consistent system, §6.2's stated confound).

A second Kummer draw at `t = 5` was run to separate the draw-count factor;
its outcome is in §7.6.

### 7.6 Second `t = 5` draw: `D = 7` holds, and the satisfiability confound closes

`tower-m3-fp20-t5-r2.jsonl`, same prime, same seed stream, `--random 2`:

| draw | `D_obs` | `D_reached` | `max_rows` | `max_cols` | `basis_len` | kind | ms |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | **7** | 8 | 52129 | 35617 | 18 | consistent (solve) | 268783 |
| 2 | **7** | 7 | 52129 | 31397 | 1 | inconsistent (refutation) | 255433 |

Two things close here.

- **The draw count was not the explanation.** Both draws give `D = 7`, and
  draw 1 reproduces the earlier `--random 1` row exactly (`D = 7`, reached 8,
  `max_cols` 35617, `basis_len` 18), as the shared seed stream requires. So
  the `D = 6` the symmetric arm records at the same `(p, m, t)` (§7.5) is not
  a one-draw artefact of this directory; the two arms differ because they are
  different systems.
- **§6.2's stated confound is resolved at `t = 5`.** The degree is 7 for a
  consistent solve *and* for a refutation, so the ladder's top rung does not
  depend on which kind of target was drawn. (`t = 2, 3, 4` here remain
  refutations; the committed A2 rows give the same degree for planted and
  inconsistent targets at those heights.)

This does not revive §6.4's withdrawn verdict — §7.1 withdrew it on the
decision rule, which more draws cannot repair. It strengthens only the
measured ladder, and only for the Kummer arm.

### 7.7 Seed discipline is weaker than the pre-registration claimed — sustained

§2 cites `docs/experiment-seeds.md`. What was actually done is narrower: the
instrument's **default** master seed (`0x504B4D54`, source line 3310) with a
per-cell seed derived as an XOR of kind, `m`, `t` and `g`
(lines ≈3708–3713), and one `StdRng` supplying tower, curve, targets and
system construction sequentially (≈3713–3754). That is reproducible and it
is recorded (1347112276 on every row), but it is **not** the policy's
domain-separated per-replicate/instance/phase streams, and this directory
demonstrates no independent replicate panel, no canonical paired-input
hashes and no independent replay. A recorded default seed does not by itself
establish matched workload equality. Recorded as a **gap**; the §2 citation
was too strong.

### 7.8 Scope: this is `fp20`, and it does not carry to M31 — sustained

`p = 786433` is a historical 20-bit diagnostic rung, not M31. The Kummer
construction needs `2^t | p − 1`, and `v₂(2³¹ − 1 − 1) = 1` (checked), so it
reaches only `t ≤ 1` at M31 and this ladder does not transfer there. Nothing
in this directory substitutes for M31-lane work or licenses replacing that
lane's field.

### 7.9 This does not reopen the stopped PKM route — acknowledged

The review notes an owner stop on the PKM route recorded 2026-12-01
(`crypto-autoresearcher#3577`), a repository outside this session's access,
so the record was not read directly and is taken as stated. This directory is
a stage diagnostic of the solver axis run under Spec A of an already-landed
dispatch card; it reports no `S`, prices no pipeline, and is **not** a
resumption of that route. Nothing here should be read as reopening it.

### 7.10 What §6 should now be read as claiming

- **Stands:** the four measured Kummer-arm degrees and their Macaulay shapes;
  the engine agreement at `t = 4`; the reproduction of the committed `t = 2, 3`
  rows; the `t = 5` row, where dense F4 cannot allocate and the sparse engine
  completes, with its memory-cap control; the counted-operation totals. The
  `t = 5` degree is now two draws, one consistent and one refutation, both 7
  (§7.6), which also closes §6.2's satisfiability confound at that height.
- **Qualified:** the degree-growth reading (arm-specific, §7.5); the `D_reg`
  "none" entries (a reading rule, §7.2); the 40.3% figure (indicative,
  §7.4); seed discipline (§7.7); scope (§7.8).
- **Withdrawn:** §6.4's verdict that neither branch of the kill rule holds.
  The fork is **inconclusive** on this evidence, and §6.5's next steps should
  be read with an upper-bound certificate added as the item that would
  actually decide it.
