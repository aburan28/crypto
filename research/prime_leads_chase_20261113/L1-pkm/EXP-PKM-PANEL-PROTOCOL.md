# EXP-PKM-PANEL — the corrected sparse PKM relation-finder panel

**Status: FROZEN 2026-12-19** (branch `opencode/pkm-l1-gap-20261219`, PR #8635,
conductor T-789). No cell, control or run of this protocol has executed yet.
Every prediction below was fixed before any run; nothing here is a result.

Sources for the frozen interface:

- `L1-CLOSURE-RECOVERY.md` §5–§7 (verdict UNRECOVERABLE; native replacement
  spec; validation obligations; re-import rule) — commit `fbe9416274`.
- `CONTINUATION_PROTOCOL.md` §A1–A3 (load-bearing quantity, frozen panel,
  decision rule) — lines 46–137.
- `research/prime_norm_rank_20261112/cost-floor-report/NEXT_TEST.md`
  lines 10–22 (replacement authorization, identity preservation, workload
  separation, required records) and the budget note (isolab budget exhausted).
- `PROTOCOL.md` (pin-verified frozen algorithm source),
  `scripts/indep_closure.py` and `scripts/gen.py` (pins verify OK),
  committed `decisive/*.closure*.jsonl` records (surviving evidence),
  `D83_VERDICT.md`, torus `pc_closure` crate
  (`research/pkm_torus_tower_20261114/closure/`) as CLI/dependency template.

## Questions

1. **Does actual positive sparse work — including witness extraction and every
   downstream charge — scale below `B^3.5` in the most optimistic all-output
   reading?** (`CONTINUATION_PROTOCOL.md` A1: the load-bearing quantity is the
   complete charged work `c(B) = B^(gamma + o(1))` of one sparse solver
   invocation at arity `m = 8`, factor-base size `B = 2^t`.) Solving degree
   alone cannot answer it.
2. **Can a native replacement of the lost L1 closure source pass the §5.3
   validation obligations**, so that Panel A may run at all?
3. **Does the D(8,3) level-9 closure complete under the frozen local resource
   model**, deciding `m = 8` as SURVIVE (`D = 9` exact) or KILL (`D ≥ 10`) —
   as a parallel diagnostic that never substitutes for Panel A?

## Prior art (what this does NOT re-run)

- **Rounds 1–7 of the F4 solving-degree campaign**
  (`research/notes/index-calculus/RESEARCH_PKM_TOWER_ORACLE.md`,
  `source:13c233fff93bab742d135ed6c12bb7b6`): the degree axis is measured;
  this panel measures charged relation-finding work on the native closure
  replacement, not F4 degrees. Round 7's corrected `E = 0.621` supersedes the
  withdrawn `0.43`.
- **D83_VERDICT**: `D(8,3)` is certified only as `D ≥ 9` (level 8 complete
  without 1; level 9 censored after 3 h / ~132 GB); msolve's uncertified F4
  evidence leans `D ≥ 10`. The level-9 completion here runs once, under the
  frozen resource model, as a diagnostic (§Phase 2d).
- **Stopped `m ≥ 8` cells** (owner decision 2026-12-01, "no further PKM
  cells"): not reopened. The lead record
  (`LEAD-ICP-pkm-tower-algebraic-oracle.yaml`,
  `source:0ac2e5271a2e8868d253203f0f6976ab`) is `exhausted_at_scale` with two
  `revisit_when` triggers; trigger 2 governs this panel and nothing else.
- **PR #8520 solver-axis diagnostics**: not duplicated.
- **PKM chain-Gröbner problem record**: cited by the Goal 4 protocol; not a
  cell of this panel.

## Mechanism (frozen)

### Phase 0 — native closure replacement (prerequisite for everything)

Per `L1-CLOSURE-RECOVERY.md` §5.1–§5.2. The lost source is unrecoverable
(§1 verdict); this is the only path to Panel A (§6.4 of the recovery record).

- **Implementation**: a new Rust crate (small-crate tooling per `AGENTS.md`),
  at `research/prime_leads_chase_20261113/L1-pkm/native-closure/`, binary
  `pc_closure` as a drop-in CLI replacement. Dependencies: `serde` +
  `serde_json` only. Release profile: `opt-level 3`, `lto`,
  `codegen-units 1` (torus template). The original path
  `L1-pkm/closure/` is NOT reused: any resurfacing copy must hash to pins
  `d045562b…` / `181ccc86…` (recovery record §7).
- **Frozen algorithm** = `scripts/indep_closure.py`'s `mulv` loop to a fixpoint
  with full RREF:
  - Ring: tower normal form `F_p[Z/2^t]^{⊗m}[u_0..u_{k-1}]`,
    `k = max(m−2, 0)`, requires `(p−1) mod 2^t == 0`.
  - Block monomial degree = **popcount** of the block exponent; aux `u_j`
    degree = exponent; total degree = `Σ_i popcount(e_i) + Σ_j exp(u_j)`.
  - Variables: `m·t` block variables (`v = i·t + j` acts by
    `e_i = (e_i + 2^j) mod 2^t` — **wraparound**, not the torus crate's raw
    exponent increment) plus `k` aux variables (add 1).
  - `W_D` = smallest `F_p`-linear space containing the generators, closed under
    `h → NF(v·h)` for every variable `v` and every `h ∈ W_D` with
    `deg h ≤ D−1`; expand every row whose nonzero-column support has max
    degree ≤ `D−1` by all `m·t + k` variables; full RREF to fixpoint (stop
    when rank stops growing).
  - Certified `D` = least `D` with `1 ∈ W_D`; exactness certificate
    `1 ∉ W_{D−1}`; a capped run reports `D ≥ D′` (censored), never more.
  - **Sparse rows are the memory lever** (the pod implementation needed
    ~140 GB+ for level 9; the slice cap is 42.95 GB): rows are stored as
    sparse (column, value) lists; reduction operates on sparsity; no dense
    `cols × pivots` allocation anywhere. This is a frozen implementation
    requirement, not an optimization target.
- **Input**: the `gen.py` system JSON
  (`{"p", "m", "t", "k" (optional, default max(m−2,0)), "polys"}`, monomial
  keys = `m` block exponents + `k` aux exponents, coefficients mod `p`).
- **Output record contract** — JSONL, one record per level, with exactly the
  committed `decisive/*.closure*.jsonl` fields (verified against
  `p16801793_m8_t3_s1_random.closure3.jsonl`): `level, candidates, zero,
  new_pivots, pivots, cols_le_D, entries, secs, total_secs, one_in_W,
  aborted, vmhwm_kb, pivots_by_deg` (per-degree pivot histogram), plus a
  final summary record carrying `certified_D` or `censored_D_ge`.
  `vmhwm_kb` is read from `/proc/self/status` `VmHWM`; `aborted` is true iff
  a cap or the wall limit stopped the run.
- **CLI** (torus template, per `scripts/run_grid_native.sh` invocation
  pattern): `pc_closure --system FILE [--dmin D] [--dmax D] [--out FILE]
  [--quiet]`; `--dmax` set by the column-count budget of the resource model
  below; timeout honored; exit code + one progress line per level.
- **No Python research entry points.** `indep_closure.py` runs only as the
  independent dense cross-check oracle of Phase 1 (pin verified); every new
  generator, checker, driver and replayer is Rust.

### Phase 1 — validation per §5.3 (gate for Panel A; frozen list)

All of the following must pass before any Panel A cell runs:

1. **Cross-check**: native replacement vs `indep_closure.py` on tiny cells —
   the two representations must agree on rank, `one_in_W` and `D`.
2. **Positive controls reproduce exactly** (`PROTOCOL.md` Controls):
   `m = 2 → D = 5 (t ≥ 6)`, `m3 t3 → 6`, `m4 t2 → 6`, `m4 t3 → 7`.
3. **Planted (consistent) targets show no spurious `1`**, against the
   committed planted control
   `decisive/p16801793_m8_t3_s1_planted.closure3.jsonl`.
4. **Byte-identical polynomial inputs** between the pinned generator (`gen.py`,
   pin verified) and the replacement run; exact curve/subgroup/target/
   factor-base identities preserved.
5. **Tower normal form and filtered-basis degree semantics cross-checked**
   before any nonmembership output is treated as a degree certificate.
6. **Committed-fixture replay**: every committed `decisive/*.closure*.jsonl`
   cell that the replacement can reach within the resource model is replayed;
   the record fields must match the committed record (pivot counts,
   `cols_le_D`, `one_in_W` per level; censored cells must censor, not
   over-claim).
7. **Censoring discipline**: time/RAM caps are censored, not higher-degree
   proofs (NEXT_TEST.md workload separation).
8. **Field family**: binary Kummer base needs `2^t | p−1`; no extrapolation to
   arbitrary prime fields without a construction and its cost.

**Phase 0 kill condition**: any control that fails after a fix attempt stops
the panel; the replacement is not used and the panel reports BLOCKED with the
exact failing control. A failing control is never skipped to continue.

### Phase 2 — Panel A per `CONTINUATION_PROTOCOL.md` A2/A3 (frozen design)

(a) **Family.** A growing family of primes with `2^t | p−1`, `B = 2^t`, and
ratios `log_B p` bracketing 7, 8 and 9 at arity **`m = 8`** (A1 fixes the
arity). Ratio 7 = optimistic whole-batch boundary; ratio 8 separates
one-output from all-output behavior; ratio 9 keeps naturally unsatisfiable
targets in the panel. Start with the smallest native-replayable cells — the
committed `p = 40961` and `p = 16801793` fixtures are interface controls, not
panel cells. Tuning cells at `t ∈ {3, 4}`; **two held-out larger `t` values
(`t ∈ {5, 6}`) are required before any slope fit** (A2).

(b) **Cell list freezing.** The exact `(p, t, m = 8, seed)` cell list is
frozen in a fixture-manifest commit (`L1-pkm/panel/fixtures/panel-a.json`,
including the prime-selection output and its native tool receipt) **before**
any Panel A closure run. Selection procedure frozen here: for each tuning/held
out `t`, take the smallest primes `p ≡ 1 (mod 2^t)` bracketing each threshold
`2^(7t)`, `2^(8t)`, `2^(9t)` from both sides where they exist, plus the
committed-fixture cells as controls.

(c) **Targets and per-cell records.** Natural `R = aP + bQ` targets generated
online from hidden-answer DLP instances, answer hidden from the solver; keep
both satisfiable and unsatisfiable natural targets; planted decompositions are
interface controls only and never enter the attack fit. For every cell record
(A2 list): every sparse matrix dimension and nonzero count, arithmetic work,
round degree, wall/CPU time, peak RSS, cap/censoring, invocation count
(≥ 1, counted), extracted decompositions, distinct useful rows, rank
increment.

(d) **D(8,3) level-9 diagnostic.** `m = 8, t = 3, p = 16801793, seed 1`
level-9 closure, run once under the frozen resource model below, **after**
Phase 1 passes, in parallel with (never substituted for) Panel A. Outcomes:
`1 ∈ W_9` exact → `m = 8` SURVIVE (σ = 0.125 < α*(8,1) = 0.156);
`1 ∉ W_9` → `m = 8` KILL (`D ≥ 10`); censored → undecided, recorded as such
(no further paid runs authorized; a `backlog/` card is the only follow-up).

(e) **Charging.** Complete charged work per NEXT_TEST.md + A2: factor-base
generation, target masks, signs, rejected candidates, solver setup (charged
per invocation; invocation count ≥ 1 recorded), witness extraction, relation
filtering, linear algebra, and final `[x]P = Q` verification. Repeated
targets/caches are charged or labelled secondary; no free precomputation or
cross-target amortization. Reusable setup is charged separately and must
satisfy the same chosen-parameter exponent budget (A1).

(f) **Reference.** Compare the complete projection with a protocol-matched
rho reference in the same unit (A2). The comparison implementation for the
closure step: `indep_closure.py` on small cells (§5.3.1); on panel cells too
large for the dense Python oracle, the comparison is the committed pod records
on overlapping fixtures plus a native Rust re-verification of every witness
and relation. msolve remains the uncertified upper bound for the solving
degree (AMENDMENTS A2) — cited, not run.

### Phase 3 — verdict per A3 (frozen, quoted)

- **ADVANCE:** all correctness/replay controls pass; the two largest uncensored
  held-out sizes contain natural positive solves; useful-output rank is
  recorded; and the upper confidence bound for complete per-call work has
  `gamma < 3.5` in the optimistic all-output model. Promotion to an attack
  claim additionally requires the full projected exponent below the matched
  rho bound.
- **KILL this sparse mechanism at measured scale:** the lower confidence bound
  has `gamma >= 3.5`, or output/rank/setup charges force total exponent at
  least `1/2` on the preregistered family.
- **INCONCLUSIVE:** top cells censor, natural positives are absent, source
  replay fails, or the interval straddles the gate.

## Resource model (frozen)

- **Local only.** The isolab budget is exhausted (NEXT_TEST.md): no new paid
  job, timing campaign or budget override is authorized. All runs are local.
- **Caps.** Each closure invocation runs under `exp compute`
  (`experiments-compute.slice`), with a frozen memory cap of **40 GB**
  (below the measured `experiments.slice` `memory.max` of 42,949,672,960 B =
  42.95 GB, leaving headroom for co-running jobs) and a wall cap of
  **6 h** per Panel A cell invocation. The D(8,3) level-9 diagnostic:
  **3 h** wall cap, same as the original censoring, same 40 GB cap.
- **Caps are frozen.** If a cell's projected footprint exceeds the cap at
  some level, the run **censors** (reports `D ≥ D′`); caps are never raised
  (resource rule: reduce footprint, ask the user before changing limits).
- **Sequential runs.** One closure process at a time on this machine (the G3
  replay lesson: each dense phase peaked ~27 GB and a second concurrent
  process OOMs the compute slice). Long runs go through
  `scripts/checkpoint.sh` + `exp compute --durable --name <job>` with
  per-level checkpoint resume (the JSONL record stream is the checkpoint:
  a resumed run replays committed levels and continues).
- **Column budget.** The per-level `--dmax` column-count budget is frozen in
  the fixture manifest from the 40 GB cap and the sparse row-width bound
  measured on the committed fixtures; it is recorded in the run's manifest.

## Scope (frozen)

- Prime fields with `2^t | p−1` only (binary Kummer base requirement);
  no extrapolation beyond the family without a construction and its cost.
- Stopped `m ≥ 8` cells stay stopped; PR #8520 diagnostics not duplicated;
  PRs #8620/#8626 untouched.
- No `PCC-*` claims without a coordinate-only evaluator (the G3.3 pattern);
  no leaderboard, `benchmarks/` or speed claims without the repo gates.
- Wall-clock numbers are practicality notes; the metric is counted work
  (operations, matrix dimensions, nonzeros, rank increments).

## Fixtures and seeds (frozen)

- Pinned generator: `scripts/gen.py` (pin verified); byte-identical inputs
  between generator and replacement run (§5.3.4).
- Committed decisive fixtures
  (`p40961`: m4t4, m5t3, m6t2, m6t3, m7t2, m8t2; `p16801793`: m8t3 random +
  planted) are interface controls and replay targets, never attack-fit cells.
- Panel A cell list frozen per §Phase 2(b) in a manifest commit before any
  Panel A run. Seed policy per `docs/experiment-seeds.md`: complete seed
  manifest frozen before outcomes; fresh held-out validation seeds after
  tuning; every logical random stream recorded; replay checked before any
  result is called reproducible.

## Frozen predictions (fixed before any run)

- **P1**: the native replacement passes all eight §5.3 controls, including
  exact reproduction of the four positive controls. Falsifier: any control
  mismatch after fixes → panel BLOCKED (Phase 0 kill).
- **P2**: the sparse-row implementation holds D(8,3) level 9 under the 40 GB
  cap (level 8 peaked at 5.88 GB / ~14M columns in the pod record; level 9
  is ~43.7M columns there, and sparsity is the lever). Falsifier: censoring
  at level 9 → diagnostic undecided, recorded, no cap raised.
- **P3**: fitted `gamma` from complete per-call charges at the ratio-8/9
  tuning cells lies in `[2.0, 5.0]`. Falsifier: a fit outside the band →
  audit the charging ledger before any A3 verdict (a fit outside the band is
  suspect accounting, not yet a verdict).
- **P4**: per-call charged work at the ratio-7 cells is below the ratio-9
  cells at the same `t` (monotonicity of the optimistic-boundary family).
  Falsifier: inversion → recorded as measured; it weakens the whole-batch
  boundary reading but does not block the panel.

## Charged ledger (frozen)

One ledger row per cell (NEXT_TEST.md required records): exact
field/curve/subgroup/target/factor-base identities; seed manifest reference;
invocation count; per-phase charges per §Phase 2(e); sparse matrix dims and
nonzeros per level; round degree; wall/CPU; peak RSS; cap/censoring status;
extracted decompositions; distinct useful rows; rank increment; `[x]P = Q`
verification result. Reusable setup rows are separate and labelled.

## Record schemas (frozen)

- Closure records: the §5.2 contract above (exact committed fields + summary
  record). Run trees land per `AGENTS.md` §13a (`runs.tar.xz` + sha256 +
  README) except per-level JSONL checkpoints named by the resume mechanism.
- Panel cell records: the §Phase 2(c)/(e) fields, under
  `L1-pkm/panel/`, committed with the fixture manifest and run evidence.
- Every result PR carries the research-visuals record (source-linked report,
  graph, PDF); timing/wall results additionally copy the visual record into
  `benchmarks/<YYYYMMDD>-<slug>/` with a `benchmarks/README.md` entry and a
  `bench.record/v1` file (the h124/apchain precedent: wall logs qualify,
  marked "outside admitted performance results", `[pcc:unverified]`).

## Test plan (frozen)

- **Phase 0**: Rust unit tests for tower normal form, popcount degree,
  `mulv` wraparound semantics, support-degree filter and the RREF fixpoint;
  replay of committed fixtures; the Phase 1 cross-check harness
  (Rust vs `indep_closure.py`, tiny cells only).
- **Phase 1**: the eight §5.3 controls as a single gated suite; the suite is
  the Panel A entry ticket and its output is committed.
- **Phase 2**: fixture-manifest commit (cells + column budgets + seed
  manifest), then cell runs under the resource model; A3 verdict computed
  from the committed ledger only (the page/note cites, never computes).

## Sources checked (KB + repo)

- KB receipt: revision `60cbb2d67f504d5689d28ad66770ed53`,
  `last_refresh 2026-12-15T15:53:51Z`, `hybrid_current=false`. Queries:
  "PKM tower sparse relation finder closure degree one in W"; "sparse
  polynomial system solving degree censored memory PKM prime field Kummer";
  "index calculus relation finding factor base witness extraction charged
  cost exponent". Accepted: `source:0ac2e5271a2e8868d253203f0f6976ab`
  (lead record — governing trigger; kept the stopped cells stopped),
  `source:13c233fff93bab742d135ed6c12bb7b6` (rounds 1–7 F4 degree campaign —
  prior art; the panel measures charged relation finding, not degree),
  `source:9b9d632e333ec464f5e0ba21eefbe690` (adjacent open problem — cited),
  `source:362976dae6e255e22be8c13a8c7a2e2f` (factor-base construction
  literature — cited), `source:76af7544066afd07963c0c5a32691916` (prime-field
  IC closure note — cited), `source:a93605e632ebb52178a94e8a9fa173cc`
  (attack graph — cited). No source changes the panel design; they ground the
  prior-art and scope sections.
- Repo: `L1-CLOSURE-RECOVERY.md` (commit `fbe9416274`),
  `CONTINUATION_PROTOCOL.md` A1–A3, `NEXT_TEST.md` (lines 10–22 + budget),
  `D83_VERDICT.md`, `PROTOCOL.md`, `scripts/indep_closure.py`, `scripts/gen.py`,
  `scripts/run_grid_native.sh`, committed `decisive/*.closure*.jsonl` (record
  contract verified against
  `p16801793_m8_t3_s1_random.closure3.jsonl`), torus `pc_closure` crate,
  `RESEARCH_PKM_TOWER_ORACLE.md`.

## Non-claims

- This protocol makes no result claims. No `PCC-*` ID, no leaderboard row, no
  speed or exponent claim until the runs land, pass the gates and the verdict
  is computed from the committed ledger.
- Censored runs are censored, not degree proofs; an uncertified msolve lean is
  not a certificate.
- The D(8,3) diagnostic decides `m = 8` only; it decides nothing about the
  attack exponent.
- Nothing extrapolates beyond the `2^t | p−1` prime family.
