# Resume: crypto @ aburan28/laughing-carson-2blaef

<!-- Written for a fresh session with none of this conversation. A reader must
     be able to continue the work from this file and the checkpoint alone.
     Replace every placeholder line below; keep it current as the work moves. -->

## Goal

Execute **Spec A** of the prime-field best-lead dispatch card
(`research/prime_field_best_lead_runspecs_20261210/README.md`, landed in
PR #7688): the lead-1 F4 profiling run on one PKM `m = 3` `fp20` Kummer-tower
system. Tracking: `docs/ACTIVE.md` (bottom of Active items) and draft
PR #8423. New evidence dir: `research/pkm_f4_profile_fp20_20261215/`.

Spec A separates the two independent causes of the ~5e9-op F4 wall that sits
behind every falsified prime-field algebraic arm, because they have opposite
fixes:

- **Axis 1 (decisive) — solving degree.** The exact integer terminating degree
  and the Macaulay shape, read against the LFD / affine-Semaev `d_reg` bound.
- **Axis 2 — machine attainment.** Roofline %-of-peak and a reference-solver
  op-count on the byte-identical Macaulay matrix.

## Lead / hypothesis

Lead: the PKM / radical-symmetric divisor tower solving-degree question — the
best live prime-field ECDLP lead, and the one quantity every sub-√p claim
reduces to. Factor base `V = {x : L(x) = 0}`, `L` a composite of degree-2 maps,
`|V| = 2^t ≈ p^(1/m)`.

Hypothesis under test (Spec A's fork): is the F4 wall on this formulation an
**algebraic** cost (the terminating degree is already at the LFD / `d_reg`
bound, so the Macaulay matrix is intrinsically huge) or an **implementation**
gap (the degree is above the bound and/or the solver runs far below roofline)?
A finding either way is a valid recorded outcome; it decides whether solver
engineering can help at all or only the exponent (Spec B) can.

Prior state to beat/compare, all `[pcc:unverified]`: `m = 3` finished degrees
are **6, 6, 7 at t = 3, 4, 5**; `t = 6` died at 13.2–13.3 GiB with `D ≥ 7`.
Standing constraint from the corpus: over `F_p` the field equation `x^p − x`
has degree `p`, so last-fall machinery does not port directly and the
controlling invariant is the degree of regularity of the affine Semaev ideal
(`research/notes/index-calculus/RESEARCH_INDEX_CALCULUS_FACTOR_BASE.md`
§3.2–3.3).

## Spec

- Spec text: `research/prime_field_best_lead_runspecs_20261210/README.md`,
  section "Spec A".
- Instrument (Rust-first, pre-registered): `examples/pkm_tower_pilot.rs`, the
  measurement `research/notes/index-calculus/RESEARCH_PKM_TOWER_ORACLE.md`
  §5.2 pre-registers for exactly this question. Build:
  `cargo build --release --example pkm_tower_pilot`.
- Engine: `--engine f4` (degree-bounded `f4_fp`). Systems: `--kinds kummer`,
  `--m 3`. Controls available and to be used: `tower` (the measured system),
  `null` (same support, random coefficients, planted zero), `ladder`
  (instrument power). `--verify` checks every tower, Vélu map and planted
  decomposition before anything is measured.
- Reported fields (per row, JSONL via `--out`): `solving_degree_max`, `cols`,
  `rows`, `entries`, `macaulay_rank`, `muladds`, `ms`, `inconsistent`,
  `radix`, `weights`, `null_width`.
- Reference-solver arm: `--export-magma-rows ROWS.jsonl --export-dir DIR`
  rebuilds the committed row's system and emits a Magma script timing
  `GroebnerBasis` (F4) on the byte-identical system.
- Prior committed runs for cross-checking: `research/pkm_tower_pilot_20260924/`
  (pilot, `f4_fp`) and `research/pkm_tower_round2_20260925/` (round 2,
  `f4_fp_tower`).

## State

Done (2026-12-15, this worktree):
- Branch fast-forwarded to `origin/main` (`25d7d25405`); all prior
  Spec-A-card commits are already merged via PR #7688 (merge `a60750ada5`).
- `docs/ACTIVE.md` line added at the **bottom** of Active items (deliberate:
  the top of the list is the conflict-hot insert region) and committed alone
  (`548b4e23f7`); branch pushed; draft PR #8423 opened with the run report
  (run hash `rh1-6057df903b09c044`, thinking `xhigh`).
- Capability survey: `ca-icx` (`cryptanalysis/suite`, bin `src/bin/icx.rs`) is
  the binary-field GF(2^k) IC path and its `prime` subcommand has **no** PKM /
  tower support, so the correct existing Rust instrument for Spec A is
  crypto's `examples/pkm_tower_pilot.rs` + `src/cryptanalysis/ic_framework/
  prime_tower.rs`.
- `cargo build --release --example pkm_tower_pilot` started.

**Host gaps in this container (record, do not work around):** `perf`,
`msolve`, `cocoa5`/Magma and the `aws` CLI are all absent. Consequences:
%-of-peak must fall back to counted ops and wall time (`tools/optlevel/run.sh`,
`tools/profile.sh`); the reference-solver arm can be **exported** but not
executed here; `tools/profile.sh` and `perf stat` additionally match the
benchrec hook's `BENCH_RE`, so Axis 2 needs an open `bench.record/v1` (or an
explicit, recorded `BENCHREC_SKIP=<reason>`).

## Next steps

1. Wait for `cargo build --release --example pkm_tower_pilot` to finish; check
   `target/release/examples/pkm_tower_pilot` exists.
2. Confirm this resume note is pushed (`scripts/checkpoint.sh gate`). The
   checkpoint hook's `LAUNCH_RE` matches `cargo run ... --release`, so the
   pilot run is **blocked** until the gate passes. If the S3 push cannot
   complete in this container, the sanctioned escape is
   `CHECKPOINT_SKIP=<reason>` in the command, which appends a bypass entry to
   `pcc/ledger.jsonl` and attempts a push — use it only after a genuine push
   attempt, and record the blocker.
3. Run Axis 1 (the decisive axis), smallest first, into
   `research/pkm_f4_profile_fp20_20261215/`:
   `target/release/examples/pkm_tower_pilot --kinds kummer --m 3 --engine f4
   --controls tower,null,ladder --verify --out <dir>/axis1.jsonl` with the
   `fp20` prime pinned by `--p` and the tower height swept with
   `--t-min` / `--max-t`, plus `--cap` and `--max-nnz` so a cell that blows up
   stops instead of taking the host down. Keep satisfiable and unsatisfiable
   natural targets; planted decompositions are interface controls only.
4. Axis 1 read-out: tabulate `solving_degree_max` against the LFD / affine
   Semaev `d_reg` bound, with `rows`/`cols`/`entries`/`macaulay_rank`/`muladds`
   per cell, and compare `m = 3` against the known 6, 6, 7 at `t = 3, 4, 5`.
5. Axis 2 where possible: `--export-magma-rows` the measured row (artifact for
   an off-host reference solver), and counted-ops/wall attainment via
   `tools/optlevel/run.sh`. Record `perf`/`msolve`/Magma absence as blockers
   with what each leaves unrun.
6. Apply the Spec A kill rule and write the verdict into the evidence dir:
   degree at the bound **and** solver >50% peak on a sparse/block-Wiedemann
   path ⇒ wall is fundamental for this formulation, only the exponent
   (Spec B) can help; otherwise an implementation gap.
7. Session log entry (`docs/session-logs/2026-12-15.md`), tick the ACTIVE.md
   line, mark PR #8423 ready, enable auto-merge, track it to merge.

## Runs in flight

`cargo build --release --example pkm_tower_pilot` in `/home/user/crypto`
(background task `b1rn4aui6`, output
`/tmp/claude-0/-home-user/fd710d1c-6501-585c-9443-3d8fe667c652/tasks/b1rn4aui6.output`).
No measurement has been taken yet; no Spec A cell has been run.

## Stop and success conditions

Budget: this container only; no cloud spend, no isolab-eks submission (Spec A
is the *local* axis; the host-blocked D(8,3) / Panel A work is Spec B and is
explicitly out of scope here). Every cell bounded by `--cap` / `--max-nnz` so
a blow-up stops the cell, not the host; a censored or OOM-killed cell is
retained and reported, never replaced or re-rolled.

Success = the terminating solving degree and Macaulay shape of at least one
`m = 3` `fp20` cell are measured with controls passing, and the Spec A fork
(algebraic vs implementation) is answered on that evidence, with every host
blocker recorded. Failure/blocker = the gate, the build, or every cell
censoring — recorded honestly, with no substitute claim.

Standing: stage diagnostic of the solver axis only. It prices no pipeline,
reports no `S`, and claims no improvement over matched negation-map Pollard
rho. Every figure `[pcc:unverified]`. Authorized scope: public/toy synthetic
20-bit curves only.

## Open questions

- Which exact 20-bit prime is the registered `fp20` rung with `2^t | p − 1`?
  `docs/ic/STANDARD_PANEL.md`'s smallest registered prime alias is `P24a`, so
  `fp20` is below the panel's alias ladder and the prime must be pinned from
  the registry / exhaustive-ground-truth set (or by `--p`), not hand-picked.
- Does `tools/optlevel/run.sh` produce a usable attainment figure with no
  hardware PMU in this container, or does it also need `perf`?

<!-- checkpoint: complete -->
