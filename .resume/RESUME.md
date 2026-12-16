# Resume: crypto @ aburan28/laughing-carson-2blaef

<!-- Written for a fresh session with none of this conversation. A reader must
     be able to continue the work from this file and the checkpoint alone. -->

## Goal

Extend the PKM `m = 3` `fp20` Kummer ladder to **`t = 6` and `t = 7`** on the
sparse tower engine (`f4_fp_tower`). Tracking: `docs/ACTIVE.md` (bottom of
Active items) and draft PR #8443. Evidence dir:
`research/pkm_tower_t6t7_fp20_20261216/`.

Owner request, verbatim: "run t=6 and t=7 on the sparse engine".

This continues the merged Spec A study
(`research/pkm_f4_profile_fp20_20261215/`, PR #8423, merged
2026-12-16T00:23Z as `12308af0dc`). Read that directory's §6 **and §7**
first: §7 withdraws §6.4's verdict after an owner review.

## Lead / hypothesis

Lead: the PKM / radical-symmetric tower solving-degree question — does the F4
solving degree plateau or grow with tower height `t`?

Merged evidence, Kummer arm, `p = 786433`, seed 1347112276
(`[pcc:unverified]`): `D_obs` = **5, 6, 6, 7** at `t` = 2, 3, 4, 5. The
syzygy first fall degree is flat at 4 across those heights and is **not** an
upper bound on the solving degree (PR #8423 §7.1, with a verified
counterexample), so it predicts nothing here. No `D_reg` exists at `m = 3`
for `t <= 4` under Amendment 36's reading rule; `t = 5` is a bound (`> 14`).

**Pre-registered prediction, fixed before any outcome of this effort:** the
fit `D_obs = 4 + ceil(t/2)` reproduces all four merged cells and predicts
**7 at `t = 6`** and **8 at `t = 7`**. A cell landing elsewhere falsifies the
fit. Either outcome is a valid recorded result; four points are not a law.

Standing caveat that must travel with any result: the ladder is
**arm-specific**. The Dec-14 *symmetric* arm
(`research/prime_field_pkm_tower_m3_n21_20261214/`, PR #8313) records
`D = 6` at the same `p`, `m`, `t = 5`, `N = 15` where this Kummer arm records
`D = 7`.

## Spec

- Instrument: `examples/pkm_tower_pilot` (already built at
  `target/release/examples/pkm_tower_pilot`; rebuild with
  `cargo build --release --example pkm_tower_pilot`, ~17 min).
- Engine: `--engine tower` (`f4_fp_tower`, the sparse rewriting engine). It is
  the only engine that reaches these heights: dense `f4_fp` cannot allocate
  at `t = 5` in 13.5 GB, where the tower engine finishes in ~270 s.
- Cells: `--p 786433 --kinds kummer --m 3 --controls tower --t-min T
  --max-t-m3 T --planted 0 --random 1 --ladder-t none --verify --trace
  --max-nnz 2000000000`, `T` in {6, 7}.
- `--trace` is on this time, which the merged study lacked at `t = 5`: it
  records per-step peak memory and `muladds`.
- One draw per cell (`--random 1`), because of cost; a second draw only if
  time allows. The merged `t = 5` cell has two draws, both `D = 7`, one
  consistent and one refutation.
- Every cell under `ulimit -v 13500000` so a blow-up fails cleanly rather
  than OOM-killing the container. A censored or killed cell is **retained and
  reported as a bound, never re-rolled or replaced**.

## State

Done (2026-12-16):
- Branch fast-forwarded to `origin/main` (`cb54b0dbe7`); the old remote
  branch was deleted on merge and has been recreated by the first push.
- `docs/ACTIVE.md` line added at the **bottom** of Active items (the top is
  the conflict-hot insert region) and committed alone (`5d03de0e1e`).
- Draft PR #8443 opened with the run report and the pre-registered
  prediction.
- `t = 6` launched (see "Runs in flight").

## Next steps

1. Watch `t = 6` to completion or to its cap; record the row.
2. Run `t = 7` the same way afterwards (not concurrently: 4 cores, 15 GB, and
   the two would contend). Expect it may not fit — the Dec-14 `N = 21`
   symmetric cell died on allocation at 13.5 GB after 2,353 s.
3. Run `--engine dreg --hky-cmax 14 --dreg-syz-max 8` at `t = 6, 7` for the
   first fall degree at those heights, for the record (cheap: 3 s at `t = 5`).
4. Tabulate with the merged study's `tabulate.py`, extend the figure, write
   the evidence README, session log, tick `docs/ACTIVE.md`, fill the PR's
   "How it was checked", mark #8443 ready, enable auto-merge, track to merge.

## Runs in flight

`t = 6` (`N = 18`), started 2026-12-16T04:2xZ, in `/home/user/crypto`:
`ulimit -v 13500000; target/release/examples/pkm_tower_pilot --p 786433
--kinds kummer --m 3 --controls tower --t-min 6 --max-t-m3 6 --planted 0
--random 1 --ladder-t none --verify --budget 10800 --engine tower --trace
--max-nnz 2000000000 --out
research/pkm_tower_t6t7_fp20_20261216/tower-m3-fp20-t6.jsonl`
Log: `/tmp/claude-0/s/004980741579/scratchpad/t6.log` (trace, one line per
step). At step 18 it was at degree 6, 16,401 cols, 385 MB peak. Rows are
appended per system as they finish, so a kill still leaves finished rows.

## Stop and success conditions

Budget: this container only. No cloud spend, no isolab-eks submission. Per
cell: `--budget 10800` and the 13.5 GB address-space cap, whichever binds.

Success = a recorded `solving_degree_max` for `t = 6` and for `t = 7`, each
either measured or censored with its reason, read against the pre-registered
prediction. A censored cell is a result, not a failure to report.

Standing: stage diagnostic of the solver axis only. No `S`, no pipeline
price, no claim against matched negation-map Pollard rho, no `benchmarks/`
row and no leaderboard change. Every figure `[pcc:unverified]`. Authorized
scope: public/toy synthetic 20-bit curves only.

## Open questions

- Does `D_obs` reach 7 at `t = 6` and 8 at `t = 7`, as the fit predicts?
- Does the sparse engine's memory stay modest at `t = 6, 7`? At `t = 4` it
  peaked at 112 MB and at step 18 of `t = 6` it was at 385 MB, which is far
  below the dense engine's multi-GB footprint.

## Recorded blocker, carried forward from PR #8423

`scripts/checkpoint.sh push|gate` cannot upload in this container: no
`CHECKPOINT_UPLOAD_TOKEN`, no `/root/.config/checkpoint/upload-token`, and no
`aws` executable (so the script's ambient-keys branch, which requires
`command -v aws`, cannot be taken); the ambient `AWS_*` values are the agent
proxy's placeholders and S3 is not a proxy-authenticated host. The same
missing `aws` blocks `tools/artifacts/artifacts.py push`. This file is
therefore committed to Git as the durable medium, and each run carries a
recorded `CHECKPOINT_SKIP=<reason>`, which appends a bypass entry to
`pcc/ledger.jsonl` so the skip is never invisible.

<!-- checkpoint: complete -->
