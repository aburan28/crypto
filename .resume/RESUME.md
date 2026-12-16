# Resume: crypto @ aburan28/laughing-carson-2blaef

<!-- Written for a fresh session with none of this conversation. -->

## Goal

Re-run the PKM `m = 3` `fp20` Kummer **`t = 6`** cell with more memory and the
nonzero guard lifted. Owner request, verbatim: "run t=6 again with more
memory". Tracking: `docs/ACTIVE.md` (bottom of Active items), draft PR #8490,
evidence dir `research/pkm_tower_t6_memory_20261216/`.

Predecessor: `research/pkm_tower_t6t7_fp20_20261216/` (PR #8443, merged),
where `t = 6` and `t = 7` both censored at `D >= 7`.

## Lead / hypothesis

Lead: the PKM / radical-symmetric tower solving-degree question - does the F4
solving degree plateau or grow with tower height `t`?

Merged Kummer-arm evidence at `p = 786433`, `m = 3`, seed 1347112276
`[pcc:unverified]`: `D_obs` = 5, 6, 6, 7 at `t` = 2, 3, 4, 5, then censored
lower bounds `D >= 7` at both `t = 6` and `t = 7`. The syzygy first fall
degree is flat at 4 across `t = 2..7` and is **not** an upper bound on the
terminating degree, so it predicts nothing here. No `D_reg` exists at `m = 3`
to supply one.

Hypothesis under test: the fit `D_obs = 4 + ceil(t/2)`, which reproduces the
four terminating cells and predicts exactly **7 at `t = 6`**. This run can
falsify it (by reaching degree 8) but, on the sizing below, probably cannot
confirm it.

## The point, and the thing a fresh reader must not get wrong

**Memory was not the binding constraint last time.** The merged `t = 6` run
stopped at `--max-nnz` with 987,620,989 nonzeros while holding only 9.19 GB
of a 12.87 GB cap. The cap was never reached. Raising memory alone reproduces
the identical stop at the identical step. Both knobs have to move:

| | merged run | this run |
|---|---|---|
| `ulimit -v` | 13,500,000 KB | **14,500,000 KB** |
| `--max-nnz` | 2,000,000,000 | **4,000,000,000** |

With the guard above what the cap can hold, memory binds, which is what was
asked for.

**This does not replace the merged censored cell.** That cell stands as
recorded. This is a new, differently-specified cell.

## Pre-registered expectation, fixed before the run

At the large end of the previous trace the engine holds 9.9-13.1 bytes per
nonzero, so a 13.83 GiB cap tops out near **1.2-1.5e9 nonzeros**, about
1.2-1.5x the 987.6M already reached. Step 22 alone grew nonzeros 4.4x, so a
further step of that kind needs ~2.5e9. **Termination is unlikely**; expect a
second censored cell, this time at the address-space cap.

The informative question is **whether it reaches degree 8 before stopping**:
`D >= 8` **falsifies** the fit `D_obs = 4 + ceil(t/2)` (which predicts exactly
7 at `t = 6`); another stop at degree 7 leaves it untested.

A censored cell is retained and reported with its stop reason verbatim, never
re-rolled.

## Spec

Same binary as the merged study (release build of 2026-12-15T23:24:55Z), so
the cells are comparable:

```
ulimit -v 14500000
target/release/examples/pkm_tower_pilot --p 786433 --kinds kummer --m 3 \
  --controls tower --t-min 6 --max-t-m3 6 --planted 0 --random 1 \
  --ladder-t none --verify --budget 18000 --engine tower --trace \
  --max-nnz 4000000000 \
  --out research/pkm_tower_t6_memory_20261216/tower-m3-fp20-t6-mem.jsonl
```

Budget is deliberately generous (18000 s, against 2577.8 s for the merged
cell) so that **memory** binds rather than the clock; a budget stop would
muddy the result.

## Next steps

1. Launch the cell with the command in "Spec" above, under
   `CHECKPOINT_SKIP=<reason>` (the S3 push cannot run here; see the blocker
   below).
2. Watch for the stop reason. The three it can be: the address-space cap
   (expected), `--max-nnz` again (would mean 4e9 was still too low), or
   termination (would be the informative surprise).
3. Record the row, compare the degree reached against 7 - `D >= 8` falsifies
   the fit - and tabulate alongside the merged cell with the same tabulator.
4. Figure, report, session log, tick `docs/ACTIVE.md`, mark PR #8490 ready,
   enable auto-merge, track to merge.

## Runs in flight

None at the time of writing. The cell launches next; its log goes to the
session scratchpad and its row to
`research/pkm_tower_t6_memory_20261216/tower-m3-fp20-t6-mem.jsonl`. Rows are
appended only when a system terminates or is stopped, so an empty row file
means the cell is still running.

## Correction carried by this task

PR #8443 (README section 7.6, its PR body, the ACTIVE.md tick) quotes a
trace-to-RSS ratio of 1.26 "at the same instant". That compared step 22's
trace figure with an RSS sample taken during step 23. Peak to peak it is
trace 9498 MB against max observed RSS 9195 MB, ratio **0.97**: the counter
does not undercount. Conclusion unchanged, number corrected.

## State

Branch fast-forwarded to `origin/main` at `133090125d`. ACTIVE.md line
committed alone at `a2c571f64d` and pushed; draft PR #8490 opened. Run not
yet launched at the time this file was written.

## Stop and success conditions

This container only; no cloud spend. Success = a recorded outcome for the
cell, terminating or censored, with its stop reason, degree reached, steps,
`max_cols`, nonzeros and peak memory, read against the pre-registered
expectation. A censored cell is a result.

Standing: stage diagnostic of the solver axis only. No `S`, no pipeline
price, no claim against matched negation-map Pollard rho, no `benchmarks/`
row, no leaderboard change. Every figure `[pcc:unverified]`. Authorized
scope: public/toy synthetic 20-bit curves only.

## Recorded blocker, carried forward

`scripts/checkpoint.sh push|gate` cannot upload in this container: no
`CHECKPOINT_UPLOAD_TOKEN`, no `/root/.config/checkpoint/upload-token`, and no
`aws` executable. This file is therefore committed to Git as the durable
medium, and the run carries a recorded `CHECKPOINT_SKIP`, which appends a
bypass entry to `pcc/ledger.jsonl` so the skip is never invisible.

<!-- checkpoint: complete -->
