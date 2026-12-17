# Resume checkpoint — PKM Kummer planted draws at t = 2, 3, 4

Branch `aburan28/laughing-carson-2blaef`, draft PR
https://github.com/isogeny-labs/crypto/pull/8520, base commit
`35dae384dea1db32d58607bba15a4afd23ef96a3`.
Run hash `rh1-6057df903b09c044` (claude-opus-5, xhigh), session
`session_01TCbLHA41nDQhuSSHR5mS4x`.

## Goal

Put a **checked** solve under every rung of the PKM `m = 3` `fp20` Kummer
ladder, by running planted draws at `t = 2, 3, 4`. Owner request: "run the
planted draws at t=2, 3 and 4". Six cells (three heights x two engines),
seconds to minutes each. No `S`, no pipeline price, no claim against matched
rho, no leaderboard row.

## Lead / hypothesis

The PKM Kummer-tower factor base (`V = {x : L(x) = 0}`, `|V| = 2^t`) is a lead
for prime-field ECDLP only if the F4 solving degree `D(m, t)` stays bounded as
`t` grows. Terminating cells so far give `D = 5, 6, 6, 7, 7` at `t = 2..6`,
which the pre-registered fit `D = 4 + ceil(t/2)` reproduces exactly; its next
falsifiable call is `D = 8` at `t = 7` (untested, needs more memory than this
host).

`D(t)` is only a property of the height if it does not depend on the kind of
draw. That was shown at `t = 5` (a random target that happened to be solvable,
and a refutation, both 7) and at `t = 6` (PR #8508: a planted draw and a
refutation, both 7). At `t = 2, 3, 4` there are **refutation draws only** —
every row carries `target: "random"`, `inconsistent: true`, `basis_len: 1`,
`planted_ok: None`. Hypothesis under test: the planted draws at those heights
give the same `D = 5, 6, 6`.

## Spec

Frozen before the run. Two invocations differing only in `--engine`, from
`/home/user/crypto`:

```
CHECKPOINT_SKIP=s3-upload-impossible-no-aws-cli-no-token-see-PR-8423-section-4 \
timeout 1800 ./target/release/examples/pkm_tower_pilot \
  --engine tower --kinds kummer --m 3 --controls tower --p 786433 \
  --t-min 2 --max-t-m3 4 --planted 1 --random 0 --verify --trace \
  --out research/pkm_tower_t234_planted_20261217/tower-m3-fp20-t234-planted.jsonl

CHECKPOINT_SKIP=s3-upload-impossible-no-aws-cli-no-token-see-PR-8423-section-4 \
timeout 1800 ./target/release/examples/pkm_tower_pilot \
  --engine f4 --kinds kummer --m 3 --controls tower --p 786433 \
  --t-min 2 --max-t-m3 4 --planted 1 --random 0 --verify --trace \
  --out research/pkm_tower_t234_planted_20261217/dense-m3-fp20-t234-planted.jsonl
```

No cap changes: the merged cells at these heights took 0.0-2.6 s. `timeout` is
a guard, not a budget.

`--planted 1` is the mechanism: it plants a known solution before the system is
built, so the instance is consistent by construction, and it makes `planted_ok`
a real check (`examples/pkm_tower_pilot.rs:2730`).

Comparability, read from the source rather than assumed: `target_curve` loops
until `on.len() >= need` and asserts `need <= |V| = 2^t`, and `need = 3` both
with `--planted 1` (`cell.m.max(2)`) and with `--planted 0`
(`cell.m.max(2).min(|V|)`, since `2^t >= 4 > 3` at all three heights). So each
planted cell draws the **same tower and curve** as the merged refutation cell
at that height and differs in the target alone. It also means `plant` cannot
spin: it needs `m = 3` distinct on-curve abscissae and `target_curve`
guarantees at least that many. The two engines share the cell seed, so dense
against sparse is one system through two engines.

### Pre-registered prediction

`D = 5, 6, 6` at `t = 2, 3, 4`, with `inconsistent: false`, `basis_len > 1`,
`planted_ok: true` in every cell, and `degree_reached` equal to `D` or `D + 1`
(the confirmation sweep seen at `t = 5` and `t = 6`). A different degree at any
height means the ladder **is** draw-type-dependent at low heights, which would
undercut the `t = 5`/`t = 6` agreement rather than extend it. Reported as
measured, never re-rolled: the seed is fixed by the spec.

## State

- Instrument: `examples/pkm_tower_pilot`, release build of 2026-12-15T23:24:55Z,
  19984672 bytes, **unchanged** through PRs #8423, #8443, #8490, #8508 and this
  one. Do not rebuild it: comparability across cells depends on it.
- Merged evidence: `research/pkm_f4_profile_fp20_20261215/` (t = 2..5),
  `research/pkm_tower_t6t7_fp20_20261216/` (t = 6, 7, both stopped at the
  guard), `research/pkm_tower_t6_memory_20261216/` (t = 6 refutation,
  terminating, D = 7), `research/pkm_tower_t6_consistent_20261216/` (t = 6
  planted, terminating, D = 7, `planted_ok: true`).
- This effort's directory: `research/pkm_tower_t234_planted_20261217/`.
- Branch restarted from `main` at `032aa80bb2` after PR #8508 merged
  (`459c6f5a0bad`); fast-forward, no force-push.
- Host: 16087 MB RAM; no `perf`, `msolve` or Magma.

## Runs in flight

The two invocations above. Logs in
`/tmp/claude-0/s/004980741579/scratchpad/`: `t234-tower.log`, `t234-dense.log`.
Rows land in the two JSONL files named in the spec.

A fresh session resuming this: check whether the JSONL files exist and whether
anything is alive (`pgrep -af pkm_tower_pilot`). These cells are seconds, so a
missing file means the run never started, not that it was lost — relaunch the
spec verbatim.

## Next steps

1. Run both invocations; they are short enough not to need foreground holding.
2. Record per cell: `solving_degree_max`, `degree_reached`,
   `last_productive_degree`, `basis_len`, `inconsistent`, `zero_dim`,
   `planted_ok`, `timed_out`, `max_cols`, `max_cols_to_solution`, `max_rows`,
   `steps`, `steps_to_solution`, `ms`. `timed_out: false` is the authoritative
   termination field.
3. Write `research/pkm_tower_t234_planted_20261217/{README.md,TABLES.md,
   figure.py,ladder.svg,ladder.pdf}`. `figure.py` reads the five evidence
   directories; keep stopped cells hollow with an up-arrow and a `>=` label,
   and keep classifying a stopped run as `unresolved` rather than by
   satisfiability. PNGs stay out of Git.
4. Append the four-heading entry to `docs/session-logs/2026-12-17.md` (new
   file: the date rolled over mid-session), tick the `docs/ACTIVE.md` line
   (bottom of Active items; the top is conflict-hot), run
   `python3 tools/pcc/pcc.py lint-prose` on every prose file and the PR body,
   run `python3 tools/artifacts/artifacts.py check origin/main HEAD`, then mark
   PR #8520 ready for review
   (`gh api -X POST repos/isogeny-labs/crypto/pulls/8520/ccr/ready_for_review`)
   and enable auto-merge
   (`gh api -X PUT repos/isogeny-labs/crypto/pulls/8520/ccr/auto_merge
   -f merge_method=merge`). Track the PR until it merges.
5. Still open after this: `t = 7`, where the fit calls 8 and can be falsified.
   Needs materially more memory than this host's 16 GB — owner-gated, EKS Spot.

## Stop and success conditions

- **Stop on termination**: `timed_out: false` on all six cells. That is the
  measurement, whatever degrees it reports.
- **Stop on anything unexpected**: a cell that does not terminate in seconds at
  these heights means something is wrong with the spec, not with the lead.
  Report it; do not raise caps and retry inside this task.
- **Success**: all six cells reported, with the pre-registered prediction left
  in the record verbatim whether or not it held, and the ladder's
  draw-type-independence either extended to `t = 2, 3, 4` or shown to fail
  there.
- **Not success**: any outcome reported without the row files; a re-rolled
  seed; a rebuilt binary; a claim that these cells bear on matched rho, on `S`,
  or on the pipeline cost.

## Blockers

`scripts/checkpoint.sh push|gate` cannot upload: no `CHECKPOINT_UPLOAD_TOKEN`,
no `/root/.config/checkpoint/upload-token`, no `aws` binary (ambient `AWS_*` are
the agent proxy's `proxy-…` placeholders; S3 is not a proxy-authenticated host).
The same missing `aws` blocks `tools/artifacts/artifacts.py push`. Mitigation:
this file is committed to Git, and launchers carry
`CHECKPOINT_SKIP=s3-upload-impossible-no-aws-cli-no-token-see-PR-8423-section-4`.
