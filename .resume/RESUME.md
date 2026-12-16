# Resume checkpoint — PKM Kummer t = 6, consistent (solvable) draw

Branch `aburan28/laughing-carson-2blaef`, draft PR
https://github.com/isogeny-labs/crypto/pull/8508, base commit
`91ababa066a81bf34cbd4dc2937d4dc83a262982`.
Run hash `rh1-6057df903b09c044` (claude-opus-5, xhigh), session
`session_01TCbLHA41nDQhuSSHR5mS4x`.

## Goal

Close the satisfiability confound at `t = 6` on the PKM `m = 3` `fp20` Kummer
ladder by running the **consistent (solvable)** draw of that cell, so the
terminating solving degree there is known to be a property of the tower height
rather than of refutation draws. Owner request: "run the consistent draw at
t=6". One cell, one number. No `S`, no pipeline price, no claim against
matched rho, no leaderboard row.

## Lead / hypothesis

The PKM Kummer-tower factor base (`V = {x : L(x) = 0}`, `|V| = 2^t`) is a lead
for prime-field ECDLP only if the F4 solving degree `D(m, t)` of the `m`-term
summation system stays bounded as the tower height `t` grows. The terminating
cells measured so far give `D = 5, 6, 6, 7, 7` at `t = 2, 3, 4, 5, 6`, which the
pre-registered fit `D = 4 + ceil(t/2)` reproduces exactly. The fit's next
falsifiable call is `D = 8` at `t = 7` (untested; needs materially more memory
than this host).

The confound this run addresses: the `t = 6` cell that terminated (PR #8490) was
a **refutation** draw — `inconsistent: true`, basis `{1}`, i.e. F4 showed that
draw had no solution `[pcc:unverified]`. At `t = 5` both a consistent solve and
a refutation gave `D = 7`, and that agreement is what closed the confound there.
At `t = 6` only the refutation exists. Hypothesis under test: `D(t = 6) = 7` is
a property of the height, so the consistent draw gives 7 as well.

## Spec

Frozen before the run, launched from `/home/user/crypto`:

```
ulimit -v 15000000
CHECKPOINT_SKIP=s3-upload-impossible-no-aws-cli-no-token-see-PR-8423-section-4 \
timeout 37800 ./target/release/examples/pkm_tower_pilot \
  --engine tower --kinds kummer --m 3 --controls tower --p 786433 \
  --t-min 6 --max-t-m3 6 --planted 1 --random 0 --verify --trace \
  --max-nnz 6000000000 --budget 36000 \
  --out research/pkm_tower_t6_consistent_20261216/tower-m3-fp20-t6-consistent.jsonl
```

Caps: `ulimit -v` 15,000,000 KB = 14.31 GiB (up from 13.83), `--max-nnz` 6e9 (up
from 4e9, so memory and not the nonzero guard binds), `--budget` 36,000 s.

`--planted 1` is the mechanism: it plants a known solution before the system is
built, so the instance is consistent by construction, and it makes `planted_ok`
a real check — `!inconsistent && every basis element vanishes at the planted
solution` (`examples/pkm_tower_pilot.rs:2730`). That also repairs the vacuous
`--verify` recorded against PRs #8443 and #8490, where `--planted 0` made
`planted_violations: 0` trivially true and left `planted_ok: None`.

Comparability, read from the source rather than assumed: at `t = 6`, `|V| = 64`,
so `need = cell.m.max(2) = 3` on **both** the planted and the random branch
(`pkm_tower_pilot.rs:3724-3745`), `target_curve` therefore draws identically
from the same cell seed, and `--planted-max-t` defaults to `usize::MAX`. This
cell differs from the merged refutation cell **in the target alone**.

### Pre-registered prediction and capacity risk

Prediction, fixed before the run: `D = 7`, with `inconsistent: false`,
`basis_len > 1` and `planted_ok: true`. A different degree means the ladder is
draw-type-dependent at this height and breaks the fit for consistent instances.
Either outcome is reported.

Capacity risk: the refutation peaked at 12,699 MB of a 14,164 MB cap (90%), and
at `t = 5` the consistent draw was about 13% wider in columns (`max_cols` 35,617
vs 31,397) and reached degree 8 rather than 7. This cell may not fit even at the
raised cap. A censored cell is retained and reported as a lower bound, **never
re-rolled**: the seed is fixed by the spec above.

## State

- Instrument: `examples/pkm_tower_pilot`, release build of 2026-12-15T23:24:55Z,
  19,984,672 bytes, **unchanged** through every cell in PRs #8423, #8443, #8490
  and this one. Do not rebuild it: comparability across cells depends on it.
- Merged evidence: `research/pkm_f4_profile_fp20_20261215/` (t = 2..5),
  `research/pkm_tower_t6t7_fp20_20261216/` (t = 6, 7 both censored at `D >= 7`),
  `research/pkm_tower_t6_memory_20261216/` (t = 6 terminating, `D = 7`,
  refutation draw).
- This effort's directory: `research/pkm_tower_t6_consistent_20261216/`.
- Host: 16,087 MB total RAM, ~15.7 GB free at launch; no `perf`, `msolve` or
  Magma.

## Runs in flight

The single cell above. Log:
`/tmp/claude-0/s/004980741579/scratchpad/t6-consistent.log`; row written to
`research/pkm_tower_t6_consistent_20261216/tower-m3-fp20-t6-consistent.jsonl`
on completion. Expect roughly 2.5-4 h of wall time (the refutation at this
height took 8,750.96 s and the consistent draw is expected larger).

A fresh session resuming this: check whether the row file exists and whether
the process is alive (`pgrep -af pkm_tower_pilot`). If the container was
reclaimed mid-run the log restarts from step 1 — relaunch the spec verbatim,
unchanged, and say in the report that it was relaunched.

## Next steps

1. Hold the session active in the foreground while the cell runs. The container
   suspends when the session idles: 30 min idle advanced the previous run 59 s,
   while 570 s of held foreground advanced it 594 s, and an earlier ~10 h idle
   gap had the container reclaimed and the run restarted from step 1. Maximum
   foreground wait per Bash call is 600,000 ms, so chain `until`-loop waiters.
2. On termination, record `solving_degree_max`, `degree_reached`,
   `last_productive_degree`, `basis_len`, `inconsistent`, `zero_dim`,
   `planted_ok`, `timed_out`, `max_cols`, `max_rows`, `steps`, `ms` and the
   per-step nonzero/memory trace. `timed_out: false` is the authoritative
   termination field; a `solving_degree_max` off a stopped run is only a lower
   bound.
3. Write `research/pkm_tower_t6_consistent_20261216/{README.md,TABLES.md,
   figure.py,ladder.svg,ladder.pdf}`. `figure.py` reads the three prior
   evidence directories and must keep censored cells hollow with an up-arrow
   and a `>=` label, never drawn as measurements. PNGs stay out of Git (the
   `artifacts` check fails a `.png` under 64 KiB or over 1 MiB).
4. Append the four-heading session-log entry to
   `docs/session-logs/2026-12-16.md`, tick the `docs/ACTIVE.md` line (bottom of
   Active items; the top of that file is conflict-hot), run
   `python3 tools/pcc/pcc.py lint-prose` on every prose file and on the PR
   body, run `python3 tools/artifacts/artifacts.py check origin/main HEAD`,
   then mark PR #8508 ready for review
   (`gh api -X POST repos/isogeny-labs/crypto/pulls/8508/ccr/ready_for_review`)
   and enable auto-merge
   (`gh api -X PUT repos/isogeny-labs/crypto/pulls/8508/ccr/auto_merge
   -f merge_method=merge`). Track the PR until it merges.
5. Then: `t = 7`, where the fit predicts 8 and can be falsified. It needs
   materially more memory than this host's 16 GB — owner-gated.

## Stop and success conditions

- **Stop on termination**: `timed_out: false` in the written row. That is the
  measurement, whatever degree it reports.
- **Stop on censoring**: the run hits `--max-nnz 6000000000`, the `ulimit -v`
  cap, or `--budget 36000` / the `timeout 37800` wrapper. Report the cell as a
  lower bound `D >= degree_reached` and retain the partial trace. Do **not**
  re-roll the seed, widen the caps and re-run inside this task, or substitute a
  smaller `t`.
- **Success**: the cell is reported either way, with the pre-registered
  prediction above left in the record verbatim whether or not it held, and the
  satisfiability confound at `t = 6` either closed (consistent draw agrees with
  the refutation) or shown to be real (it does not).
- **Not success**: any outcome reported without the row file; a replaced or
  re-rolled seed; a rebuilt binary; a claim that the result bears on matched
  rho, on `S`, or on the pipeline cost.

## Blockers

`scripts/checkpoint.sh push|gate` cannot upload: no `CHECKPOINT_UPLOAD_TOKEN`,
no `/root/.config/checkpoint/upload-token`, no `aws` binary (ambient `AWS_*` are
the agent proxy's `proxy-…` placeholders; S3 is not a proxy-authenticated host).
The same missing `aws` blocks `tools/artifacts/artifacts.py push`. Mitigation:
this file is committed to Git, and launchers carry
`CHECKPOINT_SKIP=s3-upload-impossible-no-aws-cli-no-token-see-PR-8423-section-4`,
which appends a bypass entry to `pcc/ledger.jsonl`.
