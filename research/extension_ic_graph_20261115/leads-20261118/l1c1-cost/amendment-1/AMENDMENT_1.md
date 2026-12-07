# Amendment 1: resume path after infrastructure interruptions

Lane `l1c1-cost`, amendment written 2026-12-01. It is made under PROTOCOL.md's
rule that any change after the freeze is a numbered amendment, committed
**before** the data it affects. The owner approved this approach. Everything here is
[pcc:unverified]. No pcc claim is registered.

| Item | Value |
|---|---|
| Freeze commit | `a98d840a3cda704b0a8c9507c8bdc29cf7656ea2` |
| `protocol.json` SHA-256 | `f8c3edb97e782cb437c1b7177db7c8d0ed52040f0de7024faf30fa468c42bf40` |
| Frozen `run.sh` SHA-256 | `c3cf4bdf364848ebe93e1b1755b0589627ab178dd386e4071b21d96549d5c7d7` |
| drand round / nonce | 6657078 / `9819c501e60563e8bff39df4877afb6aca04b152578cc1366e25a398cd11a791` |

No frozen file is changed. The lane's `SOURCES.sha256` still checks OK, and the
lane matches the freeze commit with `amendment-1/` excluded. This amendment
adds files only, all under `amendment-1/`.

## 1. Why

Container restarts killed the frozen `run.sh` process twice. Neither stop was a
protocol stop: there is no `log/stop.txt` in either attempt, so the frozen
`die` never ran. Every gate recorded so far passed. The restarts were host
events and did not depend on the data. The frozen `run.sh` needs an empty `S`
and has no resume path, so restarting it would mean discarding attempt 2 and
starting a third full run. A silent re-run is inadmissible under PROTOCOL.md,
so this amendment states the resume rule instead.

## 2. What changes: a resume path, and nothing else

The change is `amendment-1/resume.sh`. It continues the interrupted attempt 2
in its own scratch directory, `S`, using the frozen procedure. It works in four
steps:

1. **Verify.** It checks:
   - `run.sh` against its pinned SHA-256;
   - `sha256sum -c ../SOURCES.sha256` and `amendment-1/SOURCES.sha256`;
   - the freeze commit and `protocol.json` hash, against their pins;
   - that the lane is unchanged from the freeze (`amendment-1/` excluded);
   - that the amendment is committed (a real resume refuses otherwise).

   It also verifies the attempt-2 files:
   - line 1 of `log/freeze.txt`;
   - `log/nonce.txt`: the drand round recomputed with the frozen formula
     (lines 56-58) and the nonce, pilot nonce and bootstrap seed recomputed
     with the frozen generator, each compared with the file and the pins;
   - the `controls.kv` gates: `host_isolated=0`, and `pc1`, `pc1c`, `pc1b`,
     `pc2`, `unseen` and, when `dc.done` exists, `dc` all `pass`;
   - that `stop.txt` is absent;
   - that no frozen or resumed process is still running.
2. **Reconstruct.** It rebuilds the frozen loop state (`DONE`, `MAXT`, `POOL`
   and the first unprocessed index). It reads only the markers that `run.sh`
   itself writes or later consumes (section 5).
3. **Discard.** It moves partially processed work to
   `log/discarded/resume-N/`. Ledger rows stay in `cpu.tsv` and are marked in
   `log/discarded/ledger-lines.txt`. Section 4 gives the rule.
4. **Execute.** It runs an *effective driver*, assembled from the frozen
   `run.sh`'s own lines and written to `log/resume-N.effective.sh`. Its
   SHA-256 goes into `log/resume.log`.

   Every line of the driver not marked `# [amendment-1]` is copied verbatim
   from the hash-checked `run.sh`. That covers `timed`, `spent`, `die`, `jget`,
   the whole `target()` per-target procedure, `grow_pool`, the measured-loop
   body (lines 170-204), the DC block, the analysis (section 6) and the packing
   (section 7).

   `run-vs-effective.diff` is `diff -u run.sh <(resume.sh --effective)` for the
   state at plan time. The only changes it shows are these:

   | Frozen part | Change in the resumed driver |
   |---|---|
   | `LANE` (line 9) | Set as a literal path, because the driver does not live in the lane. |
   | Empty-`S` check (line 24) | Dropped. |
   | Ledger setup (line 26) | `cpu.tsv` is not truncated. |
   | Freeze-diff check (line 45) | `amendment-1/` is excluded. |
   | Line 48 | The `sources.check` output goes to its own file. |
   | `freeze.txt` (line 49) | Verified, not rewritten. |
   | Build (line 52) | Not repeated; the attempt-2 binaries are reused and their hashes are recorded. |
   | drand fetch (lines 62-71) | Replaced by reading the round attempt 2 fetched. |
   | `nonce.txt` | Recomputed and compared, not rewritten. |
   | `controls.kv` (line 77) | Not truncated. |
   | Controls PC1/PC1c/PC1b/PC2 (lines 112-149) | Not rerun; they passed. |
   | Initial pool (lines 164-165) | Not regenerated; `POOL` is reconstructed. |
   | Loop setup (lines 168-169) | Reconstructed `DONE`/`MAXT`, a start index, and `refused.tsv` not truncated. |

   No per-target command differs.

## 3. What does not change

The following are all exactly as frozen:

- the arms (`base`, `l1`, `c1`, `l1c1`);
- K and the arms' own K stop;
- `NCAP` 8192;
- T_PLANNED 128, WALL_TARGETS 64, AA_TARGETS 32, INDEX_CAP 192;
- the target generator, the nonce, the candidate pool, freshness and index
  order;
- every seed (collect, order and A/A, all derived from the same nonce and
  index);
- the per-target procedure and gates;
- the budget (8 CPU-h, 900 s reserve) and the stop rule;
- the controls;
- the decision rules;
- the analysis program and its inputs;
- the packing.

The resumed loop starts at the first unprocessed index with the frozen `DONE`
count. So whether a target gets the A/A stream or the wall processes follows
the same `DONE < 32` / `DONE < 64` rule it would have followed in an
uninterrupted run.

## 4. Which attempt, and partial targets

- **Attempt 2 is the one resumed:** `S = <scratchpad>/l1c1-cost-run`.
- **Attempt 1 is excluded entirely.** It reached about 11 targets in
  `l1c1-cost-attempt1-interrupted`. None of its files, rows, CPU or targets
  are used. Its `nonce.txt` and `freeze.txt` are byte-identical to attempt 2's
  (`cmp`), which is expected, because both derive from the freeze time.
- **Complete means complete by `run.sh`'s own markers.** An index counts as
  processed only if `run.sh` recorded it after `target()` returned: a line in
  `out/measured.txt` (rc 0) or in `out/refused.tsv` (seen, rc 10, rc 11, with
  `collection_failed.txt`). Processed indices must run contiguously from 0.
- **Everything else is partial.** That covers any `out/tNNNN/`, any
  `log/tNNNN-*` file and any `cpu.tsv` row for an index at or after the first
  unprocessed one. Partial work is discarded whole, and the target is rerun
  **from its first step** (`prepare`) with the same public input, collect
  seed, order seed and A/A/wall assignment. This applies even when some of its
  steps finished: no step output is reused.

  The same rule covers the rest:
  - an interrupted DC rerun is moved aside and rerun for the first measured
    index;
  - an interrupted pool batch is moved aside back to the last complete batch
    boundary, and the frozen `grow_pool` regenerates it deterministically;
  - an interrupted analysis or pack is redone from the start.
- **Why rerunning gives the same result.** The determinism control DC passed
  in attempt 2 (`dc=pass`). It showed that running the first measured target's
  counted procedure twice gives byte-identical output: `dexact.jsonl`,
  `quotient.json`, the rows, the accepted rows, the solution digest, all four
  `arm-*.counted.det.json`, and the collect line apart from its timing
  columns.

  Rerunning a target from its first step with the same seeds therefore
  reproduces what the uninterrupted run would have produced for every counted
  quantity. Discarding the partial work, rather than continuing it, means no
  output mixes two processes. Timing columns (`CPUc_*`, `W_*`, `wall_run`) are
  re-measured, as they would be in any run.

**Plan at the time of writing** (`plan.txt`):

- **Kept:** indices 0..52, 53 targets. `measured.txt` has 53 lines (indices
  0..52), `refused.tsv` is empty and `collection_failed.txt` is absent.
- **Discarded:** `t0053`, an empty `out/t0053/` and three empty
  `log/t0053-prepare.{out,err,time}` files. It has no `cpu.tsv` row: the
  process died inside `t0053-prepare` before `timed` recorded it.
- **Next:** index 53, `DONE` = 53, so the wall processes run and the A/A
  stream does not.

Correction to the hand-off note: target index 52 is **complete** under
`run.sh`'s markers. Its last step, `t0052-primary-collect`, has rc 0, and 52 is
on line 53 of `measured.txt`. The interrupted target is index **53**.

## 5. What was checked, and how it stayed blind

`resume.sh` and this amendment use only the following:

- `run.sh` and PROTOCOL.md logic;
- file existence and non-emptiness, sizes and SHA-256 hashes;
- the marker files `measured.txt`, `refused.tsv`, `collection_failed.txt`,
  `dc.done` and `stop.txt`;
- the gate verdicts in `controls.kv`;
- `cpu.tsv` step names, return codes and CPU seconds (budget accounting);
- `freeze.txt` and `nonce.txt`;
- the candidate paths in `unseen.jsonl` (freshness, before any measurement);
- the run log tail, which is empty.

For every kept measured index, the completeness check is:

- `out/tNNNN/line.primary.tsv` exists and is non-empty (it is not opened);
- an rc-0 `tNNNN-primary-collect` row exists;
- for the first 32 by `DONE` order, `line.aa.tsv` exists and an rc-0
  `tNNNN-aa-collect` row exists;
- for the first 64, rc-0 `wall-{base-aa,base,l1,c1,l1c1}` rows exist.

No `line.*.tsv`, `*.det.json`, `targets.tsv`, `analysis.json` or other
per-target result was opened, parsed or summarised. No count of accepted rows,
successes, kills or arm differences was computed.

`plan.txt` prints only these numbers about CPU:

- the ledger total;
- `MAXT`, the frozen stop rule's largest per-target total;
- the budget arithmetic.

It prints no per-arm or per-step CPU.

**Disclosure.** While locating the interruption point, the author displayed the
last 25 rows of `cpu.tsv`. They hold per-step CPU seconds for targets 50-52,
including their wall-arm steps. The owner's instruction allowed reading
`cpu.tsv` CPU seconds, but wall-arm CPU feeds the indicative wall metric. Those
values were not used for any decision in this amendment, and nothing here
depends on them.

## 6. CPU budget

The budget is **the same 8 CPU-h cap (28,800 s) with the same 900 s reserve**.
It counts:

- **Attempt 2's CPU.** This is the sum of the attempt-2 `log/cpu.tsv`: 6,824 s
  over 1,017 rows at the time of writing. Rows of discarded work stay in the
  ledger and in the total.
- **The resumed CPU.** Resumed steps append to the same `cpu.tsv` with the
  frozen `timed`. The frozen `spent()` therefore keeps summing both, and the
  frozen stop test (`spent + 1.5·MAXT > 28,800 − 900`, before each target) is
  unchanged.
- **`MAXT`.** It is reconstructed exactly as the frozen loop computes it: the
  largest CPU total of one `target()` call over the kept indices, with
  discarded rows excluded. At the time of writing it is 177 s.
- **Attempt 1's CPU is not counted.** Attempt 1 is excluded entirely.

**Uncounted CPU.** The CPU of a step that is running when the process is killed
is never written by `timed`. Attempt 2's in-flight `t0053-prepare`, about 40 s
by the protocol's model and the neighbouring prepares, is in neither attempt's
ledger. This is disclosed, not estimated into the ledger.

## 7. Idempotence and the resume record

- **Re-invoking `resume.sh` repeats the procedure.** After another restart it
  verifies, reconstructs from the markers, discards partial work and continues.
- **A finished run is left alone.** If `commit/COMMIT.sha256` exists, it does
  nothing.
- **After the loop.** If `t_done` is in `controls.kv`, it redoes only the
  analysis and packing.
- **Concurrent resumes are refused** with `flock`.
- **The resume record.** Each real resume appends to `$S/log/resume.log`:
  - the start time;
  - the amendment commit;
  - the effective-driver SHA-256;
  - the stage;
  - the kept index ranges and count;
  - `DONE`, the start index, `POOL` and `MAXT`;
  - the discarded paths and ledger lines and their CPU;
  - the ledger CPU before the resume;
  - then an end line with the time, rc and ledger CPU.
- **Binary hashes.** The first real resume records them in
  `log/resume-bins.sha256`. Later resumes refuse if they differ.

`resume.sh --plan` performs every check and prints the plan without moving a
file or running any science. The generator runs only to recompute the nonce
hashes. `resume.sh --effective` prints the driver.

## 8. Risks

- **Wall timing comes from two hosts.** Targets 0-52 and the wall targets from
  53 onwards are timed on different containers. Wall verdicts were already
  labelled indicative (`host_isolated=0`), so this adds a disclosed host
  change. It does not touch the counted endpoint, which DC shows to be
  deterministic. Nothing in the analysis is changed to adjust for it.
- **The attempt-2 binaries are not rebuilt.** Their identity rests on two
  things:
  - they are the outputs of attempt 2's frozen build step;
  - the generator reproduces the pinned nonce.

  From the first resume on, they are hash-pinned. A container restart that
  cleared the scratchpad would lose them. `resume.sh` then refuses, and a new
  amendment is needed.
- **`S` must be the same path.** `unseen.jsonl` stores absolute candidate
  paths. `resume.sh` checks that every pool candidate appears there under the
  same `S`; otherwise it plans a frozen freshness re-check.
- **Uncounted in-flight CPU**, as in section 6.
- **States this amendment does not cover.** It refuses, and a further
  amendment is needed, if:
  - the setup or controls were incomplete;
  - `stop.txt` exists;
  - `measured.txt`/`refused.tsv` are malformed or non-contiguous;
  - `collection_failed.txt` and `refused.tsv` disagree;
  - `dc=` is recorded without `dc.done`.

## 9. Blind authorship

This amendment, `resume.sh` and `plan.txt` were written before any outcome data
was analysed, and blind to outcomes, as section 5 sets out. It must be
committed before the resumed run starts and before any analysis output is read.

## Files

| File | What it is |
|---|---|
| `AMENDMENT_1.md` | This document. |
| `resume.sh` | The resume launcher (`--plan`, `--effective`, or a real resume). |
| `plan.txt` | The output of `S=<attempt-2 dir> bash resume.sh --plan` at the time of writing. |
| `run-vs-effective.diff` | `diff -u run.sh <(resume.sh --effective)` at the time of writing. |
| `SOURCES.sha256` | SHA-256 of the files above. |
