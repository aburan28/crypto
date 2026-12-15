# The symmetric PKM tower cell `m = 3`, `N = 21`: allocation failure under the stated memory cap

Run of 2026-12-15T00:59:13Z to 01:38:56Z on the local host. Author's own numbers, all
`[pcc:unverified]`. No `PCC-*` claim is minted. Stage diagnostic of the solver
axis (`AGENTS.md` §2): no algorithm changed, nothing is priced, no `S`, no
scoreboard or leaderboard row, no comparison with rho.

## Result

**The cell did not finish and reported no degree.** On its first target the
instrument stopped with a failed allocation once its address space reached the
22,000,000 KiB cap this protocol fixed before the run. It printed no row, so
neither the solving degree nor the cost in `field_ops` was obtained. Under the
lead record's own rule this is **no disposition evidence**: the lead
`LEAD-ICP-pkm-tower-algebraic-oracle` stays `open_blocked`, and the question the
cell was to settle, `D = 6` (bounded) against `D = 7` (the staircase continues)
at `N = 21`, is still open.

| | stage 1: `N = 15`, identity check | stage 2: `N = 21`, the cell |
|:--|--:|--:|
| command | `run.sh stage1` | `run.sh stage2` |
| exit | 0 | 134 |
| wall | 15 s | 2,353 s |
| user CPU | 31 s | 4,639 s |
| peak resident | 672,196 KiB | 13,488,704 KiB |
| rows printed | 2 | 0 |
| `D` | 6, 6 | not reported |
| `max_cols` | 10,532, 10,532 | not reported |
| `field_ops` | 56,273,154,827 and 56,273,166,441 | not reported |

The run was not repeated and the cap was not raised (protocol §8). The time
budget of the recorded command, `--budget 7200` per target, was never reached:
the stop came from memory at 2,353 s.

## Command

```
RAYON_NUM_THREADS=4 timeout 16200 target/release/examples/pkm_symmetric_tower \
  --p 786433 --m 3 --t-min 7 --t-max-m3 7 --random 2 --budget 7200 --arms symmetric
```

run through `exp compute` with `ulimit -v 22000000`. The build was
`exp build -- cargo build --release --example pkm_symmetric_tower -j 4`; binary
SHA-256 `a2f2ec65…9a1d9` (`manifest.build.json`). The arguments are those of the
command recorded in `research/pkm_symmetric_lead1_20261026/run.log`; the two
differences are stated in `PROTOCOL.md` §2.

## Checks

- **Planted check.** The instrument's own assertion, that every equation
  vanishes at a planted decomposition, passed before both cells; otherwise it
  would have stopped without measuring.
- **Identity (stage 1).** Against the committed `N = 15` rows
  (`research/pkm_symmetric_lead1_20261026/rows.jsonl`): `D`, `max_cols`, `steps`
  (17) and `inconsistent` are equal on both targets. So running one cell with
  `--t-min` leaves its inputs unchanged, and this build reproduces the recorded
  degrees and widths.
- **One difference in stage 1.** `field_ops` is 6.41 % above the October counts
  (56,273,154,827 against 52,883,265,170; 56,273,166,441 against
  52,883,229,541) at the same degrees and widths. The engine `f4_fp` has changed
  since 2026-10-26; whether this is more counted work or work that was not
  counted before was not determined. A cost from this build is therefore not
  directly comparable with the October `field_ops`.
- **Two targets.** Not reached: stage 2 stopped on the first.

## What the memory stop does and does not show

- It shows that on this build the `N = 21` system's first target needs more than
  22,000,000 KiB of address space before its solve returns. That is a lower
  bound on the cell's memory need. It is consistent with the lead record's "at
  least about 32 GB"; it does not show how much is enough.
- Peak resident memory was 12.86 GiB when the address-space cap was hit. Part of
  the address space was not resident. The cap is on address space, which is how
  the recorded study capped its runs (`run.log`: "allocation failure under its
  6 GB cap (exit 134)", the same failure signature).
- It does not show a solving degree, not even a lower bound: the instrument
  reports only when a solve returns, and it has no step trace.
- Wall time is contended: another session's `pkm_tower_pilot` job and other
  sessions' builds shared the host and the compute slice. The 2,353 s is the
  time to the allocation failure, not a time to solve.

## What this means for the lead

The lead's registered discriminator has still not been measured. The symmetric
`m = 3` line remains `D = 4, 5, 5, 6, 6` at `N = 6, 9, 12, 15, 18`, and both
readings, "`D` bounded at 6" and "`D` rises by one every 6 in `N`", still predict
different values at `N = 21`. Nothing here is evidence for either.

## Specification notes

- The cell is the **symmetric** tower at `p = 786433`, as the lead record's next
  action names it. Three sources named in the task brief do not contain its
  command: `PRIME_FIELD_IC_CLOSURE_20261112.md` §4 (the msolve chain at
  `m ≥ 6`), and the 2026-12-10 log entry and PR #7688 (Spec A, an `m = 3`
  profiling solve; Spec B, the `D(8, 3)` cell). The command was taken from the
  study's `run.log` and no part was invented.
- The lead record gives two memory figures for this cell: "at least about 32 GB"
  in its next action, and "130–380 GB hosts" in `blocked_by` (that sentence
  covers this cell together with `m = 4`, `N = 20`). The first was used.
- The lead asks for a dedicated host. This host was shared and had about 29–30 GB
  available when the protocol was written; the cap of 22,000,000 KiB left about
  7 GB for the other work on it.

## Blockers

- **Memory.** The cell needs more address space than this host could give while
  other work ran on it. Not raised, by the protocol.
- **Resume checkpoint.** `scripts/checkpoint.sh gate` was not satisfied: no
  checkpoint upload token or cloud credentials on this machine, and
  `.resume/RESUME.md` is a tracked file on `main` belonging to another lane, so it
  was not edited.
- **Instrument.** A run that stops for memory leaves no trace of the step it had
  reached. Changing the instrument was outside this task.

## Next step

One step: run the same command (`PROTOCOL.md` §2, stage 2) on a host that can
give the process at least the lead's 32 GB, alone, with the memory cap stated
before the run. A host that also frees this machine's compute slice would do;
until then the cell stays unmeasured.

## Visual record

`report.svg` and `report.pdf` (rendered from it with `rsvg-convert`) carry the
recorded line, the two open readings at `N = 21`, and this run's outcome. The
canonical scoreboard, leaderboard, progress timeline and lab browser are left
unchanged: this study adds no IC/rho ratio, no priced row and no curve, and it
has no graphable result beyond the existing symmetric line.

## Files

`PROTOCOL.md`, `SEED_MANIFEST.json`, `manifest.precall.json`,
`manifest.build.json`, `manifest.postcall.json`, `INPUT_HASHES.sha256`, `run.sh`,
`runs/` (stage meta, rows, stderr, `/usr/bin/time` output, the first build
attempt's log), `report.svg`, `report.pdf`.

Sources checked (KB): `source:0ac2e5271a2e8868d253203f0f6976ab`
(`crypto-autoresearcher:knowledge/leads/ecdlp/ic-prime/LEAD-ICP-pkm-tower-algebraic-oracle.yaml`);
KB revision `d47bbc4827ae4884b5df841f6110b2f2`, refresh 2026-11-20. December
records were read from the repository.
