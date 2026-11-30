# A3 parallel workstream — executable degree-slope continuation

Date: 2026-11-29. Every statement in this note is `[pcc:unverified]`.

## Outcome

A3 is still open. The exact prior raw-presentation continuation is executable
in principle, but it cannot run on this host: the host has 17 GiB RAM, a
16-GiB cgroup, no swap, no msolve, and no AWS/EKS identity or runner route.
A user-space Rust toolchain was installed and the current `pkm_tower_pilot`
was built, but no solver cell was launched and no resource event is being read
as a degree result.

There are two distinct experiment families which must not be conflated:

1. The finished `m=3` sequence `6,6,7` and the censored `m=4,t=4` cells use
   **msolve 0.6.5 on sealed raw-presentation `.ms` inputs**. The direct next
   continuation is E2LOCMS45 P1/P2, not the quotient-ring lead arm.
2. The current lead-sweep example compares the same pilot's raw `f4_fp`
   baseline with its reduced quotient-ring `f4_fp_tower` lead. It is a valid
   presentation experiment, but switching solver, generator revision, target
   panel, and presentation does not by itself finish the original raw msolve
   degree ladder.

## Custody and checks performed

- `cryptanalysis` revision:
  `f5d4a273eef0d6dabc92a02ccce7dc4a4b6af1a6`.
- `suite/examples/pkm_tower_pilot.rs` SHA-256:
  `7efda8c44e912ca4c63bc51ad69eee7d12c9f43e52d3d2caa1f3fe7b8e607fe1`.
- `suite/src/cryptanalysis/f4_fp_tower.rs` SHA-256:
  `9009cf36d4aa0399d4482d798557fe4d0100ce58b5dc21d4e9b3ee198484b97e`.
- Workspace revision:
  `824c2f28d2764e3fd65e1d2e5265e0d6f4ed4fa2`.
- Registry SHA-256:
  `e840213ad5cfcc8c9d676204ee68ff3b9050f34bc91f73940a8327131d38bee2`.
- `pkm-tower-engine.json` SHA-256:
  `3d5b767858bf8f55282d432262986b33d6b6d2b083a913d17a9ab96f706d42a4`.
- `lead_sweep.py check` passed. Its phase-1 plan contains matched raw and
  `--engine tower` arms at `m=4` (`t=2..8`) and `m=5` (`t=3..8`), seed
  `1347112276`, `p=786433`, three planted plus three random targets, and all
  Kummer/Dickson/isogeny kinds. The registry ceiling is 12 GiB; a 58-GiB
  high-memory continuation therefore requires a recorded `--mem-gib 58`
  override on a host with at least 64 GiB, never on this host.
- The pilot flushes each JSONL row and reports `solving_degree_max`,
  `degree_reached`, matrix dimensions, timeout state, and planted-solution
  checks. It uses `--max-t-m4` for every `m>=4`, including `m=5`.
- KB MCP/wrapper was unavailable (`research-kb: no executable found`). Primary
  fallbacks inspected: workspace PR #161 / merge
  `9ba4185e7c9521c52864f773f3ab8a4b533e4d25`, its frozen protocol and runner,
  `docs/notes/pdp-measurement-20261122/VERDICT.md`, and the current lead-sweep
  protocol/source.

## Smallest exact raw continuation (m = 4)

Use the immutable E2LOCMS45 tree at workspace merge
`9ba4185e7c9521c52864f773f3ab8a4b533e4d25`, msolve tag `v0.6.5` / commit
`5e72b9d`, libflint 3.0.1, and its `run_one.py`. Run sequentially with eight
threads, a 58-GiB process cap, and the original 36,000-second deadline:

```text
python3 run_one.py P1_kummer_m4_t4 \
  ms/kummer_m4_t4_tower_0_p786433.ms 36000 58 8 \
  results.jsonl logs
python3 run_one.py P2_isogeny_m4_t4 \
  ms/isogeny_m4_t4_tower_0_p786433.ms 36000 58 8 \
  results.jsonl logs
```

The control cells C1/C2 must run first on the same image/host and reproduce
finished degree 7 and respectively 21,665 / 21,736 maximum columns. Input
SHA-256 values are:

| cell | input SHA-256 |
|:--|:--|
| C1 Kummer `m=4,t=3` | `06b752594d34702942b75e26ba9b58d09b6b1c490b8a85a552a1b5af42d199c1` |
| C2 isogeny `m=4,t=3` | `0c99d470ecad056b41ded9f51284920edabe9f59fd8122c162aa81979f613a0b` |
| P1 Kummer `m=4,t=4` | `7bffc871cf84364bff3ab2775aa265b461546da642c6344b5981b8ae3b08bc14` |
| P2 isogeny `m=4,t=4` | `833e9b07a4237ec9829c5eb0ec49c92f194d6ba7d9ab53b5287bb2ce647d5cb6` |

Only `rc=0`, a written reduced basis, and a fully parsed F4 table make
`max_step_degree` a finished degree. OOM, timeout, kernel kill, or nonzero exit
is `INCOMPLETE` and yields a lower bound only. Preserve complete logs, basis
hash/head, peak process-tree RSS, image digest, Job/Pod UIDs, and S3 manifest.

## Missing m = 5 raw ladder

E2LOCMS45 seals no `m=5` Kummer/isogeny raw inputs, so the owner-requested
`m=5` slope still cannot be launched as a continuation without prospectively
freezing them. The missing generator mode is now implemented and merged in
cryptanalysis PR #2150 (implementation head
`521f7c94ba035422cfb3ae5bb807edcb3d762b91`). `pkm_tower_pilot
--export-only` reuses the existing msolve serializer, checks planted solutions,
emits `pkm-system-export/v1` with `solver_invoked=false`, omits degree/matrix
fields, and returns before either F4 engine. Its focused release test passed.

A bounded `m=5,t=3`, p=786433, seed=1347112276 smoke exported one planted
Kummer system with SHA-256
`91b005186c6a9632752042be2816016f6294657bf04ee36330237bf36ade8276`
and one isogeny system with SHA-256
`04edd5d49ebc1521828f447ccc5f74898fd7c0cb7dd6c03aa0a266241d666b9f`;
both rows reported `solver_invoked=false` and `planted_ok=true`. These are
development input fixtures, not degree results.

The first two complete-panel custody attempts are retained in cryptanalysis PR
#2158. Attempt 1 generated 36 raw systems and 36 solution sidecars in 2.771 seconds
at 0.0151 GiB peak RSS, but the wrapper invocation omitted the program's
separate `--out` argument. Only a one-row summary was retained, not the 36
required `pkm-system-export/v1` receipts, so the attempt is `INVALID` under
its frozen acceptance rule. A separately frozen corrected attempt named an
output inside a parent directory that had not been created; it crashed before
the first cell in 0.021 seconds (exit 101, 0.0151 GiB peak RSS). Both remain
`INVALID` and supply no solving degree.

After the owner's explicit continuation, a newly frozen third attempt created
and write-tested its output parents before its one permitted launch. It is
retained in cryptanalysis PR #2168 and passed its complete acceptance rule:
36 `pkm-system-export/v1` rows plus one summary; six rows in every
Kummer/isogeny `t=3,4,5` cell; 18 planted and 18 random targets; all 18 planted
checks true; 36 raw systems and 36 solution sidecars; all row/sidecar hashes
matching; and no solver degree or matrix fields. The watchdog returned exit 0
in 2.769 seconds at 0.0151 GiB peak RSS under the frozen 4-GiB/1,800-second
envelope. This accepts the input panel only; `solver_invoked=false` in every
row, so it supplies no degree. `[pcc:unverified]`

The next protocol step is to replay the `m=4,t=3` controls against E2LOCMS45,
then run the sealed m=4 P1/P2 inputs and accepted m=5 panel sequentially under
the same 58-GiB/36,000-second per-cell envelope. A4's `blockdiv4` ladder can
inform the same bounded-degree question, but it is a different symmetric
presentation and does not replace this raw control.

## Submission state and duplicate guard

- The `crypto` GitHub `isolab-experiment.yml` builds the crypto repository's
  fixed payloads; it does not build the cryptanalysis PKM pilot or E2LOCMS45
  msolve payload. `cryptanalysis` has no enabled Isolab/PKM workflow.
- A valid EKS route therefore still needs a reviewed digest-pinned command
  image containing msolve, the sealed inputs, runner, and checker, plus live
  capacity/cost/checkpoint admission. GitHub authentication alone is not such
  a route.
- `crypto/docs/ACTIVE.md` currently lists another 2026-11-29 lane,
  `claude/optimistic-pascal-ah2680`, pursuing the raised-memory `m=4`
  isogeny-versus-Kummer cell. Check that lane and existing receipts before any
  launch; do not create a duplicate job after an ambiguous submission.

## Decision rule

For each fixed `(m,kind,target-panel)`, compare only finished degrees at
successive tower levels. Kill the bounded-degree hypothesis only when every
successive tested level rises by at least one. A flat finite prefix keeps the
lead open, and any censored level keeps that comparison incomplete. Raw and
quotient-ring series are reported separately.
