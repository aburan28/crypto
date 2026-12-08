# Run report: E40 five-column selector-SAT G0

Run date: 2026-12-08 UTC

Cell: `G0`, `p=8191`, `B=8`, five public Dickson columns

Standing: `[pcc:unverified]`

## Purpose and frozen boundary

This was the first and only launched cell under the committed
[selector-SAT protocol](../../PROTOCOL.md). It tested the same typed
five-selector elliptic-curve circuit through three required solver arms:
CaDiCaL ordinary CNF, CryptoMiniSat ordinary CNF, and CryptoMiniSat CNF-XOR.
The candidate inputs contained only public curve/base/target data. Expected
labels, supplied witnesses, secret scalars, discrete logarithms, pair tables,
half tables, and post-solver grader records were excluded.

Each child used one thread, a 120-second wall cap, a 2 GiB address-space cap,
and a 2 GiB formula/proof-file cap. The source, compiler, solver archives,
patches, proof checker, and executable hashes were committed before any
registered formula or solver call.

![The two ordinary-CNF backends completed both controls. The native-XOR
absent row timed out and stopped the registered protocol.](../../g0-outcome-flow.png)

## Execution and outcomes

The runner deterministically generated the planted and absent relations, then
rendered ordinary CNF and CNF-XOR from one typed gate IR. It alternated solver
order across target classes and launched the isolated truth grader only after
all solver children had exited.

| Backend/rendering | Planted | Absent | Registered consequence |
| --- | --- | --- | --- |
| CaDiCaL CNF | SAT; 58.28 s; model replay | UNSAT; 24.53 s; DRAT accepted | CNF remains live |
| CryptoMiniSat CNF | SAT; 8.704 s; model replay | UNSAT; 49.949 s; matching proof custody | CNF remains live |
| CryptoMiniSat CNF-XOR | SAT; 61.269 s; model replay | timeout at 120.014 s; no verdict | G0 gate failed |

Five of six required rows completed correctly. The absent native-XOR row
timed out without a verdict or exported solver counters. Under the frozen G0
rule, the registered mixed-rendering experiment therefore stopped and no B16
or held-panel solver row was launched. This outcome applies to the registered
rendering/backend pair; ordinary CNF remains a separate B16 hypothesis.

## Independent checks and charged work

- All three SAT outputs passed the exact recorded model/prefix verifier and
  independent affine E40 replay.
- The CaDiCaL absent trace was accepted again by the pinned `drat-trim` after
  lossless decompression. The checker reported `s VERIFIED`.
  `[pcc:unverified]`
- The isolated grader enumerated 32 signed assignments per target after the
  solver phase, recovered indices `[0,1,2,3,4]` with all signs positive for
  the planted target, and confirmed the absent target. It charged 160 affine
  additions per target.
- The frozen release test executables passed generator 13/13, grader 1/1, and
  runner 3/3. Formula rechecks reproduced all four committed SHA-256 values;
  the three recorded SAT prefixes/models replayed successfully.
- All six executable hashes match the two committed build receipts. All 34
  evidence JSON files and the benchmark record parse successfully.

Wall time is retained as shared-host diagnostic data, not as a speed or
cross-backend performance claim. Conflicts, decisions, and propagations stay
in their solver-native units.

## Evidence and custody

The [pre-call manifest](../../evidence/g0_20261208T0115Z/pre_call_manifest.json)
states that zero solver calls preceded custody and that every forbidden input
counter was false. The [cell summary](../../evidence/g0_20261208T0115Z/summary.json)
contains the six outcomes and the post-solver truth. The original
[post-call manifest](../../evidence/g0_20261208T0115Z/post_call_manifest.json)
binds 82 artifacts.

The SAT-side DRAT trace exceeded GitHub's single-file limit. Both raw proofs
were replaced by deterministic gzip members under the
[compression receipt](../../evidence/g0_20261208T0115Z/CUSTODY_COMPRESSION.json).
`gzip -t` passed, and decompression reproduces the original proof hashes. The
[benchmark record](../../../../benchmarks/records/20261208T0131Z-m61-dickson-m5-selector-sat-g0.json)
binds the resulting 84 Git files and 13 exact-count metrics. The owner directed
Git-only custody, so every raw entry remains `uploaded:false` and no S3 call
was attempted.

The scientific run preceded this post-run benchmark index. Its historical
top-level shell command was not captured and was not synthesized later. The
evidence retains the exact argv, executable identity, limits, exit status,
stdout/stderr hashes, timing, and resource fields for all 22 child commands.
The benchmark record's sole command is explicitly a later `gzip -t` custody
check, not the scientific launcher.

## Operational incidents

The first launch found that the parent `evidence/` directory did not exist and
stopped before generating a formula or invoking a solver. After the directory
was created, the identical runner invocation produced the retained run. No
solver row was retried or tuned. PR #7260 auto-merged while G0 ran, so result
artifacts were moved without modification onto result PR #7265.

Cargo is absent from the current runtime PATH. Final focused checks used the
already hash-frozen release test executables. Repository-wide benchmark
validation still reports 159 inherited historical-record problems and no
error for this record; this record passed close, raw-hash, report-current, and
focused policy checks.
