# A3/A4/A7 high-memory job custody

These jobs are **specified but not submitted** `[pcc:unverified]`. The current
runtime lacks both an authorized Isolab identity and a supported command image.
The commands below preserve the requested cells; they are not completion
receipts.

## Frozen sources

| component | revision / SHA-256 |
|:--|:--|
| cryptanalysis | `f5d4a273eef0d6dabc92a02ccce7dc4a4b6af1a6` |
| `suite/examples/pkm_tower_pilot.rs` | `7efda8c44e912ca4c63bc51ad69eee7d12c9f43e52d3d2caa1f3fe7b8e607fe1` |
| `suite/src/cryptanalysis/f4_fp_tower.rs` | `9009cf36d4aa0399d4482d798557fe4d0100ce58b5dc21d4e9b3ee198484b97e` |
| workspace trunk | `824c2f28d2764e3fd65e1d2e5265e0d6f4ed4fa2` |
| lead-sweep registry | `e840213ad5cfcc8c9d676204ee68ff3b9050f34bc91f73940a8327131d38bee2` |
| PKM tower-engine lead | `3d5b767858bf8f55282d432262986b33d6b6d2b083a913d17a9ab96f706d42a4` |
| A4 harness source revision (workspace PR #123) | `eaf24f9d387f9a5331ce108f395d4799e2e93af6` |
| `sumpoly-splitting-20261124/harness/sph.py` | `d64ffdf41d895f2044c362fdeff5e7e17d9e3eceac271788bc305c65f1a9caf0` |
| `sumpoly-splitting-20261124/symblock/builders_symblock.py` | `fed6f2067bc170e1de07abf28a29bfefdad5df612b6813672df3ae0c73403f01` |
| A7 character-design source | `13dabdd80679e794a159b8fbbdd3f3f896a6fd4f85b04f29a12bb3e90ac12be8` |
| A7 Cargo lock | `a4ee69e358a26e81a52bce53c40c59b30907a14b03f6c1f4e67ef9d8cc341045` |
| A7 `(k,c)=(10,5)` certificate | `c5746830cf82ac1c38ffa7a8416bead7cbb684d20f0be6be832e90c97c6fca7f` |
| msolve | tag `v0.6.5`, commit `5e72b9d` |

## Shared execution envelope

- one process at a time;
- x86-64 Linux, at least 64 GiB RAM;
- process-tree RSS ceiling 58 GiB and host floor at least 2 GiB;
- no swap-based reinterpretation of a finished degree;
- 10-hour wall ceiling per A3/A4 cell and per A7 exact solve;
- zero automatic retries; one explicit retry allowance only for a classified
  infrastructure failure before the solver starts;
- retain stdout/stderr, watchdog JSON, source/input hashes, peak RSS, exit
  status, solver degree profile, and largest matrix;
- resource kills are `INCOMPLETE`.

The original absolute deadline must be added at submission time and must not be
extended on retry. Cost must be checked against the then-current Isolab daily
and monthly ledgers.

## A3 — raw and quotient-ring PKM tower cells

The current lead-sweep example
`docs/lead-testing/examples/pkm-tower-engine.json` expresses m=4 and m=5 for
Kummer, Dickson, and isogeny towers, with matched seeds and controls. The
baseline arm supplies the raw Kummer degree data; the lead arm supplies the
quotient-ring presentation. Its exact plan is generated with:

```bash
LEAD_SWEEP_CRYPTANALYSIS=/work/cryptanalysis \
python3 tools/lead_sweep.py plan \
  docs/lead-testing/examples/pkm-tower-engine.json --phase 1
```

For the requested high-memory continuation, execute the planned m=4 and m=5
commands individually under the 58-GiB watchdog, retaining every t row. The
decision uses **finished maximum F4 degree by t**, not the lead-sweep's default
`max_cols` performance gate:

```text
kill bounded-degree if finished D(t+1) >= D(t)+1 at each successive tested level;
otherwise keep open (a flat finite prefix is not a proof of boundedness).
```

Implementation audit: current cryptanalysis main contains the raw and tower
engines needed by this example. This runtime cannot build it (`cargo: command
not found`). The separate `pkm-sym-presentation.json` is not an A3 substitute;
its `--presentation sym` flag was merged in cryptanalysis PR #2004 but is absent
from the current file after later merge history, so that spec/source pair must
not be launched without reconciliation.

## A4 — fulldiv / blockdiv4 ladder

Materialize the two frozen PR-123 sources above and run these six cells. `T` is
the tower level with `N=2^T`.

```bash
python3 tools/lead_sweep.py watch --mem-gib 58 --wall 36000 \
  --log OUT.watch.json -- \
  python3 harness/sph.py run --plugin symblock/builders_symblock.py \
    --builder BUILDER --m M --t T --bits 20 --seed 1 --random \
    --encoding ENCODING --timeout 35400 --mem-gb 57
```

| m | N | T | builder | encoding |
|--:|--:|--:|:--|:--|
| 4 | 16 | 4 | `fulldiv` | `direct` |
| 4 | 32 | 5 | `fulldiv` | `direct` |
| 4 | 64 | 6 | `fulldiv` | `direct` |
| 5 | 8 | 3 | `blockdiv4` | `chain` |
| 5 | 16 | 4 | `blockdiv4` | `chain` |
| 5 | 32 | 5 | `blockdiv4` | `chain` |

Decision: kill bounded degree only if the **finished** degree rises by at least
one at every N doubling. Preserve the already finished smaller cells as replay
controls, but do not replace any requested cell with them.

Implementation audit: fulldiv/blockdiv4 are not plug-ins in the current
cryptanalysis pilot and have no `lead-testing.lead/v1` spec. The old commands
use only the lead-sweep watchdog, not the full registry/gate. A4 therefore has
an implementation obligation before it can truthfully be called a run “under
the lead-sweep protocol”: add a validated lead kind/pilot presentation or an
explicit protocol amendment that admits this frozen external builder. Merely
placing the old Python command in a 64-GiB pod does not satisfy that obligation.

## A7 — exact c=5 character-design degree

First replay the certificate with the independent chain checker. Then build the
frozen character-design crate and run exact joint d=4; if it does not separate,
continue to exact joint d=5. Run the ball d=5 arm as the declared control. Each
arm is a separate 58-GiB process.

```bash
CHARDESIGN_DMIN=4 target/release/lead1-chardesign chardesign-cert \
  family_p65537_n3_k10_D5.cert 18 0 3 4 joint

CHARDESIGN_DMIN=5 target/release/lead1-chardesign chardesign-cert \
  family_p65537_n3_k10_D5.cert 18 0 3 5 joint

CHARDESIGN_DMIN=5 target/release/lead1-chardesign chardesign-cert \
  family_p65537_n3_k10_D5.cert 18 0 3 5 ball
```

Stop after the least exact joint degree that separates is certified. A subset
shell result is inconclusive. Compare the c=4 value 3 with the certified c=5
value; two points do not by themselves prove an asymptotic linear law, so any
“linear slope” conclusion must state the extrapolation assumption explicitly.

## Submission blockers observed

1. no AWS CLI, AWS/Isolab environment, or Isolab MCP tool;
2. no checkpoint upload token and no AWS fallback (`checkpoint.sh list` fails
   at `aws: command not found`);
3. no Rust/Cargo toolchain in this runtime;
4. no reviewed digest-pinned command image containing these exact inputs; and
5. A4 lacks a full lead-sweep plug-in/spec, as described above.

These are infrastructure/implementation blockers, not solver outcomes.
