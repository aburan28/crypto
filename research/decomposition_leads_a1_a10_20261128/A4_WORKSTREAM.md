# A4 radical symmetric divisor tower workstream

Status: adapter and prospective external-builder amendment implemented and
locally validated; amendment ready for review but not approved; six high-memory
cells not started. Every statement below is `[pcc:unverified]`.

## Result of the implementation audit

The frozen PR-123 experiment is reproducible as an external builder, but it is
not a `lead-testing.lead/v1` plug-in. The unamended lead-testing protocol says
that a factor-base/decomposition presentation must be a cryptanalysis `ic`
plug-in or a flag of the PKM pilot. `fulldiv` and `blockdiv4` are instead
registered dynamically in `harness/sph.py`. Therefore the six cells can be run
with the lead-sweep watchdog, but cannot truthfully be called a full lead-sweep
run unless either:

1. the builders are ported into the cryptanalysis pilot; or
2. a reviewed protocol amendment admits this exact external-builder adapter.

The second path is now concrete in `a4_adapter/`. `spec.json` freezes the six
requested cells and one parse control. `run_ladder.py` validates source hashes,
registry hash, tools and effective memory; records binary hashes and versions;
runs one process at a time through the lead-sweep `watched_run` implementation;
uses the required 58 GiB process-tree ceiling, 2 GiB host-available floor and
10-hour wall; retains the exact msolve input; parses one solver record; and
applies the requested degree rule separately at m=4 and m=5.

The protocol-preparation package now also contains:

- `PROTOCOL_AMENDMENT.md`, the prospective narrow exception;
- `amendment.json` and `amendment.schema.json`, the normative machine record;
- `check_amendment.py`, a standard-library binding/lint checker;
- `amendment-controls.json`, the frozen positive plus nine mutation-negative
  control results; and
- `oci/image-plan.json` plus `oci/Dockerfile.a4.in`, a deliberately blocked
  digest-pinned construction plan.

The amendment is **ready for review, not approved**. A passing checker proves
that the prospective record binds this adapter; it does not authorize a run.

This audit found two custody differences from the earlier launch note:

- `builders_symblock.py` imports `symint.py`. Its source must be frozen too:
  SHA-256 `9dbf69669fa24f7e86b0087c8a1105da2aaf0de724593722af97b7c7e10e0b97`.
- `lead_sweep.py watch` reads the registry's 0.5 GiB host floor and has no
  override. The requested A4 envelope says 2 GiB. The adapter therefore imports
  `watched_run` directly and supplies `host_floor_gib=2`, while validating the
  frozen registry hash `e840213ad5cfcc8c9d676204ee68ff3b9050f34bc91f73940a8327131d38bee2`.

The three frozen local sources are:

| path below `docs/notes/sumpoly-splitting-20261124/` | SHA-256 |
|:--|:--|
| `harness/sph.py` | `d64ffdf41d895f2044c362fdeff5e7e17d9e3eceac271788bc305c65f1a9caf0` |
| `symblock/builders_symblock.py` | `fed6f2067bc170e1de07abf28a29bfefdad5df612b6813672df3ae0c73403f01` |
| `symblock/symint.py` | `9dbf69669fa24f7e86b0087c8a1105da2aaf0de724593722af97b7c7e10e0b97` |

All come from workspace revision
`eaf24f9d387f9a5331ce108f395d4799e2e93af6`. The adapter also validates the
workspace registry from revision
`824c2f28d2764e3fd65e1d2e5265e0d6f4ed4fa2`; the live runner file at that
revision has SHA-256
`0d660c8e76f27c1ca6f6597711ce1fc630a2212478da7bd7b6421bfffa95559f`.

## Frozen cells and commands

The fixed mathematical command inside every watched cell is:

```bash
python3 SOURCE/harness/sph.py run \
  --plugin SOURCE/symblock/builders_symblock.py \
  --builder BUILDER --m M --t T --bits 20 --seed 1 --random \
  --encoding ENCODING --timeout 35400 --mem-gb 57 \
  --keep-input OUT/cells/CELL/input.ms
```

The adapter surrounds it with the same process-group/RSS watchdog code as
`tools/lead_sweep.py`, but with the frozen 2 GiB host floor. Requested cells:

| cell | m | N | t | builder | encoding |
|:--|--:|--:|--:|:--|:--|
| `m4-n16-fulldiv` | 4 | 16 | 4 | `fulldiv` | `direct` |
| `m4-n32-fulldiv` | 4 | 32 | 5 | `fulldiv` | `direct` |
| `m4-n64-fulldiv` | 4 | 64 | 6 | `fulldiv` | `direct` |
| `m5-n8-blockdiv4` | 5 | 8 | 3 | `blockdiv4` | `chain` |
| `m5-n16-blockdiv4` | 5 | 16 | 4 | `blockdiv4` | `chain` |
| `m5-n32-blockdiv4` | 5 | 32 | 5 | `blockdiv4` | `chain` |

Before those cells, the adapter replays `m=4,t=3,N=8,fulldiv,direct` and
requires a finished solving degree of 8. This is the parse/source control from
the frozen report. A mismatch stops the ladder before any requested cell.

Materialize the exact source subtree, inspect every command, and validate the
environment with:

```bash
git -C /workspace/workspace-repo archive \
  eaf24f9d387f9a5331ce108f395d4799e2e93af6 \
  docs/notes/sumpoly-splitting-20261124 | tar -x -C MATERIALIZED

python3 a4_adapter/run_ladder.py plan \
  --source-root MATERIALIZED/docs/notes/sumpoly-splitting-20261124

python3 a4_adapter/run_ladder.py check \
  --source-root MATERIALIZED/docs/notes/sumpoly-splitting-20261124 \
  --workspace-root /workspace/workspace-repo
```

After a reviewed amendment, a digest-pinned image and Isolab admission are
available, the bounded launch is:

```bash
python3 a4_adapter/run_ladder.py run \
  --source-root MATERIALIZED/docs/notes/sumpoly-splitting-20261124 \
  --workspace-root /workspace/workspace-repo \
  --out PRIVATE_RECEIPT_ROOT/a4-divisor-ladder-RUN_ID \
  --deadline YYYY-MM-DDTHH:MM:SSZ \
  --cost-ceiling-usd FINITE_POSITIVE_AMOUNT
```

The runner refuses an existing output directory, effective memory below 64
GiB, an expired/unzoned deadline, a nonpositive cost ceiling, a changed source
or registry hash, or missing `msolve`/`Singular`. It performs no automatic
retry. Each requested cell gets its own `solver.log`, `watchdog.json`, exact
`input.ms`, input hash and parsed `result.json`; `summary.json` applies the
decision rule.

## Existing frontier and decision rule

The existing frozen random-target rows are m=4 fulldiv degree 8 at N=8 and
N=16, and m=5 blockdiv4 degree 16 at N=8. The N=32 m=4 and N=16 m=5 rows did
not finish under the earlier small envelope; N=64 m=4 and N=32 m=5 were not
run. These observations do not determine a slope.

For each m independently, `KILL_BOUNDED_DEGREE` requires all three requested
cells to finish and both successive degrees to rise by at least one. A resource
kill, crash, parser failure or missing cell is `INCOMPLETE`. Three finished
cells without both rises produce `KEEP_OPEN_FINISHED_PREFIX`; a flat finite
prefix is not a boundedness proof.

## Validation performed here

- `python3 -m py_compile a4_adapter/run_ladder.py`: pass.
- `python3 -m json.tool a4_adapter/spec.json`: pass.
- Exact-source archive validation: all three hashes pass.
- `plan`: emits the parse control plus the six requested commands in the
  frozen order.
- `check`: reaches the dependency admission and stops at `required tool is
  unavailable: msolve` on this 16 GiB runtime. `Singular` is also unavailable.
- The runtime's cgroup memory limit is 16 GiB, so `run` would also refuse it
  before starting a cell.
- `check_amendment.py --self-test`: positive binding control passes; all nine
  mutations reject (spec hash, transitive source hash, RSS ceiling, host floor,
  cell order, parse degree, decision rule, retry count, premature approval).
- JSON syntax for the spec, amendment, amendment schema, frozen control receipt
  and OCI image plan: pass.
- The OCI plan remains non-launchable: base-image, Singular, source-archive,
  wheel, binary and final image digests are deliberately null until real
  reviewed values exist.

The connected research-KB MCP and its local executable are unavailable in this
runtime. Sources used instead: the frozen PR-123 plan/report/builders, the
current lead-testing protocol/registry/runner, and the parent sweep protocol.

## Remaining blocker

No solver cell has started. The external-builder amendment is prepared but not
approved. A4 remains open until that amendment or a cryptanalysis port is
reviewed, every real OCI dependency/output digest is filled and qualified, and
a >=64 GiB Isolab job is admitted. Missing approval, tool/image pins or runner
capacity is not solver evidence.
