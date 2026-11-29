# Prospective A4 external-builder protocol amendment

State: **ready for review, not approved, no execution authority**.
Amendment ID: `A4-radical-divisor-external-builder-20261129`.
All claims are `[pcc:unverified]`.

## Narrow exception

The lead-testing protocol normally requires a decomposition presentation to be
a cryptanalysis `ic` plug-in or a PKM-pilot flag. This prospective amendment
would admit exactly one exception: A4's frozen `fulldiv` and `blockdiv4`
builders from workspace revision
`eaf24f9d387f9a5331ce108f395d4799e2e93af6`, executed only by the bound
`spec.json` and `run_ladder.py`.

It does not admit another external harness, another lead, another revision, or
another cell. It does not change the lead-testing baseline/gate. The purpose is
only to obtain the requested finished-degree ladders under the same process
isolation and resource-status semantics. Review or approval of this exception
would not make an execution result verified.

## Bound implementation

`amendment.json` is the normative machine record. It binds:

- `spec.json` SHA-256
  `ca8da1c52a03ae50edfa7dccd02392f3230b0bbdbfd3d4e9a681bc345f2bae1b`;
- `run_ladder.py` SHA-256
  `55dfd3ca6092439c655a7a995f39d0f4885eff3ce5d54a08af3cc299f9721532`;
- the amendment checker and schema hashes;
- the complete three-file builder chain (`sph.py`,
  `builders_symblock.py`, `symint.py`);
- workspace lead-sweep revision
  `824c2f28d2764e3fd65e1d2e5265e0d6f4ed4fa2`, runner SHA-256
  `0d660c8e76f27c1ca6f6597711ce1fc630a2212478da7bd7b6421bfffa95559f`,
  and registry SHA-256
  `e840213ad5cfcc8c9d676204ee68ff3b9050f34bc91f73940a8327131d38bee2`.

The checker admits only `state=prospective-ready-for-review` with
`approved=false`. Approval requires a separate reviewed change of the machine
record and cannot be inferred from a passing self-check.

## Frozen execution semantics

The adapter invokes `tools/lead_sweep.py:watched_run` for each process group.
The exact envelope is:

- effective memory allocation at least 64 GiB;
- process-tree RSS ceiling 58 GiB;
- stop when host `MemAvailable` falls below 2 GiB;
- 36,000-second outer wall per cell;
- inner msolve address-space limit 57 GiB and timeout 35,400 seconds;
- one cell at a time;
- zero automatic retries;
- a finite positive cost ceiling and an original absolute UTC deadline.

The registry's ordinary 0.5 GiB host floor is not used. The adapter explicitly
passes 2 GiB to the same watchdog implementation. A watchdog kill, inner
timeout/OOM, crash, parse failure or missing cell is `INCOMPLETE`, never a
degree observation.

## Parse control and cells

Before any requested cell, replay random-target `fulldiv`, m=4, t=3, N=8,
20-bit field generator, seed 1, direct encoding. The record must be unique,
status `ok`, and solving degree 8. Any mismatch stops the ladder.

After that control, run exactly this order:

1. `fulldiv`: m=4, t=4, N=16, direct;
2. `fulldiv`: m=4, t=5, N=32, direct;
3. `fulldiv`: m=4, t=6, N=64, direct;
4. `blockdiv4`: m=5, t=3, N=8, chain;
5. `blockdiv4`: m=5, t=4, N=16, chain;
6. `blockdiv4`: m=5, t=5, N=32, chain.

Every cell uses bits 20, seed 1 and a random target. Any cell/order/input change
invalidates the amendment rather than creating a new A4 run.

## Custody and invalidation

Before submission, check live jobs and private receipts for the same request.
The adapter refuses an existing output directory. The private encrypted receipt
root must retain the manifest, summary, Job/Pod UIDs, actual OCI digest, tool
binary hashes, source hashes, solver log, watchdog record, parsed result, exact
`input.ms`, and its hash. The command image digest in the receipt must equal the
submitted digest.

No interrupted cell is resumed or automatically retried under this amendment.
An infrastructure failure before solver start may be considered only by a new
reviewed request with the original deadline and cost accounting; it is not an
automatic action of this adapter.

`amendment.json` gives the complete invalidation-code set. In particular, do
not launch or interpret results if the amendment has not been approved, a
binding/source/registry/tool/image hash differs, the image digest is unknown,
the memory/resource envelope changes, the control fails, the record is
ambiguous, input custody is missing, a duplicate exists, deadline/cost
admission fails, or a witness/logarithm check fails.

## Decision rule

Evaluate m=4 and m=5 separately. Kill the bounded-degree hypothesis only when
all three requested cells at that m finish and both successive doublings obey
`D(t+1) >= D(t)+1`. Any unfinished cell makes that m ladder `INCOMPLETE`.
Three finished cells without both rises yield `KEEP_OPEN_FINISHED_PREFIX`; a
flat finite prefix is not a bounded-degree proof.

This amendment does not use lead-sweep's default PKM `max_cols` pass/fail rule.
It extracts the explicitly requested finished solving degree while preserving
matrix sizes, degree profiles, wall time and memory as evidence.

## Machine check and controls

Materialize the exact source subtree and run:

```bash
python3 check_amendment.py \
  --source-root MATERIALIZED/docs/notes/sumpoly-splitting-20261124 \
  --workspace-root /workspace/workspace-repo \
  --self-test
```

The positive control validates every binding and semantic equality. Nine
mutation-negative controls must reject: spec hash, transitive source hash, RSS
ceiling, host floor, cell order, parse degree, decision rule, retry count and a
premature approval claim. `amendment-controls.json` is the frozen local output.

## OCI construction status

`oci/image-plan.json` and `oci/Dockerfile.a4.in` define a network-free,
vendor-and-hash construction path for linux/amd64 with msolve 0.6.5 at
`5e72b9d`, Singular, Python 3.12.14, SymPy 1.14.0, python-flint 0.8.0 and mpmath
1.3.0. The builder sources are copied and checked by SHA-256.

The plan is intentionally blocked: there is no reviewed base-image digest,
Singular version/source/archive digest, msolve archive digest, wheel hashes,
built binary hashes or final OCI digest. Nulls are blockers, not wildcards.
The Dockerfile is a `.in` template and must not be submitted as an image until
all real pins are supplied, reviewed, built and qualified. No image was built
or launched here.
