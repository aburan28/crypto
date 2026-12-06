# Completed native execution and reproduction

The source was published in [PR6109](https://github.com/isogeny-labs/crypto/pull/6109),
commit `d4c17ac0a92fd51c3f5eaf9209b575440521b2e7`, and its remote study blobs
verified at 2026-11-30T18:56:26Z before scientific calls. The original schedule
started at 18:56:38Z and ended at 18:56:39Z; all three mode exits were 0. Fresh
qualification started at 18:57:02Z and ended at 18:57:32Z, with launcher exit 0
and empty launcher stderr. These are workflow timestamps, not query timings.

The recorded commands were:

```sh
bash research/p192_degree311_signed_extension_jet_20261130/run-local.sh
bash research/p192_degree311_signed_extension_jet_20261130/qualify.sh
```

The first wrapper ran toy, P192 and carrier once. The second completed the exact
27-command roster: a fresh O2 build, three modes, three strict comparisons,
ten mutation creations and ten required rejections. All positive commands
exited 0; all required rejections exited 1. Each comparison reports
`strict_full_scope_semantic_match: true`.

The ten artifact controls are y, cost, false check, removed point, omitted check,
omitted hash, duplicate row, missing signed reference, extension cost and missing
extension ledger. The two extension controls use P192 outputs. Omitted check,
omitted hash, duplicate row, missing signed reference and missing extension
ledger each compare a corrupted copy with itself, so common omissions cannot
pass through equality alone. Both nonvacuous derivative controls and both new
malformed extension-input controls are internal to the P192 mode.

Only setup, jet-setup, evaluation, qualification, total-duration and peak-RSS
observations are excluded from semantic equality. Exact scopes, complete signed
outputs, control bindings, source/input hashes and all counter formulas remain
mandatory. Fresh O2 shares field/group arithmetic with the original; it is not
independent arithmetic replication.

Every argv, stdout/stderr, exit and native wait4 resource receipt is retained in
[the original archive](publication/local-20261130-a.tar.gz) and
[qualification archive](publication/qualification.tar.gz). Direct records are
[toy](publication/toy.json), [P192](publication/p192.json) and
[carrier](publication/carrier.json). The [result manifest](publication/RESULT_INPUTS.sha256)
binds publication artifacts, and [source custody](publication/source-custody.json)
records the pre-execution remote check. The benchmark metadata is
[`20261130T1856Z`](../../benchmarks/records/20261130T1856Z-p192-degree311-signed-extension-jet.json).

Each command used CPU 0, a 120-second deadline and 2-GiB virtual-memory cap.
For a later authorized reproduction, restore frozen
executables/runtime dependencies as described in publication/CUSTODY.txt and
validate all frozen hashes. Another host requires its own build/runtime record.
Use new output paths and a new benchmark record; never overwrite source freezes,
closed records or prior outputs. Preserve all failures and repair additively.

Keep base, extension, constant-product subset, conversion, guard, reference,
setup and qualification costs distinct. Candidate conversion calls are
instrumented; frozen reference conversions are source-derived. Toy setup
contains its jet-setup interval, so those observations must not be added.
Kernel discovery and opaque internals remain unpriced. The nonrational-x pole
branch was not exercised. [RESULTS.md](RESULTS.md) retains the toy regression,
all controls and the separate Round72 obligation. Physical benefit and full-order
extraction remain unresolved; no timing ratio, S3 or L2 admission follows.
