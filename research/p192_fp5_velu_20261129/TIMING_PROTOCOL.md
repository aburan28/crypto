# Local timing protocol, frozen before measurement — 2026-11-29

Continue the owner's “Run it locally” / “Keep going” instruction. Measure the
qualified degree-311 implementation, without changing its arithmetic or counters.
Preserve the local/Git custody exception from LOCAL_RUN_AMENDMENT.md; native
benchmark records retain hashes and Git raw files, with S3 upload left to CI.
No S3 or L2 admission is asserted by this protocol.

## Required evidence

| Requirement | Frozen evidence |
|---|---|
| Correctness | All six nonzero previous fixtures equal their pinned complete-point images; three addition backends agree on P+[17]G; timed batches retain and check every fixture's last output |
| Setup | Separately time reference loading, all field candidates, source guard/order recurrence, kernel construction, map preparation, fixtures and OpenSSL context setup; report counts and process memory high-water snapshots |
| Evaluation | Original, paired, trace A, trace B on the same six inputs; 4 full sweeps = 24 calls per batch |
| Addition baselines | BigUint base-field affine addition: 1024 sweeps; OpenSSL projective addition A/B: 4096 sweeps; OpenSSL addition plus affine encoding: 1024 sweeps; all use the same six inputs and [17]G |
| Noise | One untimed warm-up batch per arm, then 9 rounds, rotating arm order and reversing odd rounds; trace and OpenSSL identical-arm A/A pairs |
| Measurement | Monotonic wall and native thread CPU nanoseconds, batch and per-call values, min/median/max, paired ratios; no separate process startup inside per-call intervals |
| Admission | tools/isolated_bench.py on CPU 0, settle 2 s, default max-other-cpu 0.10 and max-psi 5.0, cooperative lock, no concurrent agent build/test work; report contention honestly |

A/A clock acceptance: median A/B in [0.90,1.10] and every paired ratio in
[0.75,1.25], for each duplicate arm pair and clock. Keep failures rather than
change thresholds. A claimed local wall-time comparison additionally needs
the isolation record to be uncontended. CPU time and deterministic counters
remain separate evidence; no cross-clock ratios. Counts are the existing
nested instrumented counters, never a surrogate for optimized implementation cost.

The Rust affine baseline uses the same BigUint dependency with direct Fp
arithmetic. OpenSSL 3.5.7 supplies a separate optimized native P-192 baseline;
record the linked version. Its projective arm excludes affine normalization,
while its affine arm includes uncompressed point encoding. Inputs are prepared
and checked before timing. Evaluators retain their own per-call source guards.
All timed methods include their actual allocation/FFI/bookkeeping costs.

## Bounds and reporting

One process/thread; 120-second outer cap per native run, 2-GiB virtual-memory
ceiling; no cloud spend; at most one measured process unless a concrete code
defect requires one corrected attempt. At most two admission attempts, the
second only following an observed change of contention state. No unchanged
measurement retry, calibration sweep or adaptive batch size. No builds/tests
while the timing process is active.

Freeze source and launcher in GitHub before execution. Use benchrec.py to
register/run/close; retain raw native JSON, isolation records, stdout/stderr,
host/toolchain/CPU manifests, source and binary hashes. Publish report and
plots/PDF, copies in benchmarks/, and bench.record/v1 metadata. A refused,
censored or noisy attempt stays visible and does not satisfy missing timing.

For an admitted clock, derive K = trace-call time / addition time separately
for each addition backend. The conditional interval ceil(K/epsilon), for
epsilon=0.10 or 0.01, bounds *additional evaluator overhead* in a model with
one such addition per ordinary step and one map call every m steps. It does
not optimize m or establish a quotient walk: carrier updates, return maps,
hashing, state storage and mixing are not implemented here. The isogeny-trigger
interval is separate from distinguished-point collection frequency. Round-72
remains a separate open task.
