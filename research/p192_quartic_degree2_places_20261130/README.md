# P-192 degree-two tangent places

This directory implements the first preregistered successor to the frozen
tangent experiment.  It retains every ordinary irreducible tangent residual as
one degree-two closed place, checks the corresponding quartic relation with
actual KM arithmetic, evaluates both Frobenius conjugates through the retained
map, descends their trace to P-192 and checks the transported relation.

`degree2_producer.cpp` uses GMP polynomial-residue arithmetic and extends the
existing KM representation by two base-field constraints per quadratic place.
`degree2_checker.cpp` reconstructs the schedule with a separately coded
two-coordinate field and checks target sums with OpenSSL.  Quartic place keys
and signed target-trace keys remain separate throughout.

The reproducible entry point is:

```sh
./run.sh ACCEPTED_FIXED_BASE.json ACCEPTED_CONIC.json OUTPUT_DIRECTORY
```

It builds both executables with strict warnings, runs zero-input algebraic
controls, performs one complete producer/checker run, repeats the producer for
byte determinism, checks immutable inputs and emits per-stage wall, CPU and RSS
receipts.  Stage timings are retained outside the deterministic scientific
payload; replay requires identical payload bytes and stage names, not identical
clock readings.  See `PROTOCOL.md` and `CAPACITY.md` for the frozen schedule and
execution gate.

## Current standing

The sources compile and their non-scientific extension-field controls pass.
No 1,536-source successor run has been executed, so there is no relation yield,
rank or cost result yet.  Dispatch remains blocked at the shared AWS role's
immutable GitHub OIDC trust boundary; the exact failure and repair/readback
contract are preserved by PRs #5843 and #5852.  Do not interpret that
infrastructure failure as a zero-yield experiment.

No PCC record is minted: this is scoped relation infrastructure, not a
coordinate-only evaluator for arbitrary target points.
