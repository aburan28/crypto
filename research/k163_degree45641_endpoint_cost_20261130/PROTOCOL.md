# Protocol: matched K-163 source and degree-45,641 endpoint arithmetic

Study ID: `k163-degree45641-endpoint-cost-20261130-v1`.

Status: preregistered and unrun. This protocol does not admit execution while
`scripts/checkpoint.sh gate` fails.

## Objects and hypothesis

The source is SEC 2 sect163k1 over GF(2^163), representation
`EC1N163Csect163k1h38cbcc381b09`, with prime subgroup order
`0x4000000000000000000020108a2e0cc0d99f8a5ef`. The destination is

`y^2 + x*y = x^3 + x^2 + 0x7b575404640ce600978ba371e5885cb908ded72c4`.

The predecessor lane observed a degree-45,641 forward map, its dual, signed
compositions equal to `[45641]`, and subgroup recovery. Its one correctness
run is construction evidence, not a benchmark.

The arithmetic prediction is deliberately two-sided. Generic Lopez--Dahab
source and endpoint ladders should have the same formula shape, while the
source additionally has a cheap coordinate-squaring endomorphism because its
coefficients lie in F2. The endpoint coefficient is not fixed by one squaring,
so that exact tau route does not automatically transfer. Measurements may show
no wall effect, a loss, or a replacement advantage; none is assumed.

## Frozen public inputs

`scalar-panel.json` contains 20 nonzero public scalars below the subgroup
order: eight boundary/diagnostic values and twelve hash-derived values. The
master seed is SHA-256 of UTF-8
`isogeny-labs/crypto/k163-endpoint-cost/2026-11-30/v1`. Derived scalar `i` is
the first 21 bytes of SHA-256 of the exact byte concatenation

`UTF8("k163-endpoint-cost/scalar/v1") || 0x00 || UTF8(master_seed_hex) || UTF8(i_as_8_lower_hex_digits)`.

Its first byte is masked with `0x03`, producing a positive value below 2^162
and therefore below the subgroup order. The twelve materialized values in the
manifest, not a reimplementation of this prose, are the run inputs. Duplicate
or zero derivations invalidate the panel. The scalar order is fixed as listed.

## Arms

1. `source-ld-a`: repository Lopez--Dahab scalar multiplication on sect163k1.
2. `source-ld-b`: byte-identical A/A label.
3. `identity-isomorphism-null`: the explicit identity coordinate isomorphism
   of sect163k1, using the same point and implementation.
4. `source-tau-naf`: arbitrary-width Solinas tau-NAF evaluated on the stored
   163-point coordinate-squaring orbit of the source generator. Orbit setup is
   reported separately from per-scalar additions.
5. `endpoint-ld`: the same repository Lopez--Dahab implementation on the
   certified endpoint and mapped generator.

The generic comparison is a formula/implementation control. The meaningful
source baseline is the faster validated result among source LD and source
tau-NAF for the declared workload; both remain visible and neither may be
discarded after outcomes.

## Correctness and mutations

Before measurement:

- verify both generators are on their exact curves and killed by the named
  subgroup order;
- reject the endpoint generator on the wrong `a6=1` mutation;
- require source LD A, source LD B, identity-null and source tau-NAF to return
  the identical signed point for every scalar;
- require every endpoint output to lie on the endpoint;
- preserve the fixture, executable, source, manifest and output SHA-256s.

The forward-map equality `phi([k]G)=[k]phi(G)`, dual composition and recovery
must be added for every scalar before a *complete-transfer* result. The current
scalar harness does not satisfy that phase and cannot produce a complete-cost
claim.

## Deterministic operation census

Run each arm once per scalar under `OperationTally`. Retain GF(2^163)
additions, multiplications and squarings. Inversion is informational only: its
internal multiplications and squarings are already charged. Counted runs are
not wall-time samples. Exact counts and point coordinates must replay.

Account for the transfer path as

`C_new = C_construction + C_forward + C_destination + C_dual + C_recovery + C_verify`.

Report one-shot cost and amortized cost at N = 10 and N = 1000 only when setup
is genuinely reused. Never compare only `C_destination` while calling it an
end-to-end result. Preserve memory, root-table size and exceptional-input
failures.

## Timing design

Timing is a later phase. Freeze the final executable and fixture, then create
a `bench.record/v1` record and use `tools/isolated_bench.py` on one reserved
CPU with `RAYON_NUM_THREADS=1`. Record hardware, OS, compiler, dependency
lock, affinity, load, PSI, faults, context switches, binary/source hashes and
all exclusions.

Perform one unreported warm-up traversal, then seven measured rounds. Within
each scalar, execute all five arms in the manifest's rotated order, with 64
scalar multiplications per arm/trial and an output dependency protected from
dead-code elimination. Retain every individual trial. Do not mix contended and
uncontended samples. A second host class is confirmation, not a pooled eighth
round.

## Statistics and decision rules

The experimental unit is a matched `(round, scalar)` cell. For each primary
comparison, compute the per-cell log wall-time ratio and operation-count ratio:

- endpoint LD / source LD A;
- endpoint LD / source tau-NAF;
- source LD B / source LD A (A/A noise);
- identity null / source LD A (representation null).

Report every cell, medians, median absolute deviations, and a deterministic
10,000-resample paired bootstrap 95% interval over scalars, with rounds nested
inside each resampled scalar. Derive the analysis stream from the master seed
with domain `k163-endpoint-cost/bootstrap/v1`. Apply Holm correction to the two
endpoint comparisons if making a directional arithmetic claim.

An endpoint arithmetic advantage is admitted only if all correctness checks
pass, no preregistered trial is silently excluded, the endpoint/source upper
familywise 95% bound is below 0.90 against *both* source baselines, and the
effect lies outside the observed A/A and identity-null ranges. A loss is
reported symmetrically when the lower bound exceeds 1.10. Otherwise the result
is inconclusive at the frozen materiality threshold. Operation counts and wall
time are separate outcomes; disagreement must be explained, not averaged.

These thresholds concern known-scalar arithmetic only. They do not assert a
destination DLP reduction, unknown-scalar recovery, a trapdoor or a weak curve.

## Stop and invalidation rules

Stop before scientific execution if checkpoint upload, benchmark-record
admission, fixture hashes, wrong-model rejection, subgroup checks, source-arm
equality, isolation or disk/memory limits fail. Preserve the failure and do
not reroll scalars or schedules. Abort a trial only for a recorded process or
host failure; retain it as failed/censored under the benchmark-record rules.

Changes to arms, scalar panel, repetitions, thresholds, map formulas or
analysis after seeing outcomes require a new versioned protocol and fresh
holdout panel. This v1 panel is then development evidence only.
