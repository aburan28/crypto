# Interval hint decoder

This dependency-free Rust crate implements the two-dimensional shared-lattice
decoder on toy prime-field elliptic curves. It performs exact integer Gauss
reduction, separates the two hint lists before rounding, and divides the
residual coordinates between the two sides of a group match.

Run the finite controls with Rust 1.85 or newer.

```sh
cargo test
cargo run --release -- self-check
cargo run --release -- audit
cargo run --release -- solve 42 35
cargo run --release -- tag-audit
cargo run --release -- tag-solve 42 35
cargo run --release -- cost-controls
cargo run --release -- height-audit
cargo run --release -- height-cost-controls
cargo run --release -- coverage-audit
cargo run --release -- coverage-length-audit
```

The command-line fixture is the curve `y² = x³ + 6x + 9` over F_101, with
generator `(0,3)` of order 83. `solve` receives the target coordinates.
The example target `(42,35)` has scalar 37. The library accepts validated
curves whose field modulus and prime subgroup
order fit in 32 bits. Its arithmetic uses `u128` intermediates.

The fixed test guard reads `x([34]P)` and reports a cyclic interval of length
17 starting eight positions before that value modulo 83. It receives the point
and public parameters. The exhaustive audit alone knows the scalar and scores
each hint. The fixed guard yields 82 positive results and 17 true hints among
the 83 control points.

`audit` visits every scalar for each of 42 public coordinate-guard settings
on three curves over F_101, F_509, and F_1009.
The two families use either `x([m]P)` or the integer difference
`x([m]P) - x(P)` as their center, reduced modulo the subgroup order.
The catalog includes multipliers that grow with the group order.
It prints the true count and the uniform reference `accepted × length / order`
as an exact rational number. These finite counts provide a search control.
A general-curve yield guarantee remains open.

The decoder stops at explicit query, round, and list-size budgets. Success
requires checking the recovered scalar against the target. Failure retains
the work counters. Every rejected probe and failed round contributes to the
totals. The counters record logical scalar-multiplication calls, additions,
lattice iterations, list entries, lookups, and verifications. The public
decode boundary also records actual calls to the modular multiplication
helper on its executing thread. Cold CLI totals include curve validation
and guard setup. Other field operations and elapsed time are separate metrics.
Small subgroups that can have rank-two rational torsion use exact subgroup
enumeration during point validation. Matching uses a sorted vector with
deduplication and binary search. The peak distinct-point and vector-capacity
counters are separate. The side-size budget bounds generated entries and
the requested vector reservation. [pcc:unverified]

The implementation uses two hint blocks. The manuscript's higher-dimensional
decoder remains a mathematical reduction. A proof of a sub-rho algorithm
still requires a sufficiently cheap guard with the stated yield and interval
concentration. This crate establishes finite correctness for the implemented
decoder and guard.

The sampler uses seeded SplitMix64 and rejection sampling for reproducible
finite controls. The finite results do not establish an asymptotic sampling
or performance guarantee. Retained output is in self-check.txt and
guard-audit.txt.

## Native slope tags

The tag evaluator lifts an addition chain with a central slope sum. For
points P and Q the central coordinates add with the finite chord or tangent
slope. Identity and inverse branches contribute zero. Powering a validated
point by the subgroup order n yields `(O, n κ(P))`, so one prepared inverse
of n modulo p recovers the tag. A subgroup order divisible by p is rejected.
The evaluator reuses each slope for its point addition. [pcc:unverified]

Evaluation takes O(log n) group additions. With the existing Fermat field
inversions its modular multiplication bound is O(log n log p). Setup,
evaluations, slopes, and inversions have separate logical counters. The
dense polynomial definition appears in independent unit-test references.
All 1,631 points on the three original control curves agree with that
reference, and all 6,889 cocycle pairs on the order-83 curve are checked.
[pcc:unverified]

## Anchored determinant controls

The new guard fixes the public anchor T=G and forms the field determinant

    D(P) = (κ([m]P)-κ([m]T)) (x(P)-x(T))
         - (κ(P)-κ(T)) (x([m]P)-x([m]T)).

It accepts a centered field band of width ceil(p^(2/3)) and reports a scalar
interval of length ceil(n^(5/6)) around the anchor's known scalar 1.
The three public multipliers are 2, floor(n/3), and floor(n/2).
Inputs at infinity and those with
`m(x(P)-x(T))-(x([m]P)-x([m]T)) = 0` are counted and rejected.
Tag-evaluation errors terminate a solver run and are rejected by the audit.
Setup and per-query work are retained separately. [pcc:unverified]

`tag-audit.txt` contains every scalar on the four control curves over
F_101, F_509, F_1009, and F_5003. For p=5003 and m=1670 the guard accepts
313 points, with 91 true interval hints. The uniform reference count is
379356/5011. All twelve catalog entries have zero tag errors. These finite
counts leave the required asymptotic density gain open. [pcc:unverified]

`tag-solve.txt` retains the coordinate-only example recovering scalar 37
from `(42,35)`. Unit tests also exercise every target on the order-83 curve
with the determinant guard, while the earlier coordinate-guard controls
are retained. [pcc:unverified]

## Cold arithmetic controls

The constructor now uses deterministic 32-bit Miller-Rabin with bases 2, 7,
and 61. This removes the earlier trial-division setup. Coordinate input is
validated once at the decoder boundary. Multiplication counters increment
at every call of the shared field_mul helper, including parameter validation,
rejected queries, failed rounds, table generation, and final verification.
They are monotonic and local to the executing thread. [pcc:unverified]

The fresh control fields are 2003, 4001, 8009, and 16001. At a=2, qualification
selects the first b in 1..64 with prime, ordinary, non-anomalous group order.
It records candidate count, square-table size, and cardinality evaluations.
Input construction takes O(p) storage and O(p) work per tested coefficient.
Each cold solve then receives fixed public curve parameters and a target
point, with a fresh constructor call included in its count. [pcc:unverified]

Eight fixed nonzero targets per curve are compared at all three earlier
public probe multipliers. The 32 reference runs supply repeated cold counts
beside the three guard variants for each target. The reference uses
three-partition Floyd rho with
the same curve arithmetic. Its counters retain every walk restart and its
collision inversions modulo n. Both programs verify the returned scalar.
All 96 comparisons completed successfully, and the interval decoder used
more helper multiplications in every comparison. The report includes all
query, walk, list, capacity, and arithmetic counts. This is a finite
arithmetic control, with hardware timing and asymptotic performance still
unmeasured. [pcc:unverified]

The historical tag-solve trace covers the entire order-83 group in its table.
It supplies a recovery check. The fresh report separately exposes actual
table coverage and allocated vector capacity. The field-count and storage
interpretations above apply to the current instrument. [pcc:unverified]

[Complete cold-control output](cost-controls.txt)

## Written graph bound

The manuscript now proves a rational slope-tag graph bound on scalar
intervals. For the determinant guard, a band of B field values and multiplier
r has at most B(1+sqrt((40r²+20)L)) accepted points in a scalar interval of
length L, provided 10r²+4<n-1. Duplication has the sharper bound
B(1+sqrt(40L)). When Br is subpolynomial in p and n is proportional to p,
even one positive guard result from fresh uniform subgroup draws costs
n^(1/2-o(1)) expected draws. The audited wide bands and linearly growing
multipliers remain outside this exclusion. Formalization remains listed
in the proof map. [pcc:unverified]

[Manuscript](../prime-field-summation-barrier.pdf)

## Rational probe height

The earlier integer probes floor(n/2) and floor(n/3) satisfy the small
modular relations `2m = -1 mod n` and `3m = -(n mod 3) mod n`.
Their shortest relation squared norms are at most 5 and 13.
The instrument now records the exact shortest relation `(d,k)` with
`k = m*d mod n`, using Gauss reduction of a determinant-n lattice.
The reduction uses public parameters and is reported as preparation work.
[pcc:unverified]

Changing variables by P=[d]U makes the two probes [d]U and [k]U.
The manuscript proves a graph-degree bound of 12(d²+k²), with at most
2(d²+k²) extra degenerate points. Thus thin-band sampling exclusion also
applies when B*sqrt(d²+k²) is subpolynomial, including these earlier
large integer representatives. The new tag coefficient differs from the
native coefficient and is treated separately in the proof. [pcc:unverified]

The certified catalog uses M=floor(sqrt(n)) and probes M, M+1, and 2M-1.
Their squared rational heights are at least n/5. The first has height
exactly M²+1. Selection uses the public group order. This gives a precise
set of probes outside the preceding degree condition. [pcc:unverified]

`height-audit.txt` retains both catalogs on the four original tag controls.
`height-cost-controls.txt` reuses the frozen holdout curves and target corpus
with the three certified-height probes. All 96 comparisons complete and
require more field-helper multiplications for the determinant decoder than
the same rho reference. The legacy cost report reproduces byte-for-byte.
Wide-band density amplification remains open. [pcc:unverified]

[Probe-height audit](height-audit.txt) · [Certified-height cost controls](height-cost-controls.txt)

## Actual residual coverage

`coverage-audit` checks the scalar sumsets searched by the implemented
decoder. A compatible pair can recover the target even when both reported
intervals are false. Consequently, true-hint frequency alone is not a
necessary recovery probability. The evaluator computes the exact compatible
pair count, row and column degree moments, and a neutral control accepting
every scalar while reporting the identical interval. Known scalars stay
inside this exhaustive evaluator. [pcc:unverified]

The corpus fixes three original control curves, all six public guard probes,
eight targets floor(i*n/9), and a public lattice multiplier floor(sqrt(n)).
At the original length ceil(n^(5/6)), all 144 cases have a residual sumset
equal to the whole subgroup. Accepted and unconditional intervals both
recover with probability one per pair. This is finite table saturation.
It does not demonstrate useful interval bias. [pcc:unverified]

After retaining that result, a recorded amendment fixes shorter lengths
ceil(n^(2/3)) and ceil(sqrt(n)), preserving all other parameters.
`coverage-length-audit` retains all 288 cases. None has full residual
coverage; accepted-pair probability is above the neutral probability in
127 cases and below it in 161. These are descriptive finite counts, with
no solver-cost or asymptotic advantage inferred. Fractions, support counts,
and named evaluator counters are retained exactly. The evaluator deliberately caps
the subgroup order at 4096 and costs O(n²) comparisons per case.
[pcc:unverified]

The manuscript proves that recovery requires accepted scalars inside larger
cyclic intervals around the reported interval start. One common expanded
support works for every basis satisfying the decoder's balance certificate.
Thus the fixed-guard, fresh-uniform-shift query bound includes false hints,
adaptive balanced bases, failed rounds, and budget exhaustion. For thin
determinant bands with B*sqrt(mu)=n^(o(1)) and interval length n^(5/6),
constant-success recovery needs n^(7/12-o(1)) expected queries. The native
wide-band/high-height parameters do not satisfy that hypothesis. The code's
reproducible PRNG runs are finite controls; the probability theorem assumes
independent uniform shifts. [pcc:unverified]

[Original coverage](coverage-audit.txt) · [Shorter interval controls](coverage-length-audit.txt)
