# Rational-height relations

This Rust control tests whether a small numerator/denominator factor base
also permits small intermediate domains in a summation tree. It returns
explicit point-coordinate witnesses by enumerating the first m-1 leaves
and reconstructing the last point from the target. Its search costs
M^(m-1) prefixes per complete target; it is not a sub-rho solver.
[pcc:unverified]

```sh
cargo test
cargo clippy --all-targets -- -D warnings
cargo run --release -- audit > height-relations.txt
```

The crate uses the adjacent local curve library and no registry dependencies.
It requires Rust 1.85 or newer.

## Fixed method

The raw factor base consists of primitive fractions u/v modulo p, with
|u|<=H, 1<=v<=H, and 2H²<p. Extended Euclid tests membership and returns
a primitive unit certificate. It uses O(log p) integer divisions per query.
The exact raw cardinality is 4*sum(phi(j),j=1..H)-1. Large vanishing-polynomial
degree therefore does not give a membership-time lower bound.
[pcc:unverified]

Setup enumerates these fractions, lifts them with Tonelli-Shanks, and checks
membership in the selected subgroup. Both point signs are retained; each
abscissa has one relation-matrix column. The deterministic nonresidue search
is counted explicitly. No polylogarithmic worst-case bound is claimed for
that search. The actual admitted column count is recorded; it need not be
half the raw cardinality. [pcc:unverified]

The corpus was fixed before measurement: fields 101, 509, and 1009; leaf
heights 2 and 3; m=3,4,5; and eight nonzero targets floor(i*n/9). Each case
has a one-million-prefix cap. A target enters the finder only as a point.
Every successful last-leaf test is followed by exact signed-point matching
and independent verification of the full group sum. The report retains the
first coordinate witness, all failures, and completeness status.
[pcc:unverified]

For each verified ordered tuple, the profiler evaluates left-deep and
balanced trees. All m-2 nonroot intermediates must satisfy the fixed height
cutoff H or 2H. Finite-only restrictions exclude infinity; projective
restrictions allow it separately. Unique signed rows are ranked modulo the
subgroup order, per target and after pooling the same eight targets.
Ordered tuples, distinct integer rows, and rank are different counters.
[pcc:unverified]

An independent evaluator tabulates known scalars and computes group
convolutions. It verifies the total representation count and every
finite/projective tree-cutoff count. These oracle tables and convolutions
are outside the coordinate-only finder and are recorded separately.
[pcc:unverified]

## Retained outcome

All 144 cases complete. There are 79 no-relation cases and 39992 verified
ordered relations. Every exact count agrees with the independent oracle.
At cutoff H, finite-only per-target rank falls in all 65 nonempty cases
for both tree shapes. This is not by itself a collection-rank statement.
[pcc:unverified]

For the field-1009 curve at H=3, there are nine admitted columns. Pooled
ranks across the eight frozen targets are:

| m | Unrestricted | Left H | Left 2H | Balanced H | Balanced 2H |
| --- | --- | --- | --- | --- | --- |
| 3 | 6 | 0 | 1 | 0 | 1 |
| 4 | 9 | 0 | 2 | 0 | 2 |
| 5 | 9 | 0 | 5 | 0 | 4 |

These finite-only rank counts show the loss for these particular intermediate
domains. They do not prove an asymptotic barrier. The field-509 curve at
H=2 has seven raw fractions and an empty admitted base; that control is
retained. [pcc:unverified]

The report includes Euclidean divisions, modular helper products, group
operations, verification, rank arithmetic, and named storage counts. The
accumulator coefficient slots and exported row records do not include all
allocator or comparison work. Curve-field counts and subgroup-rank products
are separate. This is an exact finite diagnostic, not a wall-time or matched
rho speedup measurement. [pcc:unverified]

## Remaining algorithmic obligation

For fixed signed base size M and uniform subgroup targets, the exact mean
ordered representation count is M^m/n. A collector requiring rank K needs
at least c*K*n/M^m expected attempted targets for success probability c,
even if every representation of each target is output. Rare targets must
therefore remain in the cost balance. [pcc:unverified]

In the full-base conventional pipeline, the design scale m=4, M=p^(1/5),
H=p^(1/10) requires at least p^(2/5-o(1)) targets. A strict polynomial
improvement over rho leaves less than p^(1/10) average work per attempted
target, alongside setup and linear algebra. Curve-lift density, rank, and
an actual bounded-root extraction algorithm still need proof. No short-vector
or small-root solver is implemented here. [pcc:unverified]

[Complete replay](height-relations.txt) · [Manuscript](../prime-field-summation-barrier.pdf)
