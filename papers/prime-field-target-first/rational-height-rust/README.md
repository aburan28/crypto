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

The crate uses the adjacent local curve library and the pinned integer/rational
arithmetic dependencies in Cargo.lock. It requires Rust 1.85 or newer.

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

For n=Theta(p) in the full-base conventional pipeline, the design scale m=4, M=p^(1/5),
H=p^(1/10) requires at least p^(2/5-o(1)) targets. A strict polynomial
improvement over rho leaves less than p^(1/10) average work per attempted
target, alongside setup and linear algebra. Curve-lift density, rank, and
an actual four-point bounded-root extraction algorithm still need proof.
The two-leaf control below does not establish that solver. [pcc:unverified]

[Complete replay](height-relations.txt) · [Manuscript](../prime-field-summation-barrier.pdf)

## Exact norm-lattice prototype

```sh
cargo run --release --bin norm-lattice-audit > norm-lattice.txt
```

This prototype uses the unshifted s=1 cleared S3 module with nine monomials
of degree (2,2). Exact rational Gram-Schmidt and LLL produce an integer basis.
Independent verification checks U*B=B' and det(U)=+1 or -1, then tests each
candidate's strict scaled integer l1 norm against p. A completed reduction
and a sound short-polynomial certificate are separate properties. Input and
reduced bases, integer transformations, certified coefficients, and tested
resultants are retained in the output. [pcc:unverified]

Extraction requires a pair with nonzero exact resultants in both affine
variables after dehomogenization. This certifies a finite common-zero set,
which can be empty. No qualifying pair is an extraction failure; it does not
prove the whole polynomial ideal positive-dimensional. The subsequent bounded
primitive-fraction grid is enumerated explicitly and charged. Surviving tuples
are checked against the original modular equation and oriented subgroup sum.
[pcc:unverified]

The fixed corpus uses fields 101,509,1009, heights 1,2,3, and the same eight
targets: 72 cases. All reductions complete within 10000 passes. Seven cases
have actual relations; one is recovered, with its coordinate witness.
Thirteen cases obtain a finite-pair certificate, including twelve with no
bounded relation. All six missed nonempty cases are retained. A separate
positive unit control recovers G+G=2G on the field-101 curve. All 26 crate
tests and warnings-denied Clippy pass. [pcc:unverified]

The manuscript proves a broader obstruction than this finite slice tests.
For a nonzero g in (p,F)^s, if the largest monomial box weight of F modulo p
is at least p, neither stated global coefficient-norm certificate can hold.
For fully cleared Semaev equations, the two extreme coefficients and tuple
counting imply p^(1/2-o(1)) target work for fixed m>=3 and n=Theta(p), even with target-adaptive
origin-centered numerator/denominator bounds. The m=4 height p^(1/10) design
point is therefore outside this certificate family. The lifting extension
also covers affine split trees when every auxiliary has weight at least p.
Smaller auxiliary domains, added finite constraints, other certificates, and
adaptive box centers require separate analysis.
[pcc:unverified]

The prototype caps raw fractions at 64 and height at 6. LLL counters cover
named reduction operations; independent verification has separate call counts.
Peak integer bits mean observed stored values, excluding hidden bigint-library
temporaries. Exports and allocator/instruction work are not a closed machine-cost
ledger. No asymptotic or matched-rho speedup is inferred. [pcc:unverified]

[Full norm-lattice output](norm-lattice.txt)

## Affine split-tree elimination

```sh
cargo run --release --bin split-tree-audit > split-tree.txt
```

This exact field control uses m=3 and the two coupled S3 equations. The
declared shifts have leaf block degree (4,4,4) and intermediate degree at most
three: 90 rows from the first equation and 150 from the second, with 500
columns. All 24 fixed curve/target cases have total rank 240, intermediate
projection rank 239, and one leaf-only elimination direction. The exported
row combination is independently reconstructed and compared with an exact
quadratic resultant. These are matrix diagnostics, not a root-solving cost.
[pcc:unverified]

Point-law checks verify 1529 finite-leaf triples, including 192 cases whose
intermediate is infinity and whose leaf image belongs to the projective
closure. Seven infinite-leaf cases are excluded from affine evaluation and
counted. The actual affine-root solver branch is distinct from these closure
checks. All 30 updated crate tests and warnings-denied Clippy pass.
[pcc:unverified]

The manuscript proves the all-stage lifting criterion using local order at
a prime that contracts to the reduced irreducible Semaev leaf equation.
Hasse derivatives account for every surviving intermediate monomial. No
complete-intersection or heuristic regularity assumption is made about the
input equations. For the strict global norm certificate, auxiliary weights
must be at least p; the proof does not automatically cover (p-1)/2, bit/carry
encodings, extra field equations, or finite-domain selectors that remove the
dominant prime. Setup, failed searches, and extraction remain charged in the
inherited relation-count bound. [pcc:unverified]

Matrix counters distinguish arithmetic, row operations, and stored arrays.
Copied row elements count cumulative copying rather than peak memory;
allocator, comparison, and instruction shadows remain unmeasured. The valid
geometric component is positive-dimensional before bounded leaf restrictions.
No speedup or zero-dimensional solve is inferred. [pcc:unverified]

[Full split-tree output](split-tree.txt)
