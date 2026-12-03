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

## Centered intermediate domains

```sh
cargo run --release --bin centered-domain-audit > centered-domains-replay.txt
```

The generic profiler accepts rational-height or centered-coordinate domains.
Leaf membership always uses the factor base's original rational height.
Centered tests use min(x,p-x)<=C. Finite-only and projective policies treat
infinity separately. This profiles the existing M^(m-1)-prefix finder;
it does not prune or speed up its search. The legacy wrapper still produces
the retained height report byte for byte. [pcc:unverified]

The fixed corpus reuses the three curves, H=2,3, m=3,4,5, and eight targets.
Four radii are floor((ceil(p^gamma)-1)/2), for gamma=1/2,2/3,4/5,1.
Integer powers determine the rounding. The report prints actual field width
and admitted group abscissa-class count. The largest radius admits every
finite group point; projective infinity is still a separate policy.
[pcc:unverified]

An evaluator-only cyclic-group module computes distributions over every
target using convolution, masking each nonroot node. An independent traversal
of every ordered tuple verifies the all-nonzero-root mass and builds its
signed row set. A row determines its root uniquely. The sum U of row ranks
over every nonzero root gives the necessary expected target budget
K*(n-1)/(2*U) for a full-column collector succeeding with probability 1/2.
This improves the separately reported distinct-row budget. A globally
deficient span makes that full-column policy impossible. These are necessary
conditions; full global rank alone does not guarantee cheap collection.
[pcc:unverified]

The random-mask comparator is exact: select b of the N=(n-1)/2 group
abscissa classes uniformly, sharing this mask across every internal node.
A tuple using d distinct nonzero classes survives with probability (b)_d/(N)_d.
The histograms preserve repeated classes, opposite points, and projective
identity branches. They exclude identity roots. This comparator applies
to ordered mass, not deduplicated rows or rank. Known scalars stay outside
the coordinate-only finder. [pcc:unverified]

All 144 target cases and 288 all-root policy summaries complete. The unrestricted
target cases have 39992 ordered relations. Of 180 smaller-domain, positive-base
comparisons, 118 exceed the exact random-mask expectation and 62 fall below.
Thirty-one positive-base policy summaries have deficient global rank. The
rank-sum budget strictly improves the distinct-row budget in 98 cases.
The empty field-509,H=2 base is retained. [pcc:unverified]

At field 1009, H=3, the signed base has 18 points in 9 columns. The smallest band,
C=15, admits 21 of 534 nonidentity group classes. Finite-policy counts across
all nonzero roots are:

| m | Tree | Ordered mass | Distinct rows | U | Global rank |
| --- | --- | --- | --- | --- | --- |
| 3 | Left-deep | 492 | 208 | 208 | 9 |
| 4 | Left-deep | 908 | 274 | 274 | 9 |
| 4 | Balanced | 712 | 96 | 94 | 6 |
| 5 | Left-deep | 1980 | 360 | 360 | 9 |
| 5 | Balanced | 1376 | 198 | 194 | 6 |

The three-leaf balanced counts agree. For m=5, allowing infinity in the
balanced tree gives ordered mass 12368, 320 rows, U=300, and global rank 9.
For m=3, infinity-only tuples have mass M² but only rank 1 at each target in
the base; a full-column collector using only that branch needs at least
(n-1)/4 expected targets at success probability 1/2. Tuple multiplicity can
therefore conceal a collection bottleneck. [pcc:unverified]

The manuscript's separate common-height left-chain proof excludes strict
ideal-power norm certificates whenever H^(2D)*C^(D-2)>=p^D, D=m*2^(m-1),
and 1<=C<=p. At C=(p-1)/2 it forces H^D=O_m(p), retaining first-relation
exponents 1/2,3/4,7/8 for m=3,4,5. This refinement depends on every generator
having positive leaf degree; balanced trees and genuinely smaller-domain
solvers need their own arguments. [pcc:unverified]

The evaluator has caps of 3000000 tuples and 1000000 unique row records per
base/arity/shape. Tuple exhaustion is visibly incomplete; row-storage
exhaustion errors. Reports name DP, tuple, coordinate, rank, and retained
row-copy work. Allocator/comparison instructions and hidden library work
are not a complete machine-cost ledger. All 43 updated crate tests and
warnings-denied all-target Clippy pass. No asymptotic or matched-rho speedup
is claimed. [pcc:unverified]

[First frozen output](centered-domains.txt) uses source commit 33a1c89b7b;
[its pre-call hashes](centered-domain-precall.txt) and
[post-call receipt](centered-domain-postcall-v1.txt) are retained.
[Rank-aware output](centered-domains-v2.txt) adds per-root rank sums; every
previous data line is unchanged. Its
[build](centered-domain-build-v2.txt), [pre-call](centered-domain-precall-v2.txt),
and [post-call](centered-domain-postcall-v2.txt) manifests are separate.
Both qualifiers were copied and hashed before calls. Absolute executable
paths identify this workspace's immutable copies; the source hashes permit
replay from the corresponding repository revision. [pcc:unverified]
