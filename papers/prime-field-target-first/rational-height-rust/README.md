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

## Sequential bounded-root solver

```sh
cargo run --release --bin sequential-split-audit > sequential-split-replay.txt
```

This prototype first splits R as Z+P3, with integer centered x(Z)=z in
[-C,C] and rational-height x(P3)=u/v. Its nine-column cleared S3 lattice
uses weights H²*C^i on z^i*u^j*v^(2-j), with exact determinant
p^8*H^18*C^9. Exact LLL transforms, congruence membership, strict weighted
l1 norms below p, and two nonzero opposite-variable resultants precede
extraction. The highest unit monomial forces H²*C²<p for any ideal-power
certificate in this outer class. A blocked preflight is not a no-relation
statement. [pcc:unverified]

The exact resultant in z has degree at most eight. The Sturm module removes
repeated factors and bisects integer bins using half-integer boundaries,
then checks each surviving integer against the original resultant. It
does not scan [-C,C]. Zero and constant polynomials, half-integer roots,
repeated roots, and incomplete work budgets are explicit. Its node count
is O(d*log(C+1)) for degree d; rational arithmetic and observed bit sizes
are counted separately. This is not a complete machine-cost claim.
[pcc:unverified]

For each z root, the prototype scans the primitive leaf fractions and
checks actual points. It verifies Z=R-P3 before passing Z to the existing
two-leaf norm solver. Every recovered ordered pair is exported, composed
with P3, and verified again as a three-leaf sum. Fraction scans, inner
grids, validation, cache queries, copies, and failures remain charged.
No scalar is supplied to either stage. [pcc:unverified]

The inner module has common weight H^4 and coefficient reduction modulo p
of rank one. If H^8>=p, every two-by-two minor of two strict-norm vectors
is a multiple of p with absolute value strictly below p, so all such
vectors are rationally proportional. Its required finite resultant pair
therefore needs H^8<p. For a fixed signed factor base of size M=2K, this
forces M=O(p^(1/4)). A full-column collector succeeding with probability c
on fresh uniform nonidentity targets needs at least
c*K*(n-1)/M³=c*(n-1)/(2*M²)=Omega(sqrt(p)) attempted targets when n=Theta(p),
even with a free perfect outer solver. This is a scoped prototype barrier;
it assumes neither independent rows nor a linear-algebra lower bound.
[pcc:unverified]

A companion joint-window audit uses twelve S3 shifts in 81 columns with
leaf blocks(2,2,2) and z-degree at most two. It verifies ranks 12 overall,
11 on z² columns, and 12 on positive-z columns, plus an explicit normalized
cancelling-vector witness. The unique z²-free line has both nonzero z and
constant parts. Thus H^6*min(C²,C+1)>=p excludes every strict certificate
in this particular row lattice, before LLL. In the tight toy case,
p=1009,H=2,C=15 gives H^6*(C+1)=1024>1009. Larger joint windows are separate.
[pcc:unverified]

The 288-case corpus was fixed before calls: fields 101,509,1009; H=1,2,3;
the same four centered bands; eight targets floor(i*n/9). Coordinate truth
has 46 nonempty triple cases and 180 nonempty outer-pair cases. The solver
recovers none: 232 cases are norm-class blocked and 56 obtain no strict
polynomial from the returned reduced basis. No inner call occurs in this
corpus. All small-window witnesses verify; the norm bound excludes the
192 H=2,3 windows. There are no LLL or root-budget truncations.
[pcc:unverified]

A separate field-101,H=C=1,target2G regression exercises both stages and
recovers (2G,-G,G) and (-G,2G,G), with intermediate G. It does not replace
a failed corpus target. All 55 updated tests and warnings-denied Clippy
pass. The historical two-leaf report remains byte-for-byte unchanged.
No matched-rho speedup or complete random-target solver is established.
[pcc:unverified]

[Raw frozen output](sequential-split.txt), [build manifest](sequential-build.txt),
[pre-call hashes](sequential-precall.txt), and
[post-call receipt](sequential-postcall.txt) bind the runtime source preserved
in commit 7e418e2576. A later test-only addition supplies the two-stage positive
regression; the original manifest is preserved. The qualifier was copied and
hashed before execution. Hidden bigint, allocator, and comparison work stays
outside the named counters. [pcc:unverified]

## Complete shifted certificates and power modules

```sh
cargo run --release --bin shifted-module-audit > shifted-module-replay.txt
```

The shifted slice has bidegree (3,3), 16 monomials, and four bilinear shifts
of the original cleared S3. Its coefficient lattice is p*Z^16 plus those
four integer rows. Every column has weight H^6. At H=2 the strict unscaled
l1 budgets are 1,7,15 for fields 101,509,1009. This module has four independent
directions modulo p, so the previous rank-one obstruction does not decide it.
[pcc:unverified]

The solver selects a deterministic invertible four-column minor P and checks
P*P^-1=I independently. Every possible strict vector has pivot coordinates
in [-B,B]^4. The code enumerates the full box, prunes pivot tuples whose
l1 norm exceeds B, reconstructs lambda=a*P^-1 modulo p, and retains exactly
the nonzero centered vectors of total norm<=B. Because B<p/2, this is the
complete integer certificate list for the declared lattice. Primitive/sign
normalization preserves membership and zero loci; counters before and after
normalization are separate. This does not depend on an LLL score.
[pcc:unverified]

Rational coefficient rank is computed exactly. Any extraction requires two
nonzero directional resultants after dehomogenizing V1=V2=1, followed by
the charged complete raw fraction grid and actual oriented point checks.
The search permits at most 1000000 pivot tuples and 100000 candidate pairs;
a partial enumeration cannot report a complete negative pair search.
No failed or capped search is promoted to a claim about the full ideal's
dimension. [pcc:unverified]

The fixed catalogs contain every finite H=2 pair-sum abscissa and the original
eight abscissas, sorted by x. There are 12,8,32 cases across the three fields.
All 52 certificate lists are provably empty, including all 29 targets with
nonempty coordinate truth. The empty field-509 base is retained. The run
visits 29958644 full-box tuples and reaches no cap. These deliberately biased
positive controls do not measure uniform relation probability. [pcc:unverified]

Full-box traversal alone has size (2*floor((p-1)/H^6)+1)^4 per target.
For H=p^(beta+o(1)), 0<=beta<1/6, that is p^(4-24beta+o(1)) loop visits;
at beta=1/10 the exponent is 8/5. The exact enumeration is a diagnostic,
not a sub-rho solving algorithm or a lower bound on other short-vector
algorithms. [pcc:unverified]

The separate power-module audit constructs the exact integral component
((p,F)^s)_(2s,2s) for s=1,2,3. A monic F-adic basis is checked to have a
unit triangular coefficient matrix. Every raw ideal-power generator is
reduced integrally against that basis and checked for coordinate divisibility;
every scaled basis row is also checked to equal one raw generator. These
mutual containments certify the invariant factors without a rational
saturation or Hilbert-regularity assumption. All 72 fixed target/stage
certificates verify. [pcc:unverified]

| s | Dimension | Determinant p-valuation | E2 | Necessary for two strict rows |
| --- | --- | --- | --- | --- |
| 1 | 9 | 8 | 1 | H^8<p |
| 2 | 25 | 40 | 1 | H^16<p^3 |
| 3 | 49 | 112 | 1 | H^24<p^5 |

For every stage s, integral monic division gives exponent 0 once and
exponent j with multiplicity 8j, for 1<=j<=s. If E_k is the sum of the k
smallest exponents, k independent strict rows require
H^(4*s*k)<p^(s*k-E_k). These are coefficient-rank bounds. They prove
neither short-vector existence nor algebraic independence, finite roots,
solving degree, relation rank, or a speedup. [pcc:unverified]

A separate field-101,H=1 verifier pads the old norm-52 and norm-89
polynomials by V1*V2. Their affine resultants and charged extraction verify
G+G=2G. The shared homogeneous padding factor is not claimed to define a
finite projective intersection. This is not an exhaustive H=1 search.
All 62 updated tests and warnings-denied Clippy pass. [pcc:unverified]

[Raw output](shifted-module.txt), [build manifest](shifted-module-build.txt),
[pre-call hashes](shifted-module-precall.txt), and
[post-call receipt](shifted-module-postcall.txt) retain the fixed source,
copied immutable qualifier, matrices, inverse and containment witnesses,
all empty lists, and named work/storage counters. BigInt internals,
allocator work, and comparison instructions remain outside a complete
machine-cost ledger. [pcc:unverified]

## Actual stage-two bounded-root solver

The `stage-two-audit` binary uses the 25-column integral component
((p,F)^2)_(4,4), with every column scaled by H^8. It runs exact rational
LLL with at most 2000 passes, independently verifies the unimodular
transform and reducedness, and checks each accepted row by integral
module reduction and the strict bound H^8*l1<p^2. The LLL implementation
admits up to 32 rows; the unchanged column and pass safety bounds remain
64 and 100000. The audit's 2000-pass budget is smaller. [pcc:unverified]

For each candidate pair, a nonzero modular Sylvester determinant at an
evaluation point witnesses a nonzero integer resultant polynomial. Generic
eliminated degrees determine the matrix dimensions even when the leading
coefficient vanishes at the evaluation point. The fixed probes use auxiliary
primes 97,103,107 (excluding the curve prime) and points 0..32. Both
opposite projections must be witnessed before extraction. A zero modular
probe is inconclusive; it is never an absence or dimension certificate.
At most 64 pairs are tested. [pcc:unverified]

After a witnessed finite pair, the solver visits the full primitive fraction
grid, checks every accepted polynomial exactly, checks S3 modulo p, and
verifies actual oriented subgroup point sums. The evaluator independently
enumerates coordinate truth and requires equality of the complete ordered
pair sets whenever a finite pair was witnessed. Setup, target construction,
truth evaluation, witness replay, integer operations, LLL work, copies and
storage are retained separately. BigInt internals and allocator/comparison
work remain outside a complete machine-cost ledger. [pcc:unverified]

The fixed corpus contains fields 101,509,1009, heights 1,2, and the eight
targets floor(i*n/9) in each cell: 48 cases, including empty bases and
failed or partial searches. The solver receives point coordinates. A separate
positive verifier squares two historical certificate polynomials, verifies
their membership in (p,F)^2 and strict norms, then recovers G+G=2G.
That control is outside the 48 cases and does not replace any failure.
The corpus is currently running from a copied executable; final outcomes
will be reported only after its terminal receipt. [pcc:unverified]

```sh
cargo run --release --bin stage-two-audit
```

The returned reduced-basis rows are not a complete short-vector list.
`NoCertifiedPolynomial` and `NoFinitePairWitnessFound` describe this bounded
search. `ExhaustedBoundedGrid` requires a finite pair and complete grid
extraction. A pair search can stop at its first finite witness without
enumerating every pair; this is distinct from hitting the cap without a
witness. [pcc:unverified]

[Build manifest](stage-two-build.txt) and [pre-call hashes](stage-two-precall.txt)
pin the current frozen execution. Raw output and the successful post-call
receipt will be added after completion; the growing report is not committed.
