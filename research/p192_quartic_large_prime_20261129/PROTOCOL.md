# P-192 quartic partial/large-prime protocol — 29 November 2026

## Question and fixed decision rule

Continue the accepted 9,978-point factor-base experiment on the retained
smooth plane quartic by allowing line sections with two factor-base points and
two rational points outside the base.  Such a section is a double-large-prime
(`PP`) relation.  Build the exact residual-point incidence matrix, eliminate
the large-prime columns, transport every relation through the retained map
`B=f_*`, and independently replay the geometry and P-192 arithmetic.

The primary positive result is a nonzero left-kernel witness of the residual
matrix whose recombined row is supported entirely on the original 9,977
projected P-192 columns and raises their closed-relation rank beyond 428.  A
graph-theoretic cycle is not success unless its signed coefficients cancel
every residual column modulo the P-192 subgroup order and its full row passes
both quartic and elliptic replay.  If the bounded graph has no such witness,
that zero yield is the result; the schedule is not extended after observation.

This is a bounded partial-relation experiment, not a complete Diem factor
base, a P-192 discrete-logarithm solve, or a speedup claim.

## Immutable inputs and retained transfer evidence

The accepted relation input is
`p192_quartic_transfer_scale_20261128/evidence/replay-20261128-v4/relations/result.json`
with SHA-256

```
2d774d5d1e6bfe68122e550daaf23f24d2630d007faaaf52cf520bbf46c74500
```

It contains 9,978 affine quartic points, 9,977 canonical projected P-192
columns, 429 split vertical sections, and 428 independent transported rows.
The back map is
`nist_cover_three_tests_20261116/evidence/elliptic-backmap-v1/result.json`
with SHA-256

```
72f2b79819fdb80adbf6bdd2536bec3f2906a84e629116009a24623fe8bef129
```

The prior accepted construction, transfer and complete fixed-line closure cost
2,139.284 seconds on one CPU, excluding the historical torsion/module/kernel
generation disclosed there.  That evidence already establishes the retained
`B F=[6]` certificate, including the old-shift, infinity, repeated-support and
special Riemann--Roch representations.  This continuation does not present
those completed suites as new work.  Its independent checker does re-evaluate
all accepted factor-base images, the local-chart and infinity cases, and the
four public `[6]` companions before admitting new relations.

The earlier `closed_rank_20261127` graph used a different 652-point/225-column
pool.  The simple bielliptic-cover horizontal and antipodal pilots used a
different quartic and map.  They are controls and prior art, not this run's
data.

## Frozen PP-relation schedule

Let `S` be the accepted 9,978 affine points.  Visit unordered pairs in
increasing index gap and then increasing left index, skipping equal-x pairs.
For each pair, construct its exact nonvertical line, restrict the quartic to
that line in the parameter with roots zero and one, and divide by those two
known factors.  Count the residual quadratic as:

- `split`: two distinct roots in `F_p` giving two distinct rational points;
- `double`: one repeated rational root; or
- `irreducible`: no rational root.

Every accepted split restriction is multiplied back in full, and both
residual points must satisfy the quartic and lie outside `S`.  Stop at exactly
512 accepted split PP relations.  The run is invalid if 4,096 eligible pair
attempts do not supply 512.  No tangent, vertical, completed fixed-base line,
or post-selected pair enters this family.  Hash the ordered attempt stream and
the accepted relation stream.

An irreducible residual degree-two divisor is counted but not inserted as a
single graph vertex: its two geometric points are not rational large primes,
and the degree-two divisor determines its line, so this pair-line family
cannot obtain a second edge by merely relabeling that same residual divisor.

For each accepted line `L`, the producer checks the actual class

```
H_L - H_ref = div(L / L_ref) = 0
```

with the retained Khuri--Makdisi Jacobian arithmetic.  The effective
degree-12 representative consists of the four points of `H_L` and twice a
disjoint accepted vertical section.  Arbitrary residual coordinates are used
directly in the Riemann--Roch constraints; they are not truncated to the old
integer-x input representation.

## Exact graph and transported rows

Each exact residual quartic point outside `S` is a large-prime vertex.  Each
accepted split line is an edge with coefficient `+1` at each of its two
residual vertices.  Its factor-base label is the two seed points minus the
four points of `H_ref`.  Form the residual matrix over

```
r = 6277101735386680763835789423176059013767194773182842284081.
```

Compute its exact rank and left kernel, replay every kernel witness against
the original edge rows, and retain a recombination only when all residual
columns cancel.  Compute the rank of nonzero recombined base rows together
with the 428 accepted rows.  Report vertices, repeated vertices, connected
components, component sizes, graph cyclomatic count, exact residual rank,
nullity, zero recombinations, nonzero full rows, closed rank and rank gain.

Evaluate both residual points through the actual rational map, including its
local series chart when needed.  Every finite image must satisfy P-192 and
the order-`r` subgroup check.  Each complete partial line row (base images,
residual images and the negative reference image) must sum to infinity.
This checks the transported partial relations themselves; only exact residual
elimination permits the residual terms to be removed from a full row.

## Independent checker and controls

The checker shares typed JSON only.  It uses separate GMP polynomial
arithmetic and an independently coded pair schedule to reconstruct every
attempted restriction, root classification, accepted residual point, graph
column and kernel witness.  It uses the separate retained rational-map
evaluator plus OpenSSL's named `prime192v1` group to re-evaluate all old and
new images, subgroup checks, all 512 partial relation sums, every recombined
row, sparse ranks and the four public `[6]` companions.

Frozen controls are:

- a two-edge repeated-endpoint fixture that yields one nonzero full row;
- a coefficient-aware even cycle that cancels and an odd all-positive cycle
  that does not cancel over the odd subgroup order;
- recovery of one accepted vertical section as a full-relation control;
- rejection of a changed line coefficient, residual coordinate, map image,
  edge coefficient, omitted attempt and altered kernel coefficient; and
- explicit confirmation that no control row enters the research matrix.

The producer and checker stop on the first mismatch or non-rejecting mutation.

## Predeclared feasibility ledger

The standard quartic tree in Diem's stage 1 needs a section with three
factor-base points and one large prime.  The completed fixed-base line scan
found zero nonvertical lines through three points of `S`, so this run starts
with PP edges and no rooted FP edge.  The asymptotic quartic base scale is
about `sqrt(p)=7.923e28`, which is `7.940e24` times this 9,978-point base.

Under an explicitly labeled uniform-rational-endpoint model, not a theorem
about this curve, the upper expectation for a repeated residual endpoint
across all 49,770,220 nonvertical pairs is at most
`C(2*49,770,220,2)/p = 7.8924e-43`.  For the 1,024 endpoints in the frozen
512-edge graph it is `8.3442e-53`.  The measured graph remains authoritative;
these values are a cost/yield gate and not a substitute for the run.

## Cost accounting and exploration boundary

Record build, producer and checker command lines, hashes, exit status,
wall/user/system seconds and peak RSS.  Producer stage clocks separate input,
pair/restriction collection, 512 KM checks, map evaluation, graph elimination,
P-192 checks, full-row rank/recovery and controls.  Report attempted pairs,
irreducible and repeated residuals, duplicates, failed work and output bytes.

The complete ledger is

```
C_new = retained 2,139.284 s + new builds + collection + quartic checks
      + transfer + destination checks + graph/rank + recovery
      + independent verification.
```

Nested clocks are not added twice.  Recovery is `not reached`, never zero
cost, unless a verified nonzero full dependency supplies its declared target
coefficient.  One CPU, a 1 GiB virtual-memory cap per worker, 600-second build
limits and 7,200-second producer/checker limits are fixed.

The completed scope is exactly the first 512 split PP relations in the frozen
schedule.  A null result means no recombination in this bounded graph, not
that all large-prime trees, expanded bases, nonlinear sections or quartic
representations fail.

## Sources and evidence standing

The plane-line factor base and stagewise tree follow Claus Diem,
*On the discrete logarithm problem for plane curves*, J. Théorie des Nombres
de Bordeaux 24 (2012), Sections 3.1--3.3,
<https://doi.org/10.5802/jtnb.815>.  The FP/PP graph and coefficient-aware
cycle rules follow Gaudry--Thériault--Thomé,
*A double large prime variation for small genus hyperelliptic index calculus*
(2004), Sections 2--3,
<https://cacr.uwaterloo.ca/techreports/2004/corr2004-29.pdf>.

Repository sources checked before freezing are the accepted scale and
fixed-base protocols/reports; `closed_rank_20261127/PARTIAL_PROTOCOL.md`,
`graph.cpp` and `graph_engine.hpp`; and the bielliptic horizontal/antipodal
protocol and report.  `scripts/research-kb status` found no executable and no
KB MCP tool is exposed, so no KB novelty claim is made.  Results remain
`[pcc:unverified]` and unsigned separate-arithmetic evidence.
