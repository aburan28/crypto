# P-192 quartic stagewise tangent/large-prime protocol — 30 November 2026

## Question and frozen decision rule

Change the residual universe again.  Do not extend either the completed
fixed-base secant schedule or the completed five-anchor conic schedule.
Instead, take the 1,536 distinct quartic points promoted by the accepted conic
run as a frozen second-stage source base.  At each source point, restrict the
quartic to its exact tangent line.  The source point occurs with multiplicity
at least two, so the remaining intersection has degree two.  Classify that
quadratic, promote its rational residual points, verify the complete tangent
divisor in the quartic Jacobian, transport it through the retained back map,
and eliminate the residual columns with their actual signed coefficients.

The primary bounded positive gate is all of:

1. process all 1,536 frozen source points without schedule omission;
2. admit at least 512 distinct split tangent relations;
3. pass every complete factor-product, actual Khuri--Makdisi zero, subgroup,
   transported P-192 zero-sum and separate-checker replay;
4. obtain positive rank gain over the accepted combined rank 940; and
5. use at most two promoted projected columns per unit of tangent rank gain,
   strictly below the conic predecessor's `1536/512 = 3`.

Report tangent rank, combined rank, left nullity, residual-matrix rank and
nullity, exact quartic-point and projected-image collisions, one-large-prime
rows, fully closed rows, and columns per rank gain.  A coefficient-aware
residual dependency is a full relation only if every residual column cancels
modulo the P-192 subgroup order and the recombined quartic and elliptic rows
replay.  A zero dependency count is retained as the result for this bounded
stage; it does not establish that other stagewise trees fail.

This is a deterministic relation-collection experiment.  It is not a complete
P-192 discrete-logarithm solve or an asymptotic speed claim.

## Requirement-to-evidence contract

| Requirement | Frozen evidence gate |
|---|---|
| changed residual universe | tangents at conic-promoted points; no old-base secant or additional five-anchor conic candidates |
| costed base expansion | every source, rejected residual, promoted point, collision and verification call counted |
| actual quartic relations | complete multiplicity-aware line factorization and actual KM zero for every admitted row |
| transport to P-192 | evaluate both residual points with `B`, check subgroup membership and the complete tangent row |
| large-prime elimination | signed sparse residual matrix, exact rank/nullity and replayed recombinations |
| independence and yield | stage and combined rank, nullity, private/singleton columns, closures and promotion/rank ratios |
| exceptional representations | retained infinity/local/composition cases replayed; new local/infinity hits reported |
| reproducibility | immutable inputs/source/binary manifests, exact commands, deterministic rerun and byte gate |
| complete cost | builds, all 1,536 sources, KM, transfer, rank, controls, checker, failures, bytes and RSS |

## Immutable inputs and retained correspondence

The quartic model is
`research/nist_cover_three_tests_20261116/evidence/p192-d7-kernel3-plane-quartic.json`,
SHA-256

```
38df7f8a2635de0d241fce94e3a9ba3060d04373cee48c8d4fd73e96229ea540
```

The accepted 9,978-point base and 428 retained rows are in
`research/p192_quartic_transfer_scale_20261128/evidence/replay-20261128-v4/relations/result.json`,
SHA-256

```
2d774d5d1e6bfe68122e550daaf23f24d2630d007faaaf52cf520bbf46c74500
```

The back map is
`research/nist_cover_three_tests_20261116/evidence/elliptic-backmap-v1/result.json`,
SHA-256

```
72f2b79819fdb80adbf6bdd2536bec3f2906a84e629116009a24623fe8bef129
```

The accepted conic result is
`research/p192_quartic_conic_expansion_20261129/evidence/replay-20261129-v2/result.json`,
SHA-256

```
d715ce902e5bba18487610da294f1b98a5e07554e2bfd85ea43ae123c8b4f1bb
```

It contains 512 independent conic rows, combined rank 940, and exactly 1,536
distinct residual quartic points and projected columns.  Flatten the residual
points in relation order and then residual-slot order.  That ordered list is
the complete tangent schedule; no point is added, removed or reordered after
observing a tangent.

The typed maps remain

```
F = phi o pi^* : E[r] -> J(C)(F_p)
B = pi_* o phi^vee : J(C)(F_p) -> E(F_p)
B F = [6] on E[r].
```

Here

```
p = 6277101735386680763835789423207666416083908700390324961279
r = 6277101735386680763835789423176059013767194773182842284081.
```

The retained composition suite covers source/destination infinity, local-map
charts, old-shift, repeated support, the special Riemann--Roch dimension-two
representation and the triple-pole representation.  The new checker replays
the retained local and infinity points plus four public `B F = [6]`
companions.  It does not relabel those predecessor checks as new evidence.

## Deterministic tangent schedule

For source point `P=(x0,y0)`, compute the affine partial derivatives `Fx,Fy`
of the frozen quartic.  Smoothness requires `(Fx,Fy) != (0,0)`.  Use

```
Fx(P) (x-x0) + Fy(P) (y-y0) = 0.
```

For `Fy != 0`, parameterize by `x=t`; otherwise use the vertical tangent and
parameterize by `y=t`.  Restrict the degree-four plane equation to the line.
Reject and count a degree below four (an intersection at infinity) rather than
changing charts after observation.  Divide exactly by `(t-t0)^2`.  If the
anchor multiplicity exceeds two, retain the exact higher multiplicity and
classify the remaining quotient by its actual degree.

The ordinary degree-two residual is classified as:

- `split`: two distinct roots in `F_p`;
- `double`: one repeated rational root; or
- `irreducible`: no rational roots.

Flex/hyperflex and infinity cases receive their own counters and complete
factor products.  Admit a research row only when all remaining roots are
rational, the complete degree-four product is exact, every support point lies
on the line and quartic with the recorded multiplicity, and the line has not
already produced an identical divisor row.  A residual point in the old base
or conic-promoted source base is merged.  New points and their P-192 images are
also merged exactly, and images are canonicalized only up to elliptic
negation with the corresponding row sign retained.

Process all 1,536 sources.  No early stopping, seed tuning, alternative point
order or result-dependent cap is allowed.  Hash the ordered classification
stream and admitted relation stream.

## Quartic, destination and residual checks

For tangent line `L_P` with complete intersection divisor `D_P`, verify

```
D_P - H_ref = div(L_P / L_ref) = 0.
```

The actual Khuri--Makdisi check uses a degree-12 effective representative by
adding twice the first accepted vertical fibre disjoint from the support and
compares it with `3 H_ref`.  Multiplicities enter through local jets, not by
duplicating an affine value row.

Evaluate every residual point through the executable retained rational map.
Finite images must lie on named curve `prime192v1` and in its order-`r`
subgroup.  The complete transported row must satisfy

```
B(D_P) - B(H_ref) = O.
```

Build two matrices over `r`:

1. the complete tangent rows over the old, conic-promoted and new projected
   columns; and
2. the residual-only matrix over columns not present before this stage.

Replay every left-kernel witness.  Recombine the full tangent rows only after
the residual witness cancels.  Then replay the resulting quartic divisor and
P-192 sum and measure its rank against the 428 retained plus 512 conic rows.
Count a row as one-large-prime when exactly one new residual projected column
survives after canonical merging.  Count it as closed only when none survives.

## Separate checker and controls

The checker consumes typed JSON only.  It separately implements derivative
evaluation, tangent normalization, both affine parameterizations, exact
division/multiplicity classification, rational-root extraction, factor
reconstruction, point incidence, signed residual elimination and dependency
replay.  It uses the retained separate map evaluator and OpenSSL named-curve
operations for destination checks.  It binds the producer's actual KM result
count; it is not described as a second KM implementation.

Frozen controls are:

- a small-field ordinary split tangent with double anchor and two residuals;
- a flex/higher-multiplicity tangent fixture;
- coefficient-aware duplicate, cancelling-even and noncancelling-odd residual
  fixtures;
- one retained vertical row, one accepted conic row, the retained local and
  infinity images, and four public composition companions;
- rejection after changing a source coordinate, derivative/tangent
  coefficient, anchor multiplicity, residual root, projected image, row
  coefficient, source ordinal or dependency coefficient; and
- confirmation that fixture rows never enter the research matrices.

Both workers stop on the first mismatch or non-rejecting mutation.

## Cost, execution and stopping boundary

The replay-qualified accepted path through the conic stage is
`2,628.583335713` one-CPU wall seconds.  Charge it once, then report separately

```
C_new = predecessor path
      + strict producer/checker builds
      + all 1,536 tangent restrictions and rejected cases
      + actual KM checks
      + map/subgroup/destination checks
      + residual and combined elimination/recovery
      + controls and separate replay.
```

Nested stage clocks are not added twice.  Record exact commands, source/input
and binary hashes, exits, wall/user/system seconds, peak RSS, output bytes and
every failed invocation.  Recovery is `not reached`, never zero cost, unless a
replayed dependency contains a separately declared target coefficient.

The interactive runtime has neither AWS credentials nor the AWS CLI, so it
does not execute the experiment locally.  The fixed
`p192-tangent-relations.yml` workflow obtains short-lived GitHub OIDC
credentials, passes the same official checkpoint, checks live budget and pool
headroom, and launches one zero-retry EKS Spot command.  Static native workers
retain a 1 GiB virtual-memory cap and 7,200-second per-process limits.  The
standard pool requires a two-CPU Kubernetes request; the resource wrapper pins
each scientific worker to exactly one allowed CPU.  The Job has a separate
6,600-second aggregate deadline.  CPU and wall values are functional cost
observations only, not an isolated performance benchmark or rho comparison.

The worker uploads both positive and bounded-negative scientific outcomes to
the fixed private results prefix.  After hash and byte-identical producer
replay checks, the separate checker runs again on the GitHub runner against
the downloaded result.  Build, producer, checker, replay, off-worker checker,
publication, checkpoint, admission and transport receipts are retained.  The
maximum charged attempt is USD 3.00 and launch retries remain zero.

`CAPACITY.md` charges the accepted predecessor's slowest per-relation KM and
per-residual map observations to the exact tangent workload ceilings, with a
separate three-times KM stress multiplier and 600-second planning reserve.  It
supports retaining the frozen limits; it is not new scientific evidence and
does not substitute projected costs for the actual run ledger.

The run ends after all 1,536 sources and a deterministic producer replay.  A
positive efficiency gate is scoped to this finite stage.  A null closure is
scoped to these tangent residuals and does not cover other base expansions,
nonlinear sections, map fibres, extension places or large-prime trees.

The positive gate is evaluated only after the producer result, separate
checker, deterministic replay, immutable-byte check and result manifest have
all completed.  A scientifically valid run below the relation, rank or
column-efficiency threshold therefore retains the same complete evidence tree
and an `acceptance.json` with `accepted=false`; the wrapper then exits nonzero.
Arithmetic, factorization, subgroup, KM or replay mismatches still fail at the
point of detection and retain their partial run tree.

## Sources checked before the freeze

- Claus Diem, *Index Calculus in Class Groups of Plane Curves of Small
  Degree*, ePrint 2005/119, especially the FP-then-PP staged tree and its
  coefficient-aware elimination.
- Daniel J. Bernstein, Tanja Lange and Peter Schwabe, *Time-Memory Trade-offs
  for Index Calculus in Genus 3*, ePrint 2014/346, Sections 1--3.
- Pierrick Gaudry, Nicolas Thériault and Emmanuel Thomé, *A double large
  prime variation for small genus hyperelliptic index calculus*, ePrint
  2004/153, Sections 2--3.
- `research/p192_quartic_{large_prime,base_expansion,conic_expansion}_20261129/`
  for the exact predecessor schedules, failures, ranks and costs.

The repository KB wrapper was attempted first and returned
`research-kb: no executable found`; no research-KB MCP tool, lead-atlas helper,
Conductor binary or executor skill is exposed here.  This fallback review does
not support a novelty claim.  Results remain `[pcc:unverified]`.
