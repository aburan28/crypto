# Frozen protocol: five additional prime-field ECDLP discriminators

**Study ID:** `crypto-prime-field-new-leads-execution-20261210`  
**Protocol version:** v1  
**Tracking:** PR #7617  
**Seed policy:** `isogeny-labs/experiment-seeds/v1`  
**Status before execution:** source and protocol development; no result rows exist.

## 1. Questions and acceptance criteria

The study has five separate questions. A positive result in one does not discharge another.

1. **Split graph:** does exact shared-branch triangular extraction recover every original secant root and reduce complete same-base relation cost against dense and nongraph controls?
2. **GAG:** do chain, tree and monolithic presentations of the same prime-field decomposition system have different measured exact solver work after every retry and witness recovery step?
3. **Transport:** do certified isogeny maps preserve every relation and scalar, and can transported production be cheaper than the applicable native arms after all map costs?
4. **PKM:** does a special-curve automorphism produce anything beyond scalar-duplicate rows or a cheaper exact presentation once the automorphism-adjusted reference is used?
5. **Surfaces:** does a public selected section change split/rank yield relative to the complete fiber, and can an explicit global surface lift recover the target scalar modulo `r` rather than merely encode two points?

The primary units are exact counts: field additions/multiplications/squares/inversions, group additions, polynomial/root/solver operations, native table operations and bytes. Wall time is secondary and receives no comparison unless the run earns the required isolation and A/A admission.

For every relation-producing arm, the component total is

```text
base construction + reusable setup + all attempts and misses + solving
+ witness extraction + exact group replay + independent-rank computation.
```

Any DLP extension must additionally charge relation-matrix linear algebra, target descent, scalar recovery and final `[k]G=Q` verification. Those phases remain null if not run. Cold one-target cost and reused setup are never interchanged.

## 2. Common inputs, controls and invalidation

- Every target enters the candidate through `(x(Q),y(Q))`. Known scalars exist only in an evaluator sidecar and are not solver inputs.
- Paired arms use identical public curve, subgroup, factor-base cardinality and targets. If an algorithm changes the base, its production cost and resulting input stream are retained.
- Every arm has an A/A execution under a distinct scheduling label. Deterministic counted outputs must match exactly; timing uses independent nuisance draws and interleaved order.
- A planted positive relation must be recovered through the same code path. A failed positive control invalidates the affected measurement rather than licensing a negative conclusion.
- Negative controls are matched nongraph/random bases, noninjective maps, or uniform-fiber sections as specified below.
- Exact witnesses are checked with independent group arithmetic. Relation rank is computed over the scalar modulus, not inferred from distinct row counts.
- Fixed cohorts and stopping rules are used. No failed run, timeout, cap, rejected construction or held-out failure is dropped.

The common decision rule for a component cost comparison is candidate/reference total at most `0.90` on three consecutive development cells and fresh holdouts, with exact outputs and every lead-specific structural gate. An ordering must hold throughout the repository's applicable native-work pricing band. Otherwise the result is negative, unresolved or obstructed as recorded. Exact finite checks need no statistical inference. Comparative frequency claims use the frozen control population and intervals stated by the native analysis record.

## 3. Lane 1 — split-graph shared triangular extractor

### 3.1 Eliminant and exceptional charts

For a finite target `R=(r,s)` and `D(x)=x^2+r*x+r^2+A`, the secant equations imply, with `U=x-r` and `epsilon` in `{±1}`,

```text
m*U = epsilon*h(x)+s
m*(epsilon*h(x)-s) = D(x).
```

Squaring and eliminating `m` gives the shared polynomial

```text
F_R(x) = U^2*D(x)^2 - (h(x)^2-s^2)^2.
```

It is independent of both signs, so one root computation serves all four branches. For each root, the extractor uses the two displayed equations directly, including the `x=r` and `epsilon*h(x)=s` exceptional charts, computes `m` and `z=m^2-x-r`, tests both `eta` values against every original equation, and replays the signed group relation. Algebraic square elimination may introduce extraneous roots; original-equation and group checks reject them.

Field root finding is charged explicitly. A full field scan is an admitted reference implementation, not a claim of asymptotically optimal root finding. No coordinate-pair or coordinate-cube assignment search is permitted in the candidate extractor.

### 3.2 Arms and cohort

- `cs3/shared_triangular`: the above eliminant, shared root discovery and exceptional charts. This is the new all-four-sign arm, not the November E1/E2 mechanisms.
- `cs1/original_secant`: four independent native Buchberger/FGLM solves.
- `cs2/epsilon_shared`: two ε-shared native Buchberger/FGLM solves, retained as a secondary control.
- `cd/same_base_dense`: the same signed base with dense membership/S3 solving and exact root recovery.
- `ls3/hs3/nongraph_secant`: the matched low-x and hash-x bases with the same all-branch eliminant.
- `hs3b/direct_aa`: an independent hash-x draw through the same all-branch implementation.

The November 2026 attempt-3 panel already rejected E1 and E2 on field operations and left order under native-work pricing unresolved. Those arms are controls here, not untested candidates. The new mechanism is restricted to one eliminant shared by all four signs, with no Gröbner or FGLM call in E3. The saved stock-F4 bases and the existing `sgsecant` engine remain available for a separate saved-basis postprocessing control; no saved basis is used to guide E3 discovery. `[pcc:unverified]`

The fixed F17 fixture is the correctness smoke cohort. Prospective development cells are the saved F83/F101/F127 graph degrees 3,4,5 and their low-x/hash controls; held-out cells use new seeds from the frozen manifest, never selected after seeing results. The 26 historical capped F127/d5 systems are included as inputs to the new run, while the historical report stays unchanged.

### 3.3 Measurements and decisions

Record eliminant construction, root operations, roots accepted/rejected, four-branch work, exceptional-chart counts, graph construction attempts, witnesses, exact relation coverage and independent rank. Compare total field/group/native operations per independent relation.

**Positive:** exact complete root/witness equality, no hidden pair enumeration, and total candidate cost at most `0.90` times same-base dense on the required cells and holdouts.  
**Negative for this protocol:** candidate cost is at least `1.10` times dense on three consecutive cells or no gain exceeds A/A.  
**Obstructed:** graph construction, root finding or conversion dominates before the comparison can complete.  
**Inconclusive:** a positive control, chart, original-equation replay or rank check fails.

## 4. Lane 2 — prime-field GAG presentation comparison

### 4.1 Arms and systems

For identical prime-field `m=3` systems, compare:

- `monolithic`: contracted `S_4` with all internal wires eliminated;
- `chain`: chained S3 boxes retaining internal wires;
- `tree`: at `m=3` this is the same left-chain topology under a variable-layout A/A label; at `m=4` it is the distinct balanced merge-tree presentation;
- `monolithic_aa`: monolithic with a fresh separating-form/solver nuisance stream.

The cohort uses public synthetic short Weierstrass curves over the known Mersenne primes `2^13-1`, `2^17-1` and `2^19-1`, with three development seeds and two fresh holdout seeds per size. Exact point counts, largest prime subgroups and generators are recorded before the solver run. `m=4` chain/tree cells are attempted only after the `m=3` semantic and resource gates pass.

### 4.2 Solver and semantic controls

Use the same pinned native msolve backend and options for every arm. Record matrix rows/columns/cells, degree reached, basis and separating-form retries, root recovery, misses and native operations. The open msolve configuration is the external solver reference; Magma is unavailable unless separately supplied, and that missing comparison must be named.

Every candidate solution maps back to the original Semaev system and is group-replayed. Enumerate tiny systems independently to compare complete solution sets. Planted present and absent relations are required. No prior `F_(p^3)` result enters the prime-field numerator or denominator.

**Positive:** exact solution sets and witnesses agree and the selected presentation's total solver-plus-extraction cost is at most `0.90` times the best other presentation on three development sizes and holdouts.  
**Negative:** no presentation difference exceeds A/A, or the incumbent remains best on the frozen panel.  
**Obstructed:** lifting, extra fibers, retries or root recovery erase a matrix-cell decrease.  
**Inconclusive:** semantics differ, the planted control fails, or resource limits prevent the matched comparison.

## 5. Lane 3 — isogeny-transported relations

### 5.1 Maps and arms

Use existing kernel-certified public toy isogenies with explicit subgroup action. For each map `phi:E_s->E_t`, check additivity, kernel, codomain and `phi(Q)=[k]phi(P)` on every frozen fixture. The four arms are source-generic, source-special, target-native matched-cardinality, and transported source-special. Wrong-map and noninjective-subgroup controls must be rejected.

Record map construction, kernel certification, every base/target/witness evaluation, relation misses, independent rank and target-side recovery. The first exact gate is relation/coverage equality. The cost gate is evaluated only if the source-special arm has an exact native component advantage; otherwise transport is recorded as obstructed by the absent source advantage rather than promoted on map cost alone.

**Positive:** identical transported coverage/rank and fully charged transported cost below both applicable native arms.  
**Negative:** map construction/evaluation consumes an existing source advantage.  
**Obstructed:** no source-native special-base advantage or no certified applicable map is available.  
**Inconclusive:** wrong-map/noninjective controls pass or any scalar check fails.

## 6. Lane 4 — automorphism-equivariant PKM

Use special `j=0` and `j=1728` public toy curves with explicit cube/fourth-root coordinate maps. Construct automorphism-stable PKM/tower systems and cardinality/orbit-matched controls. Evaluate the original, symmetrized and prior PKM presentations on identical targets.

For every base relation and its automorphic image, recompute the logarithm coefficient row and test whether it is a scalar multiple of the original. The condition `x(P)=x([k]P)` is explicitly tested as a vacuity control and may not be counted as a new relation. Charge symmetry charts, automorphism evaluations, misses and witness recovery. Compare any cost effect against the same-curve algebraic reference and the automorphism-folded rho reference if a rho comparison is later scheduled.

**Positive:** an exact degree or total-operation decrease survives all setup and the automorphism-adjusted reference.  
**Negative:** rows are only scalar duplicates, coverage falls, or the automorphism fold cancels the effect.  
**Obstructed:** the tower cannot represent the target population within the frozen resource limit.  
**Inconclusive:** an automorphism or relation certificate fails.

## 7. Lane 5a — selected generalized-Jacobian section

The reference is the complete degree-three punctured fiber and its exact split/2-smooth counts in `research/generalized_jacobian_degree_three_census_20261209/`. The selected section must be defined from public curve/torsion data without a discrete-log lookup.

First enumerate every class on the two small exact-control curves. Then sample the two public S59 fixtures with the frozen class streams. Arms are selected section, uniform full fiber, independently randomized section and uniform A/A. Record distinct/double/triple, mixed degree-two and degree-three support, exact elliptic sums, evaluation operations, rejected divisors and independent relation rank.

**Positive:** the preregistered split/rank-yield increase survives held-out classes and evaluation plus recovery is cheaper than uniform selection.  
**Negative:** selected-section frequencies lie within the frozen full-fiber control interval or any apparent bias has no rank benefit.  
**Obstructed:** selection needs hidden scalar data or costs more than direct sampling.  
**Inconclusive:** the selected section is not publicly evaluable, the small exhaustive control fails, or support categories disagree with the exact census.

## 8. Lane 5b — global height/lattice construction obligation

Before any height benchmark, produce an explicit surface and global sections specializing to public `P,Q` on the input curve. Record the base field, fiber, section formulas, specialization map, heights, lattice dimension and candidate-lift count.

A constant product surface is a negative control: its canonical height pairing is degenerate and cannot encode the unknown scalar. A coordinate-built nonconstant surface is a candidate only if its scalar compatibility can be checked independently. Recovering an arbitrary integer relation between newly constructed sections is not the requested modular DLP relation.

**Positive construction gate:** polynomial-bounded public lift data and a specialization argument that determines the target modulo `r`, followed by exact tiny known-answer recovery.  
**Kill for a proposed family:** no uniform lift, degenerate height pairing, scalar incompatibility, or candidate-lift enumeration at the reference cost.  
**Blocked, not negative:** no implemented height/intersection tool or no explicit scalar-compatible family after the recorded constructions. The generic-family question remains open.

## 9. Randomness and replay

`seed-manifest.json` fixes the master seed, logical streams, development/holdout splits, arm order and replay IDs before outcomes. The derivation is SHA-256 over versioned domain strings, a NUL separator, the 32-byte master seed and fixed-width big-endian identifiers. Inputs shared across arms use a workload-only stream; algorithm-internal streams may include the arm label and are declared independent. No wall-clock, PID, host or undocumented entropy source is allowed.

Each run retains source/protocol/manifest/binary hashes, exact commands, dependency/tool versions, host and resource metadata, every raw row and failure, and a replay command. At least one case per arm is replayed with exact mathematical output comparison. Replay is not independent replication; fresh holdout streams remain separate.

## 10. Execution and budgets

The backend is EKS Spot through the repository's commit-bound GitHub workflow or an authenticated custom-command client. No local measurement is substituted when that route is unavailable. Native unit tests and static analysis are development checks only.

Each lane is capped at one worker, 2 vCPU, 4 GiB, 1,800 seconds, zero scientific retries and **USD 2 per attempted lane**, with a **USD 10 total study ceiling**. Builds, queue time, failed attempts and artifact transfer count toward the ceiling. Live budget and pool headroom are required before every launch. The original job/request identity is reconciled before any infrastructure retry.

Raw outputs land in durable S3 storage with committed hashes and compact replayable rows. Each run receives a source-linked report, quantitative SVG and PDF. Component costs are not copied into canonical IC/rho dashboards unless their separate validation and coverage gates are satisfied.

## 11. Sources and tooling receipt

Sources checked (KB): revision `d47bbc4827ae4884b5df841f6110b2f2`, refreshed `2026-11-20T01:04:31Z`, ready with current lexical index but no current semantic index. It is stale for December records, so current committed sources govern.

- `source:abae5c25dda31ef721a7d9e56490c7c3` — split-graph exact next action, saved controls and historical caps.
- `source:7957bdffd5730cca471c3b5cc8d42003` — GAG prior scope is `F_(p^3)` and its prime-field presentation panel remains the required experiment.
- `source:6dc4aae8f15ea3520242d94af9fcf8e8` — transport conservation, native-cost controls and missing level-dependent IC arm.
- Current records for the degree-three selected section, PKM equation/rank filters and surface specialization obligations are named in the merged assessment.

Primary external literature includes Petit–Kosters–Messeng (PKC 2016), Amadori–Pintore–Sala (FFA 2018), the pinned msolve implementation, and standard elliptic-surface height/specialization references. No novelty or absence claim is based on the stale KB.

The canonical sibling protocol tool was cloned at `1db3dd72f7e91505ea118dcc4483b2552d3a317e`, but its checked-out files are `VLT1`-encrypted and no decryption capability is available in this session. Therefore this protocol follows the committed `experiment.protocol/v1` repository structure and native seed policy; canonical checker execution is recorded as an access blocker, not silently replaced by a claimed validation pass.

## 12. Freeze record

- **Frozen before affected data:** true.
- **Implementation commit:** `fda12a0d29` (the freeze section itself is appended afterward and changes only this record).
- **Protocol pre-freeze-record SHA-256:** `f07008415a530cf98c39eb59e00a6eb06e717e6d3a5c8f71db9103424925ce05`.
- **Seed manifest SHA-256:** `0fc23f222e0c9fe2aa2ebb9b0f711eef9e596cf531b1fd8816d6d496ff98bf01`.
- **Derived seeds SHA-256:** `f9626d936b73b851cae98121f0f33b04594498dd75324df6a1826b1cdc5020b5`.
- **Initial command:** `split-graph-e3`, using the committed launch config and E3 implementation from the implementation commit. No experiment outcome exists at this freeze.
