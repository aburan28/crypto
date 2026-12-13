# Protocol 019: fixed kernel-incidence chart for the affine multiplication pencil

Protocol ID: `PRIMEFIELD-IC-KERNEL-INCIDENCE-019`.

Frozen: 2026-12-10, before Protocol 019 implementation, system export,
candidate execution, target scoring, or timing. Status: `[pcc:unverified]`.

## Question and evidence boundary

Can the already frozen `p=31,n=5,fresh` multiplication pencil from Protocol
018 yield its exact solution set more effectively in a fixed four-kernel graph chart than through
the predecessor's fraction-free Schur numerators? The candidate replaces the
sixteen degree-up-to-seven Schur numerator equations by forty bilinear kernel
equations. It must recover exactly the three inherited public known-answer
witnesses without enumerating coefficient triples, factor-base pairs,
four-subsets, or roots of `x^n-1`.

This is the Kipnis--Shamir local-chart model of MinRank, not a novel general
MinRank algorithm. The experiment tests a source-bound application and whether
the curve-derived coefficient structure changes the solve relative to a
support-matched random pencil. It makes no novelty, priority, scalar-recovery,
subexponential, complete-ECDLP, or fastest-solver claim.

## Literature and repository closure

The shared research-KB wrapper was unavailable: `scripts/research-kb status`
returned `research-kb: no executable found`. The fallback review checked:

- Li and Tao, *On the relations among algebraic models for the MinRank
  problem*, <https://arxiv.org/abs/2609.07223>. Their Theorem 1.1 identifies
  the localized minors and Kipnis--Shamir ideals on a nonvanishing chart.
- Bardet and Bertin, *Improvement of algebraic attacks for solving
  superdetermined MinRank instances*, <https://arxiv.org/abs/2208.01442>.
  It states the bilinear kernel model, its chart assumption, and its relation
  to support-minors/Plucker coordinates. `[pcc:unverified]`
- Faugere, Safey El Din, and Spaenlehauer, *On the Complexity of the
  Generalized MinRank Problem*, <https://arxiv.org/abs/1112.4411>. Its
  determinantal and incidence formulations and genericity-qualified
  complexity bounds prevent treating a rank reformulation as a complexity
  gain by itself.
- Bardet and Gilard, *Computation of the Hilbert Series for the Support-Minors
  Modeling of the MinRank Problem*, <https://arxiv.org/abs/2502.12721>.
- Protocol 016's exact rational-factor-base multiplication pencil, Protocol
  018's Schur chart and completed curve-structure controls, A10's MinRank
  boundary, and the repository's 2026-11-19 RR9 Grassmann graph-chart record.

The RR9 work optimized an exhaustive relation predicate and retained its
pair-search boundary. This protocol instead treats the unknown section
coefficients and a right-kernel graph. No checked repository or atlas record
applied this exact model to the frozen multiplication pencil; that bounded
search gap is not evidence of novelty.

## Frozen predecessor and input

`FROZEN_INPUTS.json` pins every inherited file and solver revision. Reuse
Protocol 018 byte-for-byte through construction of

```text
M(t) = M0 + a1*M1 + a2*M2 + b0*M3,  t=(a1,a2,b0),
```

for the sole candidate cell

```text
(p,a,b,n,arm,target) = (31,5,10,5,fresh,(5,6)).
```

The rational factor base has ten points, so `M(t)` is `d=10` square. The
accepted stratum has nullity four and rank `r=d-4=6`. The affine-pencil digest,
support-matched random-pencil digest, target seed, chart-0 matrices, direct
witness IDs, parameter triples, and witness hash are inherited without
replacement from Protocol 018's `structure-a.json`.

The three inherited chart-0 parameter triples are `(20,13,28)`, `(21,29,0)`,
and `(13,18,5)`. They are evaluator ground truth and must never enter the
candidate's input, generated system, process environment, or recovery logic.
The native producer receives only the public curve, target, factor-base and
frozen stream definitions.

## Exact kernel chart

Let Protocol 018 chart 0 supply frozen invertible matrices `P,Q`, and set

```text
N(t) = P*M(t)*Q = [ A(t) B(t) ],
                    [ C(t) D(t) ]
```

with column blocks of widths `r` and four. Introduce
`Z=(z_ij) in F_p^(r by 4)` and the graph matrix

```text
K(Z) = [ Z   ],
       [ I_4 ]
```

then solve every entry of

```text
N(t)*K(Z) = 0.
```

Equivalently, solve `A(t)Z+B(t)=0` and `C(t)Z+D(t)=0`. Because every entry of
`N` is affine in `t`, all forty kernel equations have total degree at most two
and bidegree at most `(1,1)` in `(t,Z)`. The graph normalization makes the four
columns of `K(Z)` linearly independent without determinant or inverse
variables.

At exact rank `r`, this chart contains `t` precisely when projection of
`ker N(t)` onto its last four coordinates is an isomorphism. Then `Z` is
unique. Protocol 018's nonzero chart-0 pivot determinants imply coverage of
all three inherited witnesses. No coverage may be inferred for another point:
the independent verifier recomputes it.

Add only the three finite-field equations

```text
a1^31-a1 = a2^31-a2 = b0^31-b0 = 0.
```

Thus the real cell has 27 variables and 43 equations: 24 graph coordinates,
three section parameters, forty bilinear equations, and three field equations.
Before the solver is admitted, an independent exhaustive census over all
`31^3` parameter triples must establish that every chart-0 solution has exact
rank six. A rank below six makes the candidate fiber non-unique and the
experiment `INVALID_EXPERIMENT`; it may not be patched with a fitted minor,
determinant saturation, or replacement chart.

## Candidate solver

The final source must be native Rust. The producer and independent verifier
are separate crates or binaries and may share only a versioned JSON schema.
They may not import, execute, or translate the predecessor Python producer.
Historical Python artifacts remain immutable evidence and timing references.

The producer constructs the coefficient matrices, chart transform and
bilinear system using exact `F_31` arithmetic, writes canonical msolve input
in variable order

```text
z_0_0,...,z_5_3,a1,a2,b0,
```

and invokes unmodified msolve v0.11.0 commit
`cc044551f8e202d00691990fd3fd0b1226a88ea2` with one thread:

```text
msolve -t 1 -v 2 -f <system.ms> -o <parametrization.out>
```

For a zero-dimensional prime-field system, msolve's documented default is a
parametrization of the solutions. The native parser scans the complete base
field only for the parametrization's univariate coordinate, reconstructs all
other coordinates when denominators are nonzero, and re-evaluates every
original equation. It may not enumerate `F_31^3` or use the evaluator's direct
witness list. Unsupported output, a positive-dimensional report, a missing
parametrization, exception, timeout, or memory limit is `INCOMPLETE`.

For every recovered parameter triple, discard `Z`, reconstruct the original
unpreconditioned multiplication matrix, require rank six and nullity four,
recover its exact factor-base zero IDs, require four distinct `x` coordinates,
and replay the elliptic sum. Retain rejected algebraic candidates and their
first failed predicate.

## Frozen controls

### Exhaustive toy chart

Reuse Protocol 018's `toy-p7-d6-nullity4` affine pencil and chart 0 without a
new random draw. Here `r=2`, so the system has 11 variables and 27 equations.
The independent control enumerates all `7^3` parameter triples, computes exact
ranks and graph-chart membership, and compares that set with the candidate's
projected solutions. The planted triple `(6,0,3)` must be recovered exactly.

Also construct `K(Z)` for the canonical `diag(I_r,0_4)` positive control and
one rank-`r+1` negative control. The first must have the unique expected graph;
the second must have no solution. These controls do not enter candidate work.

### Complete real-cell census

The independent verifier enumerates all `31^3` parameter triples for the
curve-derived pencil and separately for the random pencil. It records every
rank, nullity, chart-0 membership, and exact projected rank-six solution set.
This is evaluator work only. Its source, output and witness list are excluded
from the producer build context and solver input.

### Support-matched random pencil

Use Protocol 018's already frozen realized-support-matched random coefficient
matrices with digest
`a7fffc8e6832367a0b5d0907204e09bb46936a5e9efd09d42d532ebc228ce974`.
Run the identical chart, equation generator, msolve revision, parser, limits,
reconstruction, and accounting. Random solutions are rank-locus controls and
are never interpreted as curve witnesses.

### Predecessor controls

Bind the Protocol 018 direct witness hash, candidate-A timeout, interrupted
candidate-B record, and both random-control timeouts. Missing predecessor work
is unknown, never imputed as zero. Because the predecessor and candidate use
different symbolic/solver implementations, wall completion is a whole-route
diagnostic, not an intrinsic representation speed ratio.

## Execution order and replay

The fixed scientific order is:

```text
toy-A, toy-B,
candidate-A, random-A, random-B, candidate-B,
verifier-A, verifier-B, mutation suite.
```

Candidate A/B and random A/B are fresh processes with byte-identical source,
input and command. Canonical scientific JSON excludes clock/RSS fields and
must be byte-identical within each A/A pair. Timing receipts remain separate.
Two repeats test deterministic replay, not runtime noise. No timing speed claim
is admitted without the repository's separately preregistered five-round
interleaved benchmark protocol.

## Measurements and accounting

Retain, per arm and invocation:

- repository, source, executable, dependency, protocol, seed, input, matrix,
  chart, system, predecessor, and output digests;
- matrix dimensions and support, exact transformation additions and
  multiplications, equation/variable/term counts and degree/bidegree profiles;
- msolve version, command, input bytes, exit status, dimension, degree,
  F4 matrices/rows/columns/nonzeros, reductions, pairs and other native counters
  that v0.11.0 actually emits;
- parametrization degrees/terms, univariate evaluations, inversions, recovered
  graph points, projected triples, duplicates and rejected points;
- exact rank work, chart membership, factor-base recovery, group operations,
  witness IDs/hashes and replay status; and
- phase-separated CPU/wall time and sampled process-tree peak RSS for build,
  system construction, solve, extraction, verification and replay.

Unavailable solver-internal field-operation counts remain explicitly unpriced.
They block a complete operation-count speed ranking but do not erase a checked
completion, timeout, or semantic mismatch.

## Resources, backend and budget

Qualified execution uses EKS Spot under repository policy, one solver thread,
a 900-second wall limit and 4-GiB process-tree RSS limit per scientific arm.
The pod request may use at most 4 vCPU and 8 GiB for native builds and wrappers,
but the solver remains capped as above. Freeze the tested source commit and
image digest before submission.

The total Protocol 019 cloud ceiling is USD 3.00, including image build, idle,
failed and interrupted attempts. Original deadline: two hours from the first
scientific pod start. Retry allowance: one infrastructure-only resubmission if
the pod reads no scientific input; once an arm reads its input, it is retained
and never replaced. Work that cannot fit is queued rather than moved to another
provider or resource class.

Before launch, complete `.resume/RESUME.md`, pass `scripts/checkpoint.sh gate`,
push a checkpoint, and create the required `bench.record/v1` records. Raw
evidence goes to the artifact store; compact manifests and results return to
this PR. Local runs are untimed development controls only unless a later
amendment freezes a qualified local environment before execution.

## Custody and independent verification

- Freeze protocol, seed/input manifests, producer, verifier, Lean source,
  schemas, commands, dependency locks and source hashes before the first
  qualified run.
- The verifier reconstructs all inherited HMAC streams, matrices, chart
  transforms, systems, censuses, ranks, graph coordinates, projected triples,
  factor-base zeros, elliptic sums, accounting totals and the decision without
  importing producer code.
- Reject mutations of protocol ID, curve coefficient, target sign, one affine
  matrix coefficient, one random support coefficient, one chart entry, one
  bilinear coefficient, one field equation, one parametrization coordinate,
  one rank, one witness ID, one operation counter, one predecessor digest and
  the decision.
- Retain every failed build, wrapper failure, timeout, OOM, crash and invalid
  output. Any post-freeze source repair requires an add-only refreeze and fresh
  invocations; prior attempts remain evidence.

## Lean obligations

Before the first Lean edit, apply the repository's `lean-instance-gate` and
record the inheritance table. The pinned file must establish without `sorry`,
`admit`, custom research axioms or unverified native evaluation:

1. the columns of `[Z;I_4]` are linearly independent;
2. `N*[Z;I_4]=0` implies `rank(N)<=r`;
3. at `rank(N)=r`, existence of `Z` is equivalent to the last-coordinate
   projection on `ker(N)` being an isomorphism, and `Z` is unique;
4. left/right multiplication by the frozen invertible `P,Q` preserves rank
   and transports the right kernel as claimed;
5. if the Protocol 018 leading block `A` is invertible, its Schur-chart
   solution and the kernel-graph solution are equivalent; and
6. if the three parameter field equations hold and every admitted parameter
   has exact rank `r`, the graph-chart solution set is finite.

The readable proof and proof map must expose dimensions and hypotheses. The
formalization does not certify the empirical pencil, msolve completeness,
runtime, resource receipts, or any ECDLP complexity claim.

## Frozen decisions

- `KERNEL_INCIDENCE_EXACT_COMPLETION`: both candidate invocations finish,
  their canonical outputs agree, the projected set equals all three direct
  witnesses, every control/verifier/mutation passes, and the predecessor
  source/digests remain bound.
- `KERNEL_INCIDENCE_STRUCTURE_DIFFERENTIAL`: exact completion holds and the
  candidate and random arms have different deterministic solver-work profiles
  outside their A/A variation. Report the counters and direction only; this is
  not a general curve-structure or asymptotic claim.
- `KERNEL_INCIDENCE_EQUIVALENT_PRESENTATION`: exact outputs pass but the route
  exposes no lower deterministic solve work than the completed matched control,
  or elimination reproduces the predecessor presentation without a measured
  component-work reduction.
- `KERNEL_INCIDENCE_INCOMPLETE`: at least one admitted scientific arm times
  out, exceeds memory, crashes, reports positive dimension, lacks a parseable
  parametrization, or omits a required counter, while completed outputs remain
  exact.
- `INVALID_EXPERIMENT`: any source/custody mismatch, rank-below-six census
  point, false chart predicate, accepted mutation, A/A scientific mismatch,
  witness mismatch, replay failure, producer access to evaluator ground truth,
  omitted failed arm, or changed frozen input.

Completion of this chart is a component result. It does not by itself satisfy
the user's requested subexponential generic-prime-field ECDLP objective. After
the result lands, the next protocol must either extend a supported structural
signal to a growing panel or pivot to a materially different mechanism.
