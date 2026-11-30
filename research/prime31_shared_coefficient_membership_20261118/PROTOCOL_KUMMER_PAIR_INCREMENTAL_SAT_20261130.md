# Prime31 pair-compressed incremental Kummer SAT

Frozen 2026-11-30 before candidate implementation, pair-domain construction,
formula generation, or solver execution. This is a local, Git-only experiment
under the user's instruction to ignore S3. All prospective findings are
`[pcc:unverified]`; this protocol mints no PCC claim.

## Requested scope and evidence contract

| Requirement | Evidence required | Initial status |
|---|---|---|
| Avoid the materialized `B^4` half support | No four-slot/half table; exact pair-domain entry and byte counters bounded by `16 B^2` total | Pending |
| Test the SAT/XOR successor | Target-parametric exact Kummer circuit, fresh and incremental CNF-XOR arms, per-query solver deltas | Pending |
| Preserve exactness | Exhaustive toy equivalence, Prime31 B2 equivalence, model-to-affine replay, mutation rejection | Pending |
| Test reusable learning | Forward/reverse incremental query orders and fresh-solver controls on identical public targets | Pending |
| Measure scaling before B31 | Development B2/B3/B4/B6/B8, then held-out B12/B16/B31 only after the frozen gates | Pending |
| Charge the complete candidate | Pair setup, formula setup, solver work, witness recovery, relation rank, target descent, verification and memory | Pending |
| Compare the actual frontier | Frozen explicit Kummer/MTDD result, fresh SAT, cohort-tuned BSGS and the complete rank-31/1,024-target gate | Pending |
| Preserve custody | Source, commands, seeds, compact raw results and failures in Git; no S3 input, checkpoint or result | Pending |

Passing tests or a merged PR completes only the corresponding row. It does not
establish a Prime31 speed lead.

## Question and claim boundary

The previous exact Kummer SAT encoding represented eight selected abscissae and
six free internal Kummer states with seven local `S3` constraints. Its B2
formulas had about 295,000 variables, including 192 free internal-state bits,
and all six external solver rows timed out under 180 seconds. The explicit
sparse-message and ordered-MTDD successors then grew essentially as `B^4`.

The candidate performs only target-independent pair compression:

1. for slot pairs `(0,1)`, `(2,3)`, `(4,5)`, `(6,7)`, enumerate all `B^2`
   index pairs and four sign pairs;
2. quotient each affine sum by negation, sort by `(infinity,x)`, and retain the
   lexicographically first affine witness per class;
3. select one public class from each of the four pair domains;
4. constrain two hidden Kummer states and the public target through three exact
   local Kummer additions; and
5. supply the target abscissa as incremental solver assumptions so learned
   clauses can be reused safely across public queries.

The falsifiable hypothesis is:

> Charged `O(B^2)` pair compression plus a target-parametric three-relation
> CNF-XOR circuit removes enough hidden-state ambiguity that assumption-safe
> DPLL(XOR) completes the frozen ladder with solver-work growth below the
> generic `B^4` frontier, without constructing a four-slot support.

This candidate is classified as **generic decomposition** unless a later proof
and matched controls establish a coordinate-specific advantage. A finite
conflict slope is not an exponent certificate. A timeout, OOM, or cap is an
engineering outcome, not a SAT lower bound. Pair compression by itself is not
new and does not change the generic exponent.

## Sources checked before selection

The mandatory research-KB MCP was not loaded, and `scripts/research-kb status`
plus four searches all returned `research-kb: no executable found`. The lead-
atlas wrapper and sibling checkout were also absent. The fallback review was:

- Semaev, *Summation polynomials and the discrete logarithm problem on elliptic
  curves*, IACR ePrint 2004/031: exact signed-sum semantics of `S3`.
- Amadori--Pintore--Sala, *On the discrete logarithm problem for prime-field
  elliptic curves*, IACR ePrint 2017/609: prime-field relation collection and
  the unresolved polynomial-system cost.
- McGuire et al., *A New Index Calculus Algorithm for the ECDLP*, IACR ePrint
  2017/1262: prime-field variants, generic costs, and the warning that the
  discussed algorithms remain worse than square-root methods.
- Laitinen et al., *Extending Clause Learning SAT Solvers with Complete Parity
  Reasoning*, arXiv:1207.0988: assumption-aware DPLL(XOR), incremental
  Gauss--Jordan propagation, and cut-variable decomposition.
- Huang--Darwiche, *DPLL with a Trace: From SAT to Knowledge Compilation*,
  IJCAI 2005: a retained DPLL trace is a compiled representation, but its size
  remains workload dependent.
- Koriche et al., *Knowledge Compilation for Model Counting: Affine Decision
  Trees*, IJCAI 2013: explicit affine/XOR decisions can be more succinct than
  ordinary variable decisions without removing nonlinear work.
- Official CryptoMiniSat source and Rust 5.8.0 assumption interface: assumptions
  are per solve and retain prior solver progress.
- Repository `PROTOCOL_KUMMER_SAT_20261129.md`,
  `PROTOCOL_KUMMER_TENSOR_20261129.md`, and
  `results/kummer-tensor-git-only-20261129/COMPLETE_IC_REPORT.md`.
- Repository `research/prime31_ic_20261115/native/PAIR_S3_ELIMINATION_POLYNOMIAL_20261115.md`,
  `research/prime31_summation_compression_20261122/`, and
  `problems/prime31-exact-pair-spectrum-query.md`: exact pair support has
  degree/order `B^2`; materializing it is generic pair-sum work, not structural
  compression of the pair image.

This search found no repository implementation combining four charged pair
domains, a target-parametric three-relation Kummer circuit, and cross-target
assumption learning. Because the KB and atlas were unavailable, that statement
is a bounded search report, not a novelty claim.

## Frozen curve, domains, targets and seeds

- Curve, subgroup, generator, canonical factor base, eight slot weights, and
  relation IR are exactly those of the preceding Kummer protocols.
- Development sizes: `B = 2, 3, 4, 6, 8`.
- Held-out sizes: `B = 12, 16, 31`. No held-out formula, pair cardinality,
  solver row, or timing may be inspected before a development decision is
  committed.
- Existing panel seed: `0x7738423442383231`.
- At each size, select the lowest four planted indices in `0..32` whose
  generated target is finite and whose relation validates. This selection is
  deterministic and happens in an isolated fixture producer. Only the public
  relation, target, case ID, and positive label enter the candidate.
- The fifth query is `Natural(0)`. Its status is not inferred from a timeout.
- Incremental order F is the four selected planted targets in ascending index,
  followed by natural-00. Order R reverses only the four planted targets and
  still leaves natural-00 last. Fresh controls solve the same five targets in
  order F with one new solver per target.
- No target witness, selected pair, leaf index, sign, scalar, half table, or
  truth-table multiplicity enters a solver process.

The machine-readable seed and order contract is
`kummer-pair-incremental-seeds-v1.json`.

## Exact pair-domain semantics

For each fixed pair of slots and lexicographic tuple `(i,j,s_i,s_j)`, compute

```text
R = (-1)^s_i P_i + (-1)^s_j P_j.
```

Store the Kummer key `O` for infinity or `x(R)` for a finite result. Sort by
the key and retain the first tuple and an oriented affine representative.
Every domain therefore has at most `4 B^2` construction probes and at most
`4 B^2` retained entries; all four domains together have at most `16 B^2`
entries. Construction records point additions, negations, probes, duplicates,
entries, witness bytes, temporary bytes, retained bytes, CPU, wall and RSS.

The solver chooses one entry from each domain. Let the selected Kummer classes
be `r01,r23,r45,r67` and let `u,v` be two existential Kummer states. The exact
constraints are

```text
AddK(r01,r23,u)
AddK(r45,r67,v)
AddK(u,v,target)
```

with the same five-case `AddK` and `S3` convention as the prior protocol. The
target is finite; its 31 abscissa bits are Boolean inputs fixed by assumptions
for each query. Selector range constraints, canonical field words, and
infinity-zero constraints remain exact.

After SAT, decode the four pair entries. Enumerate the 16 possible negations of
their oriented representatives in mask order. Negating one pair representative
negates both of its stored leaf signs. The first eight-leaf witness summing to
the exact public target is replayed independently. Pair witnesses aid only
post-solve extraction and are fully charged.

No four-slot message, pair-of-pair Cartesian table, target lookup table, BSGS
table, secret scalar, or planted witness is permitted in the solver or theory
callback. Any such counter is a global implementation failure.

## Target-parametric incremental solving

The exact source-linked native CNF-XOR solver is the primary arm because its
current API already implements tested `solve_with_assumptions`, incremental
Gauss--Jordan refresh, per-call statistics deltas, conflict budgets and retained
learned clauses. One formula and one solver are built per base size.

For every query, assumptions bind all 31 target bits. Record before/after
solver counters, active/detached learned clauses and words, XOR matrix work,
decisions, conflicts, propagations, native charged work, elapsed CPU/wall, and
RSS. Setup includes pair construction, formula construction, parsing, root
propagation and the retained learned database. A per-query delta never replaces
the cold cumulative total.

Controls:

1. fresh native solver per target on the same parametric formula;
2. incremental native solver in orders F and R;
3. CryptoMiniSat 5.8.0-rust1 with the same assumptions and one thread before
   any solver-performance claim; and
4. the frozen constant-target Kummer XNF rows as historical context only.

Learned clauses must be consequences of the base formula under standard
assumption semantics. F/R may differ in work but must return identical statuses
and independently replayed semantic answers. A fresh unit-clause reconstruction
must agree with every terminal incremental answer.

## Correctness and mutation controls

Before any Prime31 solver row:

1. Exhaust all Kummer triples on `y^2=x^3+2x+3` over `F_31` against independent
   affine lifts.
2. On an independently generated B2 eight-slot `F_31` fixture, exhaust all 256
   index words and 256 sign masks. Pair-compressed reachability must equal the
   direct eight-leaf predicate for every target class.
3. On Prime31 B2, independently enumerate the complete signed fixture space for
   each selected target and match candidate SAT/UNSAT truth.
4. Every SAT model must satisfy the gate graph, recover an eight-leaf witness,
   and replay the exact affine target.
5. Reject mutations of each pair selector, each hidden-state class, every target
   bit class, one pair witness, one leaf sign, one learned-clause assumption tag,
   one missing model bit, and one contradictory model bit.
6. Compare every incremental terminal answer with a fresh solver containing the
   target bits as ordinary unit clauses. Run both F and R orders.
7. Formula generation, pair construction and all reports must be byte-identical
   on two executions after timing/resource fields are removed.

These checks are required to establish bounded encoding equivalence. They do
not establish a solver complexity bound.

## Metrics and accounting

Primary deterministic work counters are:

- pair probes, EC additions/negations, retained and duplicate classes;
- Boolean variables, semantic inputs, AND gates, XOR gates, assertions,
  ordinary clauses, XOR rows and rendered bytes;
- per-query and cumulative decisions, conflicts, propagations, learned clauses
  and literals, XOR passes/row operations/scans/word updates/support visits;
- all solver-native charged operations and retained database bytes;
- 16-mask recovery attempts, affine additions, relation rows, dependent rows,
  modular linear-algebra work and independent replay work.

Wall time is descriptive on the local environment; no wall speed claim is
admitted. Peak RSS and retained bytes are reported. Missing counters are
`null`, never inferred as zero.

The cost chain is:

```text
C(explicit Kummer) = B^4 half-support setup + compatibility queries + recovery
                   -> replace only the oracle
C(candidate)       = B^2 pair setup + formula/solver setup + all query work
                     + retained learning + recovery + verification.
```

Changing targets, success probability, relation yield, or omitted phases
invalidates the comparison.

## Resources, advancement and stops

Development runs are local, single-threaded, and count-led. Each formula build
and each solver query has a 180-second wall cap, 8-GiB address-space cap and
100,000,000-conflict request. The exact Rust toolchain, binary, source and GNU
Time hashes are recorded. No cap raise, solver seed tuning, target replacement,
or retry of an unchanged row is allowed.

An arm advances from one development size to the next only if:

- all four planted targets return SAT and independently replay;
- natural-00 returns a terminal SAT/UNSAT answer matching the independent truth
  control at sizes where that truth control is feasible;
- F, R and fresh controls agree on every terminal status;
- all forbidden counters are zero; and
- cumulative candidate conflicts, decisions, native charged work, formula
  constraints and retained bytes grow strictly below the corresponding
  `(B_next/B_current)^4` frontier. Zero denominators use `max(1,x)`.

Any invalid equivalence/model/replay, assumption-unsound answer, leaked witness,
four-slot table, or forbidden counter stops globally. One planted timeout/OOM
stops that solver arm at the rung. Two terminal-status-unknown rows or the first
8-GiB failure stop the arm. A natural timeout is retained as unknown and blocks
advancement; it is not UNSAT.

Held-out B12/B16/B31 opens only after every B2--B8 gate is committed. The same
rules apply, with no tuning from held-out data. B31 then opens the inherited
complete gate only if its planted/natural rows and B12/B16/B31 growth qualify.

## Complete rank and target gate

The complete continuation is identical in scope to
`PROTOCOL_KUMMER_COMPLETE_IC_20261130.md`: up to 32 known-target queries,
rank-31 modular elimination, all factor logs independently replayed, and the
same 1/64/1,024 target prefixes with public shifts and final scalar replay.
Replace only the decomposition oracle.

At each prefix the candidate must outperform the best cohort-tuned BSGS row in
exact charged work and RSS. The inherited gaps are about 400.32x/37.34x/9.65x work
and 110.76x/24.37x/6.62x RSS at 1/64/1,024 targets. Another stage-only constant
factor does not pass. Setup, failed queries, learned-state retention, extraction,
linear algebra and verification are all charged.

Failure at this gate rejects only this pair-compressed incremental implementation
and tested resources. It is not a lower bound on unrestricted SAT, implicit
tensor contraction, or prime-field index calculus.

## Custody and reporting

Before every run, exact source, protocol, seed manifest, command and expected
outputs are committed and pushed to draft PR #5844. The repository checkpoint
gate is invoked with the explicit user-authorized Git-only skip reason. No S3
object, token, checkpoint, benchmark record, or result is used.

Preserve every timeout, OOM, invalid control and regression. Reports separate
observation, derived ratio, interpretation and unresolved scope. A visual report,
source-linked graph and PDF accompany any executed research result.
