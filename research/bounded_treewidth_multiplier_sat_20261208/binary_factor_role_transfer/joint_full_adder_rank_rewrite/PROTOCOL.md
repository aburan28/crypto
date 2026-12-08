# BTMS1 joint full-adder SAT rank rewrite

Frozen: 2026-12-08T17:04:22Z, after the complete late-suffix result and
before implementation, SAT generation, gadget enumeration, or candidate
scoring

Status: outcome-free finite successor protocol; no command named below exists
at freeze time

## Question

Can an exact two-output full-adder DAG, shared between the sum and carry at the
semantic multiplier cell `(row=1,column=1)`, satisfy every original width-four
structural, arithmetic, memory, and separator-rank ceiling?

The motivating five-gate identity is

```text
t     = partial XOR incoming_carry
sum   = accumulated XOR t
u     = partial AND incoming_carry
v     = accumulated AND t
carry = u OR v
```

The earlier winner used `t` only for `sum` and retained an independent
`MAJ3(accumulated,partial,incoming_carry)` carry factor. The earlier
binary-majority panel also created its own pair XOR inside each majority
rewrite. No admitted candidate shared one intermediate across both full-adder
outputs. This protocol exhausts that omitted local class; it does not relax
the rank ceiling after the eight disclosed rank-three misses.
`[pcc:unverified]`

Width four is disclosed training data. Width five remains unopened. A positive
finite result can admit only a separately frozen held-out/family protocol; it
is not an index-calculus improvement. `[pcc:unverified]`

## Prior evidence and separation

The immutable predecessor facts are:

- the semantic sum-only rewrite advances at width three;
- at width four it lowers pooled work from 72,542 to 57,640 operations at
  width 12 but raises peak live payload from 4,680 to 6,143 bits;
- all 27,889 single relocations fail the unchanged payload ceiling; and
- among all 16,381 declared late-suffix distance-two orders, eight pass every
  non-rank gate, but all have best balanced rank 3 rather than at most 2.

The new variable is the typed local tensor topology, not the schedule or a
post-hoc threshold. The original width-four baseline, exact arithmetic,
canonical lowering, order heuristics, resource definitions, rank
certificates, and all ceilings remain unchanged.

The standard five-gate full adder is already proved in the repository at
`research/tensor_boolean_breakthrough_20261031/lean/MachinePrimeModularGates.lean`.
That proof is a semantic planted control, not evidence about contraction cost.
The original BTMS1 source review (Samer--Veith, Kojevnikov--Kulikov--
Yaroslavtsev, Haaswijk et al., Akshima et al., and Bryant) remains the SAT and
treewidth provenance. The research-KB service and repository wrapper are
unavailable in this runtime, so committed protocols, results, source, and the
Lean full-adder proof are the fallback sources. No novelty inference is drawn
from unavailable search. `[pcc:unverified]`

## Frozen local grammar `JFA5`

The three fixed, independently labelled primary sources are
`A=accumulated`, `P=partial`, and `C=incoming_carry`. Input labels are never
permuted or quotiented because their connections to the rest of the multiplier
differ.

For each exact gate count `K in 1..=5`, a gadget has topologically ordered
gates `g[0]..g[K-1]` and two ordered outputs `(sum,carry)`.

- Each gate chooses exactly one operation from `XOR2`, `AND2`, and `OR2`.
- Its two distinct sources are chosen from `A,P,C` and earlier gates.
- Since all operations commute, source identifiers are strictly increasing.
- Constants, negations, ternary gates, equal-input gates, hidden parameters,
  and external signals are forbidden.
- Each output chooses one primary source or gate.
- Every gate must be transitively live: it is referenced by a later live gate
  or by an output. No padding gate is part of the local gadget.
- Every gate must be nonconstant on the eight local assignments. Semantically
  duplicate nonconstant gates are not forbidden by the CNF; if they occur,
  they remain distinct topology and are enumerated.

The ordered outputs must equal

```text
sum   = A XOR P XOR C
carry = MAJ3(A,P,C)
```

on all eight assignments. This is a finite grammar, not a lower bound for all
full-adder circuits. `K=5` contains the planted identity above.

## SAT encoding and exhaustive proof

The source-only implementation emits one strict DIMACS family for each `K`.
It uses one-hot operation, source, and output selectors; complete gate truth
tables on all eight assignments; exact ordered output truth tables; liveness;
and nonconstant-gate constraints. Selector names and clause order are part of
the artifact identity. Solver auxiliaries never enter a decoded gadget.

Enumeration is sequential in `K`, then solver-model order. For every SAT
model the native decoder must:

1. verify every CNF clause against the complete model;
2. reconstruct the selected DAG without executing solver-provided code;
3. replay all eight assignments and liveness;
4. canonicalize the gadget while fixing `A,P,C,sum,carry`; and
5. add exact selector-blocking clauses for every valid topological numbering
   of that canonical operation-labelled DAG.

Canonicalization enumerates all at most `5!` gate permutations, retains only
topological serializations, sorts each commutative input pair, and chooses the
lexicographically smallest byte serialization. Blocking clauses negate only
the selected operation, two selected sources per gate, and selected outputs;
simulation auxiliaries are excluded. Every generated clause must be shown to
exclude exactly its named raw selector assignment. Duplicate topological
serializations are removed before insertion.

Canonical bytes are frozen as `JFA5\0`, one `u8` gate count, then three `u8`
values per gate `(operation,left_source,right_source)`, then `u8` sum and carry
sources. Operation codes are `XOR2=0`, `AND2=1`, `OR2=2`; source codes are
`A=0`, `P=1`, `C=2`, and `g[i]=3+i`. The corpus digest is SHA-256 of
`BTMS1 JFA5 corpus v1\0` followed by every sorted canonical record prefixed by
its little-endian `u32` byte length. Per-`K` digests use the same stream with
the one-byte `K` appended to the domain separator.

Continue after every discovery. A cell is complete only when CaDiCaL returns
UNSAT on the cumulative formula and the frozen `drat-trim` accepts the exact
final CNF/proof pair. The existing proof-boundary control must also reject the
empty proof and the first incomplete textual proof prefix. The pinned tools
are:

- CaDiCaL 3.1.0 SHA-256
  `dd2eb780dc696539639a80c75e4ce6b7d468e889a62f24232474a307be026dc8`;
- `drat-trim` SHA-256
  `11928317347a53f2699a0278c7b2156320057318c9ac5cbc8eb2174383b501ce`.

Each solver process is single-threaded, uses textual DRAT via `--no-binary`,
has the frozen 2 GiB address-space and 120-second per-call limits, and receives
a nonzero seed derived by SHA-256 from the domain
`btms1/joint-full-adder/v1`, `K`, iteration, and current CNF hash. A limit,
timeout, solver disagreement, missing proof, or proof-check failure is
`CENSORED` or `INVALID`, never negative evidence. At most 100,000 canonical
gadgets and 1,000,000 raw topological serializations may be admitted; reaching
either cap is `CENSORED`.

CaDiCaL is invoked with its quiet model/status output. Before checker stdout is
retained, the capture layer replaces only a line exactly matching
`c verification time: <decimal> seconds` with
`c verification time: <normalized>`; it rejects a second timing line or any
other unrecognized normalization. Process-call JSON records a zero diagnostic
wall field. Formula, model, proof, exit status, checker verdict, all other
stdout/stderr bytes, and their hashes are untouched. This frozen quarantine is
what makes the two complete artifact trees byte-comparable; no normalized or
raw timing is scientific evidence. `[pcc:unverified]`

## Independent native census

A separate Rust path, sharing only the `GateOp` truth-table definitions,
performs canonical augmentation without reading SAT models, blockers, CNF, or
proofs. Starting from the three fixed 8-bit primary signatures, it extends
partial DAGs with every admitted operation and distinct source pair through
five gates, canonicalizes each partial DAG under valid topological
renumberings, and de-duplicates only identical canonical bytes. At every `K`
it filters exact `(sum,carry)` signatures and full liveness.

The SAT and native paths must have identical sorted canonical gadget bytes,
per-`K` counts, and aggregate SHA-256. Each path independently verifies the
planted five-gate identity. A changed planted final `OR2` to `AND2` must fail
both the local truth replay and a whole-multiplier replay. A one-selector
blocker mutation must either leave a final SAT model or disagree with the
native corpus. Failure of any control makes the experiment `INVALID`.
`[pcc:unverified]`

## Typed multiplier application

For every canonical gadget, and separately at widths `w in {3,4}`:

1. Build the registered typed schoolbook multiplier.
2. At semantic cell `(1,1)`, replace the original `XOR3` sum and `MAJ3` carry
   together with the gadget DAG before slot padding. Numeric normalized slots
   are forbidden as selectors.
3. Route the gadget's ordered outputs to the existing sum and carry consumers;
   emit every other gate and output exactly as the baseline builder does.
4. Pad only at the end to the unchanged cap `3*w*w-2`. Reject a gadget that
   exceeds the cap. A five-gate gadget replaces two gates, giving 24 live
   gates at w3 and 43 at w4, both within the existing caps.
5. Apply the committed semantic normalizer, validate the candidate, lower it
   from the typed canonical IR, and retain both gadget and whole-network
   identities. Byte-identical normalized whole networks are scored once while
   all gadget labels and multiplicities remain reported.

Every admitted whole network must equal integer multiplication on all 64 w3
and all 256 w4 inputs. The baseline, sum-only predecessor, and its outer-AND
mutation are replayed as frozen anchors. The planted final-AND gadget mutation
must produce a recorded first multiplier counterexample at both widths.

No secret signs, indices, relation rows, pair tables, targets, or half tables
enter synthesis or scoring.

## Frozen two-stage order and resource search

All unique normalized candidates receive the compatibility search: minimum
fill and minimum degree, each with the deterministic order plus seeds `1..63`.
Exact integer table operations are recomputed from every explicit order. A
candidate is a compatibility survivor only if each heuristic champion is no
worse than the corresponding immutable baseline champion and the pooled
structural score is strictly better.

Only compatibility survivors receive the deep search: both heuristics with
the deterministic order plus seeds `1..4095`. There is no early success exit.
Every survivor is fully processed, and all non-survivors remain in the corpus
with their exact screen reason. The pooled champion uses

1. strict width;
2. exact table operations;
3. strict edge count;
4. strict maximum degree;
5. live nonconstant gates; and
6. explicit order as a deterministic final key.

Deep admission again requires each heuristic champion to be no worse than its
baseline and the pooled score to be strictly better. This is a frozen
heuristic-order census, not an optimal-treewidth proof.

Execute the existing exact `BigUint` contraction audit on each deep-admitted
pooled order. First run the rank-off resource screen, then fully rank-audit
every non-rank survivor; rank-off and full shared fields must agree. Record
edges, degree, shared and strict width, exact operations, scalar additions and
multiplications, coefficient-bit profile, peak live table entries, peak live
payload bits, canonical separator rank, and the exact best balanced rank at
every width-attaining step. Rank width above 12 is censored.

The immutable baseline ceilings are:

| Resource | w3 | w4 |
|---|---:|---:|
| pooled deep width / operations | 8 / 5,986 | 12 / 72,542 |
| scalar additions | 5,506 | 71,582 |
| scalar multiplications | 9,533 | 117,815 |
| maximum coefficient bits | 7 | 9 |
| peak live table entries | 481 | 6,920 |
| peak live payload bits | 474 | 4,680 |
| maximum canonical separator rank | 8 | 18 |
| maximum width-attaining best-balanced rank | 2 | 2 |

A gadget qualifies only if the same semantic rule passes every structural,
non-rank, and rank gate at both disclosed widths. Ceilings are componentwise
gates, not a new weighted score. The reported champion among qualifiers is
selected by w4 structural score, then payload, entries, coefficient bits,
multiplications, additions, w3 score, and canonical gadget bytes.

## Custody, calls, and decisions

Protocol, source, runner receipt, and outcomes remain separate commits and
pull requests. The source PR must not invoke the registered complete command,
finish a `JFA5` cell, or score a width-three/width-four candidate. Unit tests
may exercise hard-coded formula, canonicalization, planted-gadget, and
mutation fixtures without producing a corpus outcome. After source merge, two
clean release builds must be byte-identical. A remotely visible pre-call
receipt then binds source, protocol, toolchain, runner, predecessor artifacts,
limits, and exactly two fresh output paths. Both complete calls must exit zero,
produce byte-identical artifacts/stdout, and leave stderr empty. Runs are
local and evidence is stored in Git; S3 is not used or checked.

The eventual command shape is:

```text
tensor-multiplier-synth joint-full-adder-rank-rewrite <toolchain-dir> <out-dir>
```

Frozen outcomes are:

- **ADVANCE_JOINT_FULL_ADDER:** at least one gadget qualifies at both w3 and
  w4 after the complete SAT/native census and all candidates are scored.
- **ORDER_GADGET_CORPUS_EXHAUSTED:** no candidate survives the compatibility
  or deep structural gates.
- **RESOURCE_GADGET_CORPUS_EXHAUSTED:** deep structural survivors exist but
  none passes every non-rank ceiling at both widths.
- **RANK_GADGET_CORPUS_EXHAUSTED:** non-rank survivors exist but none passes
  every unchanged rank ceiling at both widths.
- **INVALID:** any formula, model, canonicalization, native-set, truth,
  mutation, anchor, arithmetic, proof, replay, digest, or determinism control
  fails.
- **CENSORED:** a declared call, model, memory, time, proof, or rank-width cap
  prevents completion; this is not negative evidence.

A negative result closes only `JFA5` under the frozen two-stage order screen.
It does not close larger/recomputed gadgets, every Boolean multiplier, or all
orders. A positive result still requires a width-independent construction and
proof, untouched w5 scaling, and complete modular arithmetic, relation
collection, filtering, sparse linear algebra, witness recovery, and target
descent accounting against matched index calculus and rho. If this corpus is
exhausted, the next independent lead is the support-selector SAT relation
oracle rather than a third post-hoc suffix relocation.

## Artifact contract

The complete run writes only inside the caller-supplied empty directory:

- `report.json` and a compact `summary.json`;
- per-K base/final CNFs, manifests, final DRAT proofs, checker reports, solver
  captures, and cumulative blocker digests;
- sorted `sat-gadgets.json` and `native-gadgets.json` with identical aggregate
  digest;
- normalized candidate identities and all compatibility/deep score rows;
- exact resource/rank records for every admitted survivor;
- baseline, predecessor, planted, and mutation artifacts; and
- a complete SHA-256 manifest.

Large textual evidence may be stored as deterministic lossless zstd files in
Git, with raw sizes and reconstruction hashes recorded. No timing value is a
performance claim. `[pcc:unverified]`
