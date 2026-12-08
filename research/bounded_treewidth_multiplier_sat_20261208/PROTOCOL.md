# SAT synthesis of bounded-treewidth Boolean multipliers

Frozen: 2026-12-08, before implementation and before any synthesis call

Status: finite representation experiment; no outcome yet

Scope: public Boolean multiplication truth tables and toy tensor networks only

![Decision flow from synthesis to complete-cost admission](synthesis-flow.png)

## 1. Question and boundary

Can a SAT synthesizer find an exact deterministic multiplier circuit whose
strict Boolean tensor-network lowering has materially lower contraction width
than the hand-built schoolbook, Karatsuba, carry-save, Booth and split-bus
layouts already measured in this repository?

SAT is used once to search representations.  It is not used for each elliptic
curve relation.  This distinction is load-bearing: the direct Prime31
selector-SAT and projected-AllSAT representations have already stopped under
their frozen finite gates, while a reusable arithmetic representation would be
paid once and then consumed by the tensor backend.

For a `w`-bit multiplier, let:

- `W_shared` be the treewidth of the circuit's shared-signal primal graph;
- `W_strict` be the width certified for the actual BTN produced by the existing
  encoder, where every use is an ordinary edge and fan-out is a chain of
  degree-three equality vertices; and
- `W_relation(b)` be the width after a reusable multiplier family is inserted
  into the complete `b`-bit prime-field decomposition relation.

`W_shared` is a SAT search restriction, not evidence of a cheaper BTN.
Only `W_strict` can admit a finite circuit, and only `W_relation(b) < b/2` on a
proved family could cross the tree-decomposition form of the generic
square-root frontier.  No such family is assumed or claimed. `[pcc:unverified]`

## 2. Prior work and why this experiment is different

Repository evidence checked before choosing the mechanism:

- [`research/multiplication_treewidth_bounds_20261201/README.md`](../multiplication_treewidth_bounds_20261201/README.md)
  records a rigorous floor near `b/4`, a required threshold `b/2`, and measured
  layouts at or above `1.25b`; the gap is genuinely unresolved.
- [`research/karatsuba_treewidth_20261130/README.md`](../karatsuba_treewidth_20261130/README.md)
  closes local Karatsuba split/leaf variants at the tested sizes.
- [`research/p31_frontier_revalidation_20261204/STATUS.md`](../p31_frontier_revalidation_20261204/STATUS.md)
  identifies a globally different multiplication/composition network as an
  open structural door rather than another parameter sweep.
- [`research/prime_ic_elimination_20261101/RANK1_QUOTIENT_RESULT.md`](../prime_ic_elimination_20261101/RANK1_QUOTIENT_RESULT.md)
  shows that equality aliasing is useful engineering but that minimal random
  typed rewiring preserved rank; a semantic search is required.
- The repaired RR9/F4 path and exact quotient variants were also reviewed.  A
  known-positive B8 RR9/F4 instance reached 900 seconds and roughly 15.3 GiB
  without a result, while the direct quotient path was closed by relation-yield
  and complete-cost accounting.  This protocol does not retry either route.

Primary and maintained sources checked:

1. Akshima et al., *A Subexponential Time Algorithm for Elliptic Curve
   Discrete Logarithm*, v1.0, Theorem 3 and Section 4.2,
   <https://github.com/bochum-crypto/subexponential-ecdl>.  Its parsimonious
   integer multiplier uses fewer than `550(d+1)` edges and degree below
   `136(d+1)^(3/4)`; it optimizes edge count and maximum degree for the claimed
   contraction theorem, not treewidth.
2. M. Samer and H. Veith, *Encoding Treewidth into SAT*, SAT 2009,
   <https://doi.org/10.1007/978-3-642-02777-2_6>.  The publisher full text was
   inaccessible in this runtime; bibliographic metadata and the repository's
   independently implemented elimination-order checker were used, so no
   uninspected theorem detail is relied upon.
3. A. Kojevnikov, A. Kulikov and G. Yaroslavtsev, *Finding Efficient Circuits
   Using SAT-Solvers*, SAT 2009,
   <https://doi.org/10.1007/978-3-642-02777-2_5>.  The publisher full text was
   likewise inaccessible; it is a provenance pointer, not a trusted
   implementation dependency.
4. W. Haaswijk, M. Soeken, A. Mishchenko and G. De Micheli, *SAT Based Exact
   Synthesis using DAG Topology Families*, DAC 2018,
   <https://doi.org/10.1109/DAC.2018.8465888>, together with the maintained
   Percy exact-synthesis implementation vendored by
   <https://github.com/lsils/mockturtle>.  Its topology/operation/simulation
   split informs the native encoding; no C++ result is imported as evidence.
5. R. Bryant, *On the Complexity of VLSI Implementations and Graph
   Representations of Boolean Functions with Application to Integer
   Multiplication*, IEEE TC 1991,
   <https://doi.org/10.1109/12.73590>.  Its ordered/linear representation
   boundary does not prove a treewidth lower bound; this protocol therefore
   does not substitute pathwidth or OBDD evidence for treewidth.

The shared research-KB MCP was not loaded, and the repository wrapper returned
`research-kb: no executable found`.  Searches instead covered the committed
lead atlas/status files, exact identifiers above, Crossref/OpenAlex/Semantic
Scholar metadata, the Akshima authors' PDF, and maintained source code.  Lack
of a KB hit or accessible paper is not treated as novelty evidence.

## 3. Frozen circuit grammar `BTMS1`

Inputs are little-endian words `a,b in [0,2^w)`.  Outputs are the `2w` bits of
the ordinary integer product `a*b`; modular reduction is deliberately absent
from this first discriminator.  The grammar has two fixed source terminals,
`FALSE` and `TRUE`, in addition to the `2w` primary-input terminals.  Fixed
terminals are not gate slots and are included in every graph reconstruction.

For `w=1`, the circuit has one slot.  For `w>=2`, it has

```text
G(w) = 3*w*w - 2
```

topologically ordered slots.  This cap contains the registered shift/add
control: `w^2` partial-product ANDs and at most two ternary full-adder outputs
for each later row.  It is a finite grammar cap, not an asymptotic bound.

Each slot chooses one typed operation:

```text
CONST0, CONST1, NOT1, AND2, OR2, XOR2, XOR3, MAJ3
```

Every active input selects a fixed terminal, a primary input or an earlier
slot.  Commutative inputs are sorted.  Constant slots have no inputs and may
pad an otherwise smaller circuit.  Every nonconstant slot must reach a later
slot or a product output; every product bit selects exactly one fixed terminal,
primary input or slot.  Thus the `w=1` control uses its sole slot for `a_0 AND
b_0` and routes `FALSE` directly to the high product bit.  These are symmetry
and garbage restrictions within `BTMS1`, not statements about all Boolean
circuits.

The candidate JSON records every slot, selector, operation, output selector,
solver literal and canonical digest.  Decoding never executes solver-provided
code.

## 4. SAT semantics and width certificate

The native Rust emitter writes strict DIMACS CNF and a variable map.

For each constrained input assignment it encodes:

1. exactly one operation per slot;
2. exactly one source per live input port;
3. the selected gate's complete truth table;
4. exactly one source per output bit; and
5. equality with the corresponding bit of `a*b`.

The initial CEGIS set is fixed: all zero, all one, every unit vector, the two
alternating patterns and their swaps, deduplicated in lexicographic order.
After a SAT model, the independent verifier exhausts all `2^(2w)` inputs and
adds the lexicographically first failing assignment.  A SAT cell ends only on
complete truth-table agreement.  An UNSAT result on any CEGIS subset is already
a valid `BTMS1` nonexistence result for that width bound, provided its proof is
accepted.

The CNF also chooses a total elimination order and a chordal supergraph of the
shared-signal primal graph.  Original gate-scope edges imply supergraph edges;
later neighbors of each eliminated signal form a clique; and a sequential
cardinality counter limits them to `k`.  A decoded model is accepted only if
the independent verifier discards the claimed fill graph, rebuilds the actual
shared graph, and recomputes width along the decoded order as at most `k`.

The same candidate is then rebuilt through
`hashed_ecdl_tensor::encoding::Encoder`.  `Encoder::finish` creates ordinary
edges and its existing degree-three equality chains.  The canonical `BTNIR001`
snapshot must round-trip byte-for-byte.  A separately recomputed explicit
elimination order certifies `W_strict`; a heuristic number without a retained
order is not an upper-bound certificate.

## 5. Frozen cells and resource limits

Training cells are `w in {1,2,3}`.  The untouched held-out size is `w=4`.

For each `w`, establish a monotone bracket for the minimum shared width within
`BTMS1`:

| `w` | slots `G(w)` | lower endpoint | upper endpoint |
| ---: | ---: | ---: | ---: |
| 1 | 1 | 1 | 2 |
| 2 | 10 | 2 | 8 |
| 3 | 25 | 2 | 12 |
| 4 held out | 46 | 3 | 16 |

Run endpoints first, then binary search with the lower midpoint.  SAT at `k`
raises no lower bound; proof-checked UNSAT at `k` also proves UNSAT below `k`.
An adjacent proof-checked UNSAT/SAT bracket establishes the grammar-specific
minimum.  A timeout leaves the bracket open and stops larger sizes.

Per solver call:

- one thread;
- 120 seconds command wall time;
- 2 GiB address-space cap;
- no retry and no changed seed;
- at most 32 CEGIS rounds; and
- at most 16 fully correct models at the admitted shared width, blocked by the
  complete decoded circuit, to search for a better strict lowering.

The scientific caller order is `w=1`, `w=2`, `w=3`, then `w=4`.  A cell is
`SAT`, proof-checked `UNSAT`, `TIMEOUT`, `RESOURCE`, or `INVALID`; timeout and
resource outcomes are censored, never UNSAT.

The solver and proof checker source revisions, build commands, executable
hashes, versions and immutable copied executables must be committed in a
pre-call receipt before the first call.  CaDiCaL produces the model or DRAT
proof; `drat-trim` independently checks each claimed UNSAT proof.  The final
tool versions are source-custody facts, not silently chosen after outcomes.

## 6. Controls and sabotage checks

All controls run before a training cell can count:

1. The registered shift/add circuit agrees with every multiplication truth
   table for `w=1..4` after strict lowering.
2. The `w=1,k=2` formula is SAT and decodes to multiplication; `w=1,k=1` is
   proof-checked UNSAT.
3. Re-emitting a CNF and variable map is byte-identical.
4. Flipping one expected product bit makes candidate replay fail.
5. Mutating a sensitized gate truth-table entry makes replay fail; an unused
   constant slot is not an eligible mutation.
6. Deleting, duplicating or reordering one elimination-order entry makes the
   width checker fail.
7. Flipping one selected model literal changes the decoded circuit or makes
   decode/replay fail.
8. Truncating the final UNSAT proof at 25%, 50% and one byte before EOF makes
   the proof checker reject it.
9. Changing the seed domain changes the derived seed and artifact digest.
10. Canonical IR port, edge, predicate and pin mutations are rejected by the
    existing canonical parser or change the semantic digest.

The producer's verifier and the external SAT solver are not allowed to certify
each other: model semantics, circuit semantics, strict graph construction and
width recomputation are native checks over decoded data.

### Control amendment 001: essential proof boundary

Recorded 2026-12-08T07:11:15Z, after the first `w=1,k=1` attempt failed frozen
control 8 and before any repaired checker call. The original attempt remains
`INVALID_CONTROL`; it is not silently reclassified and CaDiCaL is not rerun.

Control 8 assumed that the last proof token was essential. The retained proof
disproved that assumption: `drat-trim` accepted the complete proof and the
complete-line prefix before its redundant final empty-clause line. For the
preserved proof and all future UNSAT cells, control 8 is replaced by:

1. parse the textual DRAT artifact only at complete, nonempty line boundaries;
2. require the full proof to verify and the zero-line proof not to verify;
3. binary-search the monotone accepted-prefix boundary; and
4. retain and require acceptance of the first accepted complete-line prefix
   and rejection of its immediate predecessor.

Every checker invocation must exit zero and emit exactly one explicit
`s VERIFIED` or `s NOT VERIFIED` verdict. A timeout, signal, crash, nonzero
exit or ambiguous output invalidates the control; it never counts as prefix
rejection.

### Control amendment 002: frozen checker exit adapter

Recorded 2026-12-08T07:19:18Z, after proof-control v2 stopped on its first
zero-line check and before any proof-control-v3 call. The v2 attempt remains a
second `INVALID_CONTROL` artifact. CaDiCaL was not invoked.

The frozen `drat-trim` binary emits `s VERIFIED` with exit 0 and emits
`s NOT VERIFIED` with exit 1. Amendment 001 incorrectly required exit 0 for
both semantic verdicts. Proof-control v3 admits exactly these two disjoint
pairs:

- `(exit 0, exactly VERIFIED)` is acceptance; and
- `(exit 1, exactly NOT VERIFIED)` is rejection.

Any other exit, timeout, signal, missing marker or mixed marker is invalid.
Each prefix call receipt is written before its verdict is interpreted. The
complete-line boundary algorithm, preserved formula/proof, tool hash and all
resource bounds are unchanged.

No formula, seed, solver output or solver limit changes. Quarter- and
half-prefix outcomes remain custody diagnostics for the failed attempt, but
arbitrary fractional or suffix cuts are no longer admission controls.

### Implementation amendment 003: bounded complete-circuit enumeration

Recorded 2026-12-08T07:37:50Z, after retaining the first complete
`w=2,k=8` model and before any enumeration call. The first model is worse than
the registered control, but the frozen protocol already allows up to 16 fully
correct models. The initial runner returned after one; this amendment closes
that implementation gap without changing the grammar, score or model cap.

For `w=2`, enumeration runs at `k=4`, the registered control's independently
replayed actual shared width. Every formula contains all 16 multiplication
assignments from the first call. After each verified model, one clause blocks
the complete selected circuit—gate operations, all three gate-source choices
and outputs—while excluding order, fill, simulation and cardinality
auxiliaries. Thus alternate certificates for one circuit cannot consume the
budget. Model `i` uses frozen seed fields `[w,k,0,i]`. Enumeration ends at 16
models, proof-checked exhaustion, or the first resource/invalid outcome.

No width-3 or held-out-width call is reopened: the `w=2,k=2` timeout still
blocks both. A model advances only under the original strict lexicographic
score; otherwise this representation lane stops.

### Implementation amendment 004: exact prefix reconstruction and two-call resume

Recorded 2026-12-08T08:16:50Z after the host-storage stop and before any
model-14 or model-15 solver call. Models 0 through 13, their formulas, solver
outputs, candidates, reports and blockers remain frozen. This amendment does
not change the grammar, width bound, model cap, seeds, solver options, resource
limits or stop rules.

The only admitted resume begins from the retained `IN_PROGRESS` 14-model
summary and reconstructs the complete formula from source. For every model
index 0 through 13 it must require, before invoking CaDiCaL:

1. byte equality of the reconstructed DIMACS formula and variable manifest;
2. the frozen seed and solver-output hashes;
3. a complete SAT assignment satisfying the reconstructed formula;
4. byte equality of the independently decoded candidate plus exhaustive
   16-assignment multiplication replay;
5. structural equality of the independently lowered strict report;
6. the unique 44-negative-literal complete-circuit blocker, with exact selected
   names and blocker digest; and
7. the recorded hash and size of each compressed SAT trace.

The infrastructure receipt must say that model 14 was never called, and no
model-14 or model-15 directory may exist in the prior campaign. The resume
pre-call manifest binds the prior enumeration, infrastructure-stop, trace-
custody and pre-call hashes, the prefix-verification report, current source and
runner, tools, seeds and reconstructed model-14 formula. It may then make only
the untouched calls with seed fields `[2,4,0,14]` and `[2,4,0,15]`.

The dry prefix verifier exposed one legacy serialization defect: the stored
`strict_log2_table_operations` can vary by one floating-point ULP because the
same exact sum of powers of two was accumulated in hash-dependent factor
order. All graph structure, orders and canonical bytes remained identical.
The frozen score says **exact table operations**, so amendment 004 computes
that integer in `u128` directly from the factor arities and explicit order and
uses the integer in the comparator. A legacy report is admitted only when
every other field is equal and both its stored log and the reconstructed log
are within two ULP of `log2` of that exact integer. Exact integer scores are
written in the resume verification and per-new-model sidecars. This repair
removes a nondeterministic representation of the already frozen metric; it
does not introduce a new objective or candidate-dependent tolerance.

## 7. Recorded invariants and score

Every retained candidate records:

- gate slots by type and live count;
- shared signals, strict BTN vertices/edges, interface edges, maximum degree
  and predicate arities;
- `W_shared` and its explicit order;
- strict lower bound, `W_strict` upper bound and its explicit order;
- exact elimination table-operation count and peak table entries for `w<=3`;
- conservative versions of those two quantities for `w=4` if exact
  contraction exceeds the cap;
- exact flattening rank across every separator induced by the retained strict
  order when both sides have at most 20 free/interface bits;
- count precision in bits at every exact contraction step;
- CNF variables/clauses, CEGIS rounds, conflicts, decisions, propagations,
  CPU, command wall and peak RSS; and
- all failed models, proof-check failures and censoring reasons.

The structural lexicographic score is

```text
(W_strict, log2 exact table operations, strict edges,
 maximum degree, live nonconstant gates, candidate digest)
```

Wall time is diagnostic and never breaks a structural tie.

## 8. Held-out and decision rules

The grammar, emitter, verifier, score and all controls freeze on `w<=3`.
No code or parameter may be tuned after opening the `w=4` pre-call manifest.

Let `U_w` be the best verified strict upper bound among the at most 16 models,
and `B_w` the same metric for the registered shift/add control.

- **Finite structural advance:** all cells through `w=4` complete, all
  controls pass, `U_w <= B_w` for every `w=2..4`, and `U_4 <= B_4-2`.
- **Family follow-up allowed:** finite advance holds,
  `U_4/B_4 <= 0.8`, `U_4-U_3 <= 1`, and a mechanically extracted recurring
  topology/rewrite exists across `w=2..4`.  That topology must be frozen in a
  successor protocol before constructing `w=5`.
- **Representation stop:** the held-out circuit is not strictly better, any
  correctness/control fails, or the shared-width SAT abstraction improves
  while `W_strict` does not.
- **Open/censored:** a required cell times out, exhausts memory or lacks an
  accepted proof.  This neither advances nor disproves the grammar.

Even a finite structural advance is not a multiplier-family or
index-calculus result.  A family claim additionally requires:

1. a parametric construction for arbitrary `w`;
2. a written invariant proving exact multiplication, unique witnesses, edge
   growth and an explicit strict-width bound;
3. feasible Lean formalization of the structural implication, or a named
   formalization blocker;
4. untouched `w=5` and larger scaling checks; and
5. insertion into the complete modular arithmetic and relation network.

Only after those steps is `W_relation(b)` compared with `b/2`, with setup,
contraction operations, precision growth, memory, relation yield, witness
recovery, relation rank, linear algebra and target descent all charged.  The
existing native decomposition, best index-calculus pipeline and matched rho
remain the later complete-cost references.  A tiny circuit is never promoted
by extrapolation alone.

## 9. Outcome matrix

| Observation                    | Supported reading                         | Next action                     |
|--------------------------------|-------------------------------------------|---------------------------------|
| Proof-checked UNSAT at `k` | no `BTMS1` circuit within that finite cell | raise `k` according to the bracket; do not generalize |
| SAT, exhaustive semantics fail | encoder/decoder defect | invalidate cell and repair before any continuation |
| shared width falls, strict width does not | hyperedge/fan-out abstraction artifact | stop this representation |
| strict finite advance, held-out fails | tuned tiny circuit | retain negative held-out outcome |
| strict finite advance, no recurring topology | isolated finite result | do not run larger sizes |
| recurring topology survives held-out | family hypothesis only | freeze and prove successor family |
| proved family but complete relation stays `>= b/2` | multiplier improvement without target exponent crossing | record component result and stop the exponent claim |
| proved family and complete relation `< b/2` | candidate for full cost experiment | preregister complete pipeline comparison |

## 10. Custody and prohibited shortcuts

- Public exhaustive truth tables only; no secret scalar, planted hidden
  topology or target-dependent advice.
- No S3 call: source, manifests, compact CNFs, models, proofs, receipts and
  reports stay in Git as requested.  A proof that exceeds the repository size
  limit censors the cell rather than moving it to an undisclosed local path.
- No benchmark or leaderboard row is created by structural counts alone.
- No `PCC-*` claim is minted: this protocol has no coordinate-input ECDLP
  evaluator and makes no complete solve or speed statement.
- Every protocol deviation is additive, timestamped and committed before the
  affected call.  Frozen evidence is never overwritten.
