# Complete-RCB weighted-selector SAT discriminator

Status: prospective and outcome-free for every selection it governs. The base
was frozen before implementation on 2026-12-08; the curve correction was frozen
before source execution, and the structural-relation completion after the
already pinned Prime31 size sub-gate but before any small-field topology score,
holdout score or solver call on 2026-12-09. All proposed effects are
`[pcc:unverified]`.

`CONTROL_CURVE_AMENDMENT.md` has precedence for the small-field structural and
correctness fixtures. It replaces the inadmissible even-order `a=2,b=3` toy
curves with deterministically selected prime-order curves; no target, candidate
or solver output informed that correction. Every other protocol field remains
frozen.

`STRUCTURAL_FIXTURE_AMENDMENT.md` then has precedence for the previously omitted
B, domain and target fields at structural widths 5, 7, 13, 17 and 19. It fixes
canonical B4 weighted relations and relation digests without changing any curve,
Prime31 row, split or gate.

## 1. Question and falsifiable hypotheses

Can a branch-free complete projective addition network, selected without solver
feedback, make the exact eight-slot Prime31 weighted-selector predicate small
enough for SAT/XOR reasoning to progress beyond the prior B4 stop and exhibit
work growth below the generic `B^4` four-plus-four frontier?

- **H0 (no useful change):** complete-RCB lowering and topology search do not
  pass the static gate, do not complete the correctness controls, or retain the
  prior timeout/OOM behavior and a `B^4`-or-worse work trend.
- **H1 (engineering lead):** at least one frozen RCB network keeps exactly the
  selector/sign semantic inputs, passes every equivalence and mutation control,
  materially lowers the preregistered static tuple, completes the solver ladder
  and has held-out work growth below `B^4`. [pcc:unverified]

Passing H1 is not an index-calculus result. It opens a separate arbitrary-width
proof obligation and only then a complete relation-collection and linear-
algebra cost experiment.

## 2. Evidence boundary and why this is the next discriminator

The merged weighted-selector campaign used a functionally derived Boolean
circuit, not a table oracle. On its B4 planted control it emitted 860,856
variables, 451,861 AND gates, 408,971 XOR gates, 1,355,646 XNF ordinary clauses,
408,971 XOR rows and 24 semantic bits. Its EC layer charged 151 field
multiplications, 670 additions, 29 zero tests, 140 word muxes, seven mixed
additions and seven doublings. CryptoMiniSat, CaDiCaL and the native solver all
stopped at B4 under the frozen caps; one native XNF row exhausted memory.
Those are archived producer-side records, not new measurements.

Two adjacent routes explain the required design constraints:

- Kummer/S3 SAT cut the formula to roughly 35% of the full-coordinate size but
  introduced six existential 31-bit states: 200 semantic bits at B2 instead of
  16. Every selected B2 solver row timed out. A successor must not add such
  unconstrained internal states.
- The explicit Kummer tensor recovered rank 31 and 1,024 targets, but its
  materialized `Theta(B^4)` setup lost to cohort-tuned shared BSGS by 400.32x,
  37.34x and 9.65x work at 1, 64 and 1,024 targets. A successor must not hide a
  half table behind preprocessing.

The RCB candidate changes the addition formula and global parenthesization while
retaining the old selector muxes, canonical Mersenne field circuit and functional
internal wires. It therefore tests a narrower mechanism than unrestricted SAT
and a different mechanism from the bounded multiplier rewrites closed in PR
#7387. No novelty or asymptotic claim is made.

## 3. Source and formula pins

The protocol base is merge commit
`2915336f0a5c2a1fce995c81497534493455ec4f`. The canonical selector source
entered through PR #4692, merge commit
`291f61ee7036f0885511311428c331845e29ba29`.

Pinned source-byte SHA-256 values at the protocol base:

| Object | SHA-256 |
|---|---|
| `native/src/algebra.rs` | `fb21c12ad2bc4c46f1d4f184cb0d38c900696397b15da01dea75d5d2b20b7aae` |
| `native/src/ir.rs` | `b4c727b57c5a055cdb6c3302f3dac7b66ba7073ba00fa55e232a88b985375915` |
| `native/src/circuit.rs` | `9186b228f11cc78876e37ebd457dde99c24b8be1a947257ef781b7ca674caa96` |
| `native/src/panel.rs` | `e3330d76b51716372e731377297db29606ee16d0767b411be22f0f7c3f5f76c7` |
| archived B4 planted relation file | `f6aeba660661484ed85a676fe9f766afc30e81f523780c902ba54792f8033368` |
| archived B4 planted XNF metadata | `02d3689a4cb174fe05e085733c2c64a751d6de661563175057729a4ff206a8f8` |
| archived B4 planted XNF | `7b4533e85eec9303986b0cef9124547859ce75a20b3d4430d9031e0459c5c553` |
| archived B4 planted CNF | `9be297b768f2a7f9d904d23d35774df2053b335ef59fc5038f532bc39b7ea561` |

The baseline's serialized relation digest inside its metadata is
`001b7f97c22046bfe62d5785b4737d19191d7e8c5fcf588978d8dc336b0219f3`;
it is distinct from the JSON file-byte digest above.

The candidate must parse these exact EFD catalogue programs:

| Formula | Assumptions | Program SHA-256 | Source-record SHA-256 |
|---|---|---|---|
| `shortw/projective/addition/madd-2015-rcb` | `Z2=1`, `b3=3b` | `4ba5ac202b416fac73e705d194092f8176d9d71c6d9184ec3020b9897694588d` | `fdf88558ff977e45892c9ad782080ba2b06179c13c9062cb727242c177976084` |
| `shortw/projective/addition/add-2015-rcb` | `b3=3b` | `35346d824e10e7e8be32fdf0f6746c8eb03841c7eddc01fbf3ce149af97e0971` | `66060c48bfe4553e82cf34eb69264d74127c55aa4a47cc7e651810766bf7cef0` |

The catalogue Git blob is
`70225a1b56300a13d523e53f5fc325882a3ea45f`. Re-emitting either parsed
program must be byte-identical to its pinned `program.text`; hand-transcribed
formula code is not an admitted source.

## 4. One canonical typed predicate

The semantic object remains `prime31.selector-relation/v1`:

1. short-Weierstrass `E: y^2=x^3+a*x+b` over `F_p`;
2. public finite target `Q`;
3. eight ordered public affine point domains `S_0,...,S_7`, each of size `B`;
4. one unknown in-range index `i_j` and one unknown sign `s_j` per slot; and
5. `sum_j (-1)^(s_j) S_j[i_j] = Q`.

Prime31 constants are:

```text
p = 2147483647
a = 847514846
b = 2087444724
n = 2147446831
cofactor = 1
G = (625037715, 2100627251)
weights = [1,3,5,7,11,13,17,19]
```

Semantic input count is exactly
`8 * (ceil(log2(B)) + 1)`, with explicit rejection of out-of-range indices.
All other wires are functional outputs of selectors or gates. The candidate
must expose no optional projective coordinates or internal states as solver
inputs.

Forbidden candidate inputs and counters, each required to remain zero:

- secret target scalar;
- planted indices or signs;
- pair-table or half-table entries;
- complete selector-assignment enumeration;
- grader labels, multiplicities or records after public target extraction;
- target-specific topology, contraction order or solver advice; and
- precomputed point sums beyond the eight listed public slot domains.

The historical RR9 lowering has a different type: one common monic x-support
polynomial and a coefficient/remainder tower. Weighted slots have different x
supports, so RR9 must reject this IR. Its archived F4 row is context only and
is not scored as a competing backend for this predicate.

## 5. Candidate network corpus

All candidates share the old canonical q-bit Mersenne words, all-ones
rejection, end-around addition, carry-save multiplication, folding, functional
Tseitin gates, selector muxes and sign handling.

The corpus is:

1. **`JAC-SEQ-V1` baseline.** Reuse the pinned `BooleanEncoding` unchanged.
   B4 planted relation, metadata, CNF and XNF must match every digest in
   section 3 before any candidate comparison.
2. **`RCB-SEQ-MADD`.** The left-associated tree over leaves 0 through 7,
   using seven exact mixed RCB additions.
3. **`RCB-TREE-000` through `RCB-TREE-428`.** Enumerate recursively every
   leaf-order-preserving full binary tree over intervals `[0,8)`, splitting an
   interval at every interior position. The count must be Catalan(7) = 429 and
   the canonical text digest list must be deterministic.

Affine selected leaves are homogeneous `(x, +/-y, 1)`. At each internal node:

- if either child is a leaf, orient the non-leaf as operand 1 and the affine
  leaf as operand 2, then use the pinned mixed formula;
- if both children are leaves, preserve left/right order and use the mixed
  formula; and
- if neither child is a leaf, preserve left/right order and use the pinned
  full formula.

The only admitted rewrites are the topology, that deterministic commutative
operand orientation, literal interning, common-subexpression elimination and
the old constant-fold rules. The operation order inside each EFD program is
fixed. No solver simplifier, learned clause, label, target result or manual
formula rearrangement may influence corpus selection.

Infinity is `(0:1:0)`. Intermediate cancellation is allowed because the
formula is complete under its pinned assumptions. Since `Q` is finite, final
acceptance asserts `Z != 0`, `X = q_x*Z` and `Y = q_y*Z`; Jacobian powers of
`Z` are a wrong-coordinate mutation.

## 6. Automatic graph and contraction-order search

Each candidate emits two typed graphs:

- an arithmetic DAG with word operations as vertices and data dependencies as
  edges; and
- a Boolean factor hypergraph with one Boolean variable per wire and one
  factor scope per functional AND/XOR gate or assertion.

For every graph record vertices, hyperedges, ordinary edges after primalization,
maximum degree, semantic inputs, functional wires, field operations by type,
word muxes, AND/XOR gates, assertions, variables, ordinary CNF clauses and XNF
ordinary clauses/XOR rows. `precision_growth_bits` is zero for exact Boolean
execution; any nonzero or floating calculation is a protocol failure.

Contraction orders are generated automatically by four deterministic searches:
reverse topological, minimum degree, minimum fill and MCS-M. Ties use
`(primary score, secondary score, canonical wire id)`. For each order record:

- induced-width upper bound and minor-min-width lower bound;
- maximum live boundary bits;
- maximum GF(2) rank of the bipartite adjacency matrix across every prefix cut;
- peak intermediate entries as `log2(entries)` and peak payload bytes;
- exact factor-table operations when peak entries are at most `2^26`; and
- a censored marker, never a fabricated operation count, above that ceiling.

The table-accounting implementation is locked before its first result by
reusing the repository's existing exact bucket-elimination counter. Each
initial factor of arity `a` contributes `2^a` table operations. Immediately
before eliminating a variable of current primal degree `d`, its elimination
table contributes `2^(d+1)` operations; the ordinary fill clique is then
inserted. Peak entries are the maximum of those initial and elimination-table
sizes. Payload is the logical dense Boolean payload at one byte per entry, not
allocator overhead, simultaneous live-table memory or an RSS claim. Peak
entries and payload remain exact decimal integers at every width. If the peak
exponent exceeds 26, the exact-operation field is null and the censor flag is
true even though the structural peak remains exactly reported. This fixes the
meaning of the previously named metrics; it does not add a new selection key.

The best order for one network minimizes
`(induced width, live boundary, cut rank, peak log2 entries, exact-table-op
censor flag, exact table operations, order digest)`.

Topology selection sees only the development structural suite: bit widths
5, 7, 13 and 31. The first three use the structural amendment's complete B4
planted-00 public relations on prime-order curves `(p,a,b,n)` =
`(31,1,3,41)`, `(127,1,7,109)` and `(8191,1,5,8053)`; width 31 uses the
unchanged Prime31 B4 planted-00 and natural-00 relations. It never sees a solver
outcome. Widths 17 and 19 remain structural holdouts using the amendment's
complete B4 planted-00 relations on `(131071,1,25,131101)` and
`(524287,1,9,524369)`.

After removing candidates dominated in every structural component, retain:

- `JAC-SEQ-V1` regardless of score;
- `RCB-SEQ-MADD` regardless of score; and
- the first two distinct non-sequential RCB trees minimizing
  `(induced width, live boundary, cut rank, peak log2 entries, exact table
  operations or u128::MAX if censored, Boolean variables, ordinary CNF clauses,
  AND+XOR gates, topology digest)` over the development suite.

If fewer than two non-sequential trees survive, retain all that survive. No
candidate may be added after solver results.

### Static advance gate

No SAT process starts unless at least one retained RCB candidate:

1. has the exact baseline semantic-input count and zero forbidden counters;
2. uses no more than 70% of both baseline B4 Boolean variables and ordinary
   CNF clauses;
3. has no larger best-order induced-width upper bound on any development width;
4. passes both structural holdout widths without being dominated by the
   baseline on all of width, boundary, cut rank, variables and clauses; and
5. regenerates byte-identically in two clean release builds.

Failure closes this candidate family as `STATIC_GATE_REJECTED`; it does not
state a lower bound on SAT, RCB formulas or index calculus.

## 7. Correctness and sabotage controls

All controls precede solver execution:

1. Re-run exhaustive canonical addition and multiplication for all `31^2`
   field pairs and the pinned 128 historical F127 field samples.
2. Replay the amendment's original-fixture counterexample, verify every bounded
   point-count/factorization row, then on `y^2=x^3+x+3` over F31 and
   `y^2=x^3+x+7` over F127 evaluate every curve-point pair, including identity,
   `P=P`, `P=-P`, both identity positions and every cancellation, through the
   independent affine group law, parsed EFD full formula and parsed EFD mixed
   formula when `Z2=1`.
3. For F31 B1, evaluate every sign assignment. For F31 B2, evaluate every one
   of `2^16` index/sign assignments through every one of the 429 topologies and
   compare with independent affine arithmetic.
4. For F127 B2, check 4,096 preregistered assignments from
   `seed-manifest.json` through every topology.
5. Require all topologies to produce the same homogeneous group element, with
   cross-products used for projective equality and no inversion in the
   candidate.
6. Re-evaluate every Boolean gate from decoded semantic inputs. Decode every
   accepted solver model and replay it with independent affine arithmetic.

The fixed negative-mutation corpus is:

| ID | Mutation |
|---|---|
| M01 | mixed-formula `Z3 = X3+Z3` becomes subtraction |
| M02 | `b3=3b` becomes `b3=2b` |
| M03 | call the mixed formula with the affine operand encoded at `Z2=2` |
| M04 | flip one selector mux branch |
| M05 | flip one sign mux branch |
| M06 | replace final `q_x` by `q_x+1` |
| M07 | omit final `Z != 0` |
| M08 | replace identity `(0:1:0)` by `(1:1:0)` |
| M09 | duplicate leaf 6 and omit leaf 7 in one topology |
| M10 | mutate one recorded contraction-order wire id without updating its digest |

Every mutation must be rejected by at least one named control and the receipt
must map mutation to rejecting test. A surviving mutation, wrong decoded model,
missed planted witness, false UNSAT, formula-assumption bypass or replay
disagreement is `INVALID_CONTROL`; no solver result from that source is
interpretable.

## 8. Public cases, seeds and isolation

The historical panel generator is reused byte-identically with weights
`[1,3,5,7,11,13,17,19]`, `PANEL_SEED = 0x7738423442383231`, state
`PANEL_SEED xor B`, 64 natural targets and the source-defined planted words.
The frozen B8 labels remain 46 positive and 18 negative with total multiplicity
115. The isolated grader may compute labels and replay witnesses but its tables,
labels and witnesses never enter a candidate process.

Selected controls are:

- B2: first finite planted case in trial order and natural-00;
- B3: first finite planted case in trial order and the lowest natural negative
  selected by the isolated grader;
- B4: planted-00 and natural-00;
- B6: the same deterministic selection rule, as an interpolation rung;
- B8: all 64 frozen natural controls plus eight finite planted controls; and
- B12/B16: one first-finite planted and one lowest natural negative per rung,
  held out until the B8 gate passes.

Candidate files contain public curve, target and point domains only. Grader and
candidate run in disjoint output directories and processes. All randomized
streams and launch schedules come from `seed-manifest.json`; no wall-clock,
PID, host entropy or language-randomized hash seed is admitted.

## 9. Solver ladder and resource stops

Pinned one-thread fresh-process backends are:

- CryptoMiniSat on the native XNF;
- CryptoMiniSat on ordinary CNF;
- CaDiCaL on ordinary CNF; and
- the repository native CDCL/XOR solver with semantic variables given the same
  disclosed priority policy for every candidate.

Backend versions, binaries, commands, libraries and formula hashes are frozen
in a separate pre-call receipt after the source PR merges. The receipt builds
twice in fresh target directories and requires byte-identical release binaries.

Stages:

1. Run retained candidates and baseline on B2 selected positive/negative rows.
2. A candidate/backend pair reaches B3 only if both B2 answers are correct,
   every model replays and all counters are present.
3. The same rule advances B3 to B4, then B4 to B6.
4. Among pairs that complete B6, choose the candidate with the lowest frozen
   section-6 static tuple, then the first backend in this fixed order:
   CryptoMiniSat XNF, CryptoMiniSat CNF, CaDiCaL CNF, native CDCL/XOR. Candidate
   and backend digests break any remaining tie. Solver wall or work counters do
   not choose the B8 pair.
5. B8 opens B12/B16 only if all 46 positive, 18 negative and eight planted
   controls agree and replay.
6. B31 remains closed until both holdout rungs complete and pass the growth
   gate. No B31 result may revise any earlier choice.

Per-process ceilings:

| Rung | Wall | Virtual memory | Threads |
|---:|---:|---:|---:|
| static/toy controls | 900 s | 16 GiB | 1 |
| B2 | 180 s | 8 GiB | 1 |
| B3 | 300 s | 12 GiB | 1 |
| B4/B6/B8 | 900 s | 16 GiB | 1 |
| B12/B16 | 1,800 s | 24 GiB | 1 |

Stop one backend/candidate after two consecutive selected-row timeouts, one OOM,
one `UNKNOWN` after the cap or any invalid control. Do not retry an unchanged
scientific row. One infrastructure retry is allowed only if the process failed
before reading the formula, and both attempts remain in evidence.

The user requested local execution and Git custody. No S3 checkpoint is part of
this protocol. Each result PR stores raw trees as deterministic `runs.tar.xz`
plus `runs.tar.xz.sha256` and `/runs/` in the local `.gitignore`; an applicable
large-file review label remains required by repository policy.

## 10. Measurements and decision rule

For every generation and solver attempt record:

- source, executable, input, formula, command and environment hashes;
- topology and contraction-order digests;
- all static graph, arithmetic and Boolean metrics from section 6;
- status, exit, wall, CPU, peak RSS, threads and caps;
- conflicts, decisions, propagations, restarts and learned-clause counters when
  exposed, using null rather than zero when absent;
- generation, parse, solve, model decode, gate re-evaluation and affine replay
  time separately; and
- every forbidden counter.

The generic comparator is `(2B)^4` ordered four-slot words per half. It is a
group-enumeration frontier, not a unit conversion for clauses or conflicts.
For each non-null solver-native work counter `W`, report adjacent slopes
`log(W_2/W_1)/log(B_2/B_1)`. Advancement requires every available counter's
maximum B8--B12--B16 slope to be strictly below 4 and no timeout-censored row.
Do not compare a raw SAT counter numerically with group additions. Wall time is
secondary and must clear the five-order A/A noise envelope before directional
interpretation.

Terminal protocol verdicts are:

- `INVALID_CONTROL`;
- `STATIC_GATE_REJECTED`;
- `SOLVER_CORPUS_EXHAUSTED` for a bounded timeout/OOM stop;
- `HELDOUT_SCALING_REJECTED`;
- `ORACLE_CANDIDATE` only when every gate through B16 passes; or
- `INCONCLUSIVE_INFRASTRUCTURE` only for a documented non-scientific blocker.

None is a universal lower bound. `ORACLE_CANDIDATE` is not a speed or ECDLP
claim. [pcc:unverified]

## 11. Family proof and complete index-calculus promotion

Only an `ORACLE_CANDIDATE` opens a new protocol with these obligations, in
order:

1. Establish for arbitrary admitted Mersenne widths that canonical bit words,
   end-around addition, carry-save multiplication and folding implement
   `F_(2^q-1)` operations.
2. Establish that the pinned RCB formulas implement the complete group law for
   every admitted curve/point state, that each tree sums all eight leaves and
   that the only semantic freedom is the selector/sign vector.
3. Check the proof artifact independently and bind it to the emitted network
   family; toy enumeration alone does not discharge this obligation.
4. Replace only the oracle in the existing complete rank-31/1,024-target
   pipeline. Charge setup, failed queries, accepted relations, witness recovery,
   duplicate filtering, rank, sparse linear algebra, target descent and final
   verification.
5. Compare cold 1-target, 64-target and 1,024-target costs and RSS against
   generic four-plus-four MITM, cohort-tuned shared BSGS and the registered
   matched rho reference on identical public targets.

The family argument therefore precedes insertion into the complete cost model;
static circuit savings or a solver witness cannot be promoted directly.

## 12. PR and execution boundaries

1. Merge this protocol and its visual review without implementation.
2. Open a separate source PR implementing generators, topology/contraction
   search, controls, graders and dry-run validation; invoke no candidate solver.
3. After source merge, open a pre-call receipt PR binding exact source,
   toolchains, two clean builds, solver binaries, paths, commands and absent
   output locations; invoke no candidate solver.
4. Only after receipt merge, open a result PR and execute the exact authorized
   calls once in their frozen order, preserving all outcomes.

Any source or protocol change after an outcome requires a new add-only attempt
with new custody; historical attempts are never overwritten.

## 13. Sources checked

Repository evidence:

- `research/prime31_shared_coefficient_membership_20261118/` protocols, source,
  selector/RR9/Kummer reports and complete Kummer IC report;
- `research/p31_frontier_revalidation_20261204/STATUS.md`;
- `src/prime_ecc/efd/catalogue.json`, `src/prime_ecc/efd/tests.rs`,
  `src/ecc/p256_point.rs` and `src/ecc/isogeny_scalar_mul.rs`; and
- PR #7387's bounded multiplier-rewrite closeout.

The shared research-KB MCP was not loaded and `scripts/research-kb status`
reported no executable. The fallback used the committed lead atlas and
repository evidence plus a filtered owner-private cryptography ledger review;
the latter returned broad term matches but no exact complete-RCB weighted-
selector SAT record. No-result search is not proof of novelty.

Primary formula provenance is Renes, Costello and Batina, *Complete addition
formulas for prime order elliptic curves*, ePrint 2015/1060, represented by the
pinned EFD source records above. The paper download endpoint returned HTTP 403
in this runtime; no statement beyond the checked repository formula records and
implementations is inferred from that failed fetch.

Conductor scope reservation is also unavailable because the executable is
absent. The open PR roster was checked manually; no existing RCB selector lane
was found. This blocker is recorded rather than treated as a successful lease.
