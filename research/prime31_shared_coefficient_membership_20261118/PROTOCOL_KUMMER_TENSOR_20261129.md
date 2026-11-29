# Prime31 exact Kummer-state elimination and decision-diagram ladder

Frozen 2026-11-29 before implementation, support construction, topology
selection, or any new timing. This is a local, Git-only experiment. It does
not use S3/AWS object storage. Every prospective result is
`[pcc:unverified]` unless a later independent verdict establishes otherwise.

## Question and claim boundary

The balanced Kummer/S3 Boolean encoding reduced the Prime31 B2 formula to
about 35% of the matched full-coordinate variables and clauses, but introduced
six existential 32-bit internal states. All six frozen B2 solver rows timed
out. The next materially distinct candidate eliminates those states exactly
as finite-domain messages instead of bit-blasting them.

The falsifiable hypothesis is:

> Reachable Kummer-state messages or their exact decision diagrams compress
> enough that state elimination has lower-than-fourth-power growth, or a
> fully charged constant-factor win, against generic signed 4+4
> meet-in-the-middle on the same public relation family.

The experiment can reject only the named explicit sparse-message and ordered
decision-diagram implementations on the frozen ladder and caps. A fourth-power
message is an architecture-specific obstruction: any implementation that
materializes every message entry must touch at least that many entries. It is
not a lower bound on SAT, unrestricted branching programs, implicit algebraic
contraction, or prime-field index calculus.

## Sources checked before choosing the experiment

- Semaev, *Summation polynomials and the discrete logarithm problem on
  elliptic curves* (IACR ePrint 2004/031), especially Theorem 1. It gives the
  exact signed-sum semantics, symmetry, and degree two in each input of the
  third summation polynomial.
- Bryant, *Graph-Based Algorithms for Boolean Function Manipulation*, IEEE TC
  35(8), 1986. Reduced ordered diagrams share identical residual functions,
  but their size depends on variable order and is exponential in the worst
  case. Final diagram size therefore cannot stand in for compilation work.
- Dechter, *Bucket elimination: A unifying framework for probabilistic
  inference*, UAI 1996 / Artificial Intelligence 113 (1999). Exact variable
  elimination is exponential in induced width and depends on variable-domain
  sizes; a tree-shaped factor graph does not make a field-sized separator
  free.
- Markov and Shi, *Simulating quantum computation by contracting tensor
  networks*, SIAM J. Comput. 38(3), 2008, arXiv:quant-ph/0511069. Contraction
  order controls the largest intermediate tensor; this protocol measures the
  actual sparse intermediate support as well as the graph-width proxy.
- Repository
  `research/tensor_boolean_breakthrough_20261031/SEMANTIC_RANK_BOUND.md`.
  The final selector relation is expected to have very low semantic rank and
  few solutions. That can make a completed relation BDD tiny without making
  construction cheap, so this experiment measures the half-sum function and
  all construction work instead.
- Repository `research/tensor_exact_audit_20261129/REPORT.md`. Its integral
  crossing recurrence is a separate conditional arbitrary-ring route. The
  present experiment neither verifies nor rejects that recurrence.
- Repository `PROTOCOL_KUMMER_SAT_20261129.md`, its two amendments, source, and
  closeout evidence. They supply the canonical typed relation, exact local
  Kummer semantics, exhaustive controls, and the observed hidden-state
  obstruction. Stopped SAT, RR9/F4, RR5/B677, and sector-matrix rows are not
  rerun here.

The mandatory research-KB service and repository wrapper were unavailable in
this runtime (`research-kb: no executable found`). This recorded source review
is the fallback; failed retrieval is not evidence that no other work exists.

## Frozen relation family and seeds

- Prime31 curve, subgroup, generator, eight weights, canonical base prefixes,
  relation schema, and natural panel stream are exactly those in the Kummer
  SAT protocol.
- Development base sizes: `B = 2, 3, 4, 6, 8`.
- Held-out base sizes: `B = 12, 16, 31`. No held-out support, topology, diagram,
  or timing may be inspected before the development decision and topology
  amendment are committed.
- At every size query natural target `00` and the lowest planted index in
  `0..7` whose exact affine sum is finite. This deterministic rule retains
  invalid planted candidates and exports no planted word to the candidate.
- The existing natural-panel SplitMix64 seed is
  `0x7738423442383231`. There are no newly sampled curve points or solver
  seeds. The complete seed/source manifest is
  `kummer-tensor-seeds-v1.json`.

## Canonical finite-domain semantics

Let `K(E)=E(F_p)/{+1,-1}` contain the identity and one class per finite
abscissa. For a set of slot indices `S`, define `Reach(S)` as the Kummer
classes reached by choosing one public point from every slot in `S`, assigning
independent signs, and summing. For disjoint nonempty `A,C`,

```text
Reach(A union C) = union_{u in Reach(A), v in Reach(C)} AddK(u,v),
```

where `AddK` is the five-case relation frozen in the SAT protocol. A local
pair has at most two output classes. For a singleton slot, signs identify in
the quotient, so its message contains at most `B` states. Consequently a
two-slot message has at most `2 B^2` states and a four-slot message at most
`8 B^4` states. The latter is only an upper bound; the experiment tests
whether actual support is materially smaller.

Every sparse message is a sorted set keyed by `(infinity,x)`. The candidate
also retains the lexicographically first selector predecessor for replay.
Counts and witnesses are metadata and may not alter support construction.
At the root, symmetry of the Kummer relation permits iterating the smaller
half message, computing at most two classes compatible with the public target,
and probing the other message. A Cartesian root product is forbidden.

For every merge record child entries, child-pair probes, local outputs,
duplicate outputs, unique parent entries, predecessor bytes, sorting/hash
work, field/group operations where instrumented, wall/CPU time, and peak RSS.
Exact integer counters are primary; wall time is descriptive unless a later
matched timing protocol is filed.

## Automatic topology and rewrite search

The development program searches every balanced 4+4 split of the eight
labeled slots and every rooted binary merge tree inside both halves. There are
`35 * 15 * 15 = 7,875` such topologies. `Reach(S)` is semantic and therefore
independent of its construction tree; dynamic programming scores a tree by
the sum of `|Reach(A)| |Reach(C)|` child-pair probes at all non-root merges,
plus the smaller root-message size for target compatibility lookup.

The search itself is charged: record every subset message built, entry, probe,
byte, and elapsed resource. After B2--B8, choose one topology by the frozen
tuple

```text
(B8 selected-execution probes,
 B6 selected-execution probes,
 B4 selected-execution probes,
 canonical topology string).
```

Commit a machine-readable amendment naming that topology and source hashes
before opening B12. Held-out runs execute only that topology. Report both
selected execution and cold setup including the development search; never
substitute the uncharged selected cost for cold one-target cost.

## Ordered decision-diagram arm

For each four-slot half, compile the signed alphabet of size `2B` per slot into
a reduced ordered multi-terminal decision diagram whose terminal is the
resulting Kummer class. The candidate memoizes equal `(level, affine-prefix-
sum)` states and hash-conses nodes with identical ordered child-ID vectors.
This is a canonical representation for a fixed slot order. The compiler may
therefore avoid repeated suffix work when prefix sums collide; every transition
it actually evaluates is charged.

On development sizes, exhaust all 24 slot orders in each selected half. Choose
the order by `(B8 transition evaluations, B8 edges, B8 nodes, B6 transition
evaluations, canonical order)` and bind it in the same amendment as the
contraction topology. Held-out runs use only that order. Record nodes and edges
by level, terminal count, memo hits, unique prefix states, unique child vectors,
full-tree entries, transition evaluations, operation counters, bytes, wall/CPU,
and RSS. An independent complete `(2B)^4` enumeration must agree on every
terminal on development sizes; its work is charged to the control, not silently
to the candidate. A tiny final diagram is not a pass when candidate compilation
still remains fourth-power.

## Matched generic 4+4 control

For the selected split, enumerate all `(2B)^4` signed affine words per half,
store exact group sums with lexicographically first witnesses, and query the
same public targets by hash lookup. Record generated words, distinct affine
states, duplicates, point additions, bytes, wall/CPU, RSS, witness extraction,
and replay. Projecting this table through `P -> {P,-P}` must equal the
candidate Kummer message exactly. This is both the truth control and the
generic-decomposition baseline.

Setup is reported once as measured and also charged once per cold target.
Shared 64-target and 1,024-target amortizations may be derived only from the
same retained setup; they cannot replace cold accounting.

## Correctness and mutation gates

Before development data:

1. Retain every existing local Kummer, toy B2, semantic-prefix, sign-recovery,
   mutation, ordinate-independence, and strict-rendering test.
2. On `y^2=x^3+2x+3` over Mersenne primes 7, 31, and 127, compare every
   canonical local Kummer triple with independent affine lifting, including
   identity and cancellation.
3. On deterministic B2 eight-slot fixtures over those fields, compare every
   selector word and every sign vector with tree messages and affine replay.
4. For every development subset, compare the sparse Kummer message with the
   sign-quotiented independent affine enumeration.
5. Exhaustively verify root symmetry: `t in AddK(u,v)` iff
   `v in AddK(u,t)` for every toy class triple.
6. Reject a deleted message entry, altered abscissa, altered infinity flag,
   changed target, changed slot point, omitted predecessor, and invalid final
   sign replay.
7. Rebuild one B4 message and one decision diagram in a fresh process; exact
   serialized bytes and counters must agree.

Any mismatch stops all measurements and is retained as an implementation
failure. A candidate witness is accepted only after independent affine replay
to the exact public target.

## Metrics and decisions

For each half and size report:

- all internal message sizes and `message_entries / B^k` at subtree size `k`;
- exact construction probes and outputs, peak live entries/bytes, and integer
  precision growth;
- local log-log exponents between adjacent sizes for four-slot support,
  candidate work, DD nodes/edges/transitions, generic words, wall, and RSS;
- Kummer-domain occupancy, so field saturation cannot masquerade as
  compression;
- candidate/generic exact-work, memory, and wall ratios;
- every target label, extracted indices/signs, masks tested, and replay result.

The structural continuation gate passes only if both held-out intervals
`12 -> 16` and `16 -> 31` have local exponent below `3.75` for four-slot
message entries and candidate construction probes, while each endpoint uses
less than `1/32` of the available Kummer classes. The DD gate applies the same
test to edges and candidate transition evaluations. The margin is a finite continuation
threshold, not an asymptotic theorem.

A constant-factor stage lead is retained separately if, at both B16 and B31,
the candidate uses at most half the generic cold peak bytes and at most half
the calibrated field-operation equivalent, with all witnesses replayed. A
wall-time speed claim requires a later interleaved A/A and A/B timing protocol;
this first ladder cannot make it.

If neither structural nor constant-factor gate passes, the explicit sparse
tensor/ordered-DD lead is exhausted under this protocol. If either passes,
the next experiment must independently replay the held-out records and insert
the oracle—including misses, setup, witness recovery, relation yield, sparse
linear algebra, and cold/amortized costs—into the complete index-calculus
model before any broader claim.

## Resources, order, and custody

- Build and test first. Run development sizes in increasing order, then commit
  the topology/order amendment. Run held-out sizes in increasing order.
- Each development or held-out process has one thread, 600 seconds wall, and
  8 GiB virtual memory. No same-row retry, cap raise, seed change, or topology
  change is authorized.
- One timeout or OOM stops only that arm at that size and above; completed
  controls remain valid. Unknown is never converted to a negative theorem.
- Source, protocols, manifests, compact raw JSON, resource records, hashes,
  replay receipts, failed rows, and reports are committed to Git. No S3/AWS
  checkpoint, migration, or custody dependency is part of this experiment.

