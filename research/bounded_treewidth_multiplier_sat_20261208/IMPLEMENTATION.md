# BTMS1 implementation binding

Recorded: 2026-12-08T06:43:05Z, before the first external SAT-solver call.

This note resolves representation details left implicit by the frozen protocol.
It does not change a cell, score, resource bound, held-out rule or stop rule.

## Source and assignment order

Shared signals have this stable order:

1. `FALSE` and `TRUE`;
2. little-endian `a_0..a_(w-1)` then `b_0..b_(w-1)`; and
3. gate outputs in slot order.

Packed exhaustive assignments use `a | (b << w)`. The initial CEGIS set is the
sorted, deduplicated union of all-zero, all-one, every unit vector, and the four
operand pairs `(0101...,1010...)`, its swap, and the two equal-pattern pairs.
The native `initial` command emits the exact integer list for review.

The two fixed terminals become unary constant predicates in the strict BTN.
They are therefore actual shared signals in both graph reconstructions, not
hardcoded bits that disappear during lowering. All `2w` primary inputs and all
`2w` selected outputs are marked as ordered strict-network interfaces.

## Formula binding

`tensor-multiplier-synth` emits plain DIMACS and a separate ordered variable
map. Pairwise exactly-one clauses bind operations, gate sources and output
sources. Inactive gate ports select `FALSE`; commutative source identifiers are
nondecreasing; every nonconstant gate is referenced later or by an output.

For each CEGIS assignment, source multiplexers feed complete selected-gate
truth tables and every selected output is equated with the corresponding
integer-product bit. No solver-provided evaluator is executed.

The width part contains:

- one orientation variable per signal pair, with both directed triangle cycles
  forbidden;
- one chordal-supergraph edge per pair;
- selected gate scopes implying original graph edges;
- later-neighbour clique closure for every possible eliminated signal; and
- a deterministic sequential at-most-`k` counter for each later-neighbour set.

The decoder ignores the claimed fill graph. It reconstructs the typed circuit,
rebuilds the actual shared graph, and calls the independent explicit-order
width checker. Strict lowering then uses the existing `Encoder::finish`
ordinary-edge/equality-tree path and a `BTNIR001` byte round trip.

The seed manifest's first eight digest bytes are decoded little-endian as
`raw_u64`. CaDiCaL's admitted range is `0..2,000,000,000`, so its adapter is
frozen as `1 + (raw_u64 mod 2,000,000,000)`. The native derivation is pinned by
an independently computed test vector before the first solver call.

The first `w=1,k=1` attempt falsified the suffix assumption above: the final
empty-clause line was redundant, and `drat-trim` already derived a conflict
from the preceding line. That attempt remains `INVALID_CONTROL`.

Proof-control v2 was recorded at 2026-12-08T07:11:15Z, before any repaired
checker call. It parses the textual DRAT artifact at complete-line boundaries,
requires the full proof to verify and the zero-line proof not to verify, then
binary-searches the monotone checker transition. The first accepted complete
prefix and its immediately preceding rejected prefix are both retained. This
tests an observed essential boundary instead of assuming an arbitrary suffix
is essential. It applies to the preserved proof without rerunning CaDiCaL and
to every future UNSAT cell. Every prefix call must exit zero and emit exactly
one explicit verified/not-verified verdict; process failures are invalid, not
negative controls.

The first v2 application stopped before its full-proof check because frozen
`drat-trim` uses exit 1—not exit 0—for its explicit `s NOT VERIFIED` verdict.
That output is retained as a second invalid attempt. Proof-control v3 was
recorded at 2026-12-08T07:19:18Z before reuse. It binds `(0, VERIFIED)` and
`(1, NOT VERIFIED)` as the only accepted adapter outcomes and writes every
call receipt before interpreting the verdict. All other process/verdict pairs
remain invalid. The boundary search itself is unchanged.

The first complete `w=2,k=8` model exposed that `solve-cell` returned before
the protocol's predeclared 16-model strict-score search. Enumeration support
was recorded at 2026-12-08T07:37:50Z before any enumeration solver call. The
new command starts with the complete multiplication truth table, uses the
registered control's independently verified shared width 4, and blocks only
the complete selected circuit: every gate operation, all three gate-source
selectors and every output selector. It deliberately excludes elimination
order, fill, simulation and cardinality auxiliaries so alternate certificates
for the same circuit do not consume the 16-model budget. Seeds use fields
`[w,k,0,model_index]`; every formula, model, blocker and replay is retained.

## Commands in the first source slice

```text
tensor-multiplier-synth initial <w>
tensor-multiplier-synth control <w> <out-dir>
tensor-multiplier-synth emit <w> <k> <initial|comma-samples> <out-dir>
tensor-multiplier-synth decode <w> <k> <samples> <model> <candidate.json>
tensor-multiplier-synth proof-control <formula.cnf> <proof.drat> <toolchain-dir> <out-dir> <source-commit>
tensor-multiplier-synth enumerate-cell <w> <k> <SEEDS.json> <toolchain-dir> <out-dir> <source-commit>
tensor-multiplier-synth verify-resume-prefix <w> <k> <prior-dir> <SEEDS.json> <report.json>
tensor-multiplier-synth resume-enumeration <w> <k> <prior-dir> <SEEDS.json> <toolchain-dir> <out-dir> <source-commit>
tensor-multiplier-synth solve-cell <w> <k> <SEEDS.json> <toolchain-dir> <out-dir> <source-commit>
tensor-multiplier-synth replay <candidate.json> <strict-report.json>
```

`verify-resume-prefix` is a no-solver command frozen to `w=2,k=4`. It hashes
the compressed traces and reconstructs formulas, models, candidate decodes,
exhaustive replay, strict lowering and complete-circuit blockers for indices
0 through 13. `resume-enumeration` runs the same verifier internally, writes
and binds its report before any external process, then permits only indices 14
and 15. It refuses a nonempty output directory or any prior artifact for those
indices. The exact table-operation integer, rather than its floating log
serialization, is the score comparator under amendment 004.

`solve-cell` refuses a nonempty output directory and mismatched executable
hashes. Its pre-call record also binds the full source commit and SHA-256 of the
executing runner. Every round retains the formula, variable map, seed preimage
fields, stdout, stderr, proof, candidate, replay and command receipt. It invokes
the frozen tools through `prlimit` and `timeout`; a SAT model is exhausted over
the complete truth table, while UNSAT is admitted only after proof checking and
the proof-control-v3 acceptance-boundary check.
