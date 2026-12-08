# BTMS1 binary-factorization panel implementation

Status: source-only implementation. The outcome command has not been invoked.

The `tensor-multiplier-synth binary-factorization-panel <out-dir>` command now
implements the frozen 163-configuration protocol:

- it reconstructs the normalized width-three baseline and aborts unless the
  frozen gate count, ternary-site count and baseline strict score match;
- it remaps the typed DAG when expanding XOR3 or MAJ3 sites, retains the
  25-slot cap, pads at the end, and recomputes the shared order;
- it enumerates 64 X-only, 90 mux-MAJ-with-optional-X and nine
  sum-of-products-MAJ configurations in deterministic order;
- it validates every candidate on all 64 multiplier inputs and canonical
  deduplicates exact candidate bytes before strict lowering;
- it checks three local truth-table classes and three load-bearing operator
  mutations;
- it searches deterministic minimum-fill and minimum-degree orders with 64
  restarts each, recomputes exact table operations from the selected order and
  applies the frozen cost tuple;
- it emits the report, baseline, best candidate, unique candidate corpus and
  mutation artifacts only inside a caller-supplied empty directory.

The scoped Rust suite has 29 passing tests. New tests freeze the 64/90/9 split,
check all local truth assignments, construct all 163 networks twice, replay all
64 multiplier inputs for each network, enforce the four-added-gate budget and
detect all three mutants. The first test pass exposed an eager `state - 1`
underflow in the unchanged-X state; changing the constructor to lazy evaluation
fixed it before any panel command or strict candidate score was run.

Outcome custody remains closed. A release runner, exact source commit,
protocol hash, toolchain and preserved independent replay runner must be bound
in a remotely visible `PRECALL.json` before the first command invocation.
`[pcc:unverified]`
