# PR and experiment tracking

The publication unit is umbrella proposal PR
[#7581](https://github.com/isogeny-labs/crypto/pull/7581) from
`opencode/prime-field-moreleads-20261209`.  It carries the shared contract,
all 15 protocols, this tracker and the session-log entries.  Each execution
then receives its own focused PR linked to the umbrella PR; an execution PR
must contain the frozen inputs, seed manifest, native source, raw outcomes,
verification and the decision against `CLOSURE_EXPERIMENTS.md`.

| Lead | Proposal protocol | Execution PR | Experiment status |
|---|---|---|---|
| additive-energy-oracle | `leads/LEAD-MORE-additive-energy-oracle/PROTOCOL.md` | pending | designed, not run |
| incidence-guided-base | `leads/LEAD-MORE-incidence-guided-base/PROTOCOL.md` | pending | designed, not run |
| toric-sparse-resultant | `leads/LEAD-MORE-toric-sparse-resultant/PROTOCOL.md` | pending | designed, not run |
| sparse-fglm | `leads/LEAD-MORE-sparse-fglm/PROTOCOL.md` | pending | designed, not run |
| border-basis | `leads/LEAD-MORE-border-basis/PROTOCOL.md` | pending | designed, not run |
| compiled-decomposition | `leads/LEAD-MORE-compiled-decomposition/PROTOCOL.md` | pending | designed, not run |
| survey-propagation | `leads/LEAD-MORE-survey-propagation/PROTOCOL.md` | pending | designed, not run |
| cube-conquer | `leads/LEAD-MORE-cube-conquer/PROTOCOL.md` | pending | designed, not run |
| nullstellensatz-pruning | `leads/LEAD-MORE-nullstellensatz-pruning/PROTOCOL.md` | pending | designed, not run |
| holonomic-telescoping | `leads/LEAD-MORE-holonomic-telescoping/PROTOCOL.md` | pending | designed, not run |
| spectral-relation-graph | `leads/LEAD-MORE-spectral-relation-graph/PROTOCOL.md` | pending | designed, not run |
| secant-defect | `leads/LEAD-MORE-secant-defect/PROTOCOL.md` | pending | designed, not run |
| randomized-relation-check | `leads/LEAD-MORE-randomized-relation-check/PROTOCOL.md` | pending | designed, not run |
| blocking-set-base | `leads/LEAD-MORE-blocking-set-base/PROTOCOL.md` | pending | designed, not run |
| local-search-semaev | `leads/LEAD-MORE-local-search-semaev/PROTOCOL.md` | pending | designed, not run |

## Execution order

The first four execution PRs should be the smallest discriminating native
checks rather than the most speculative full pipelines:

1. `additive-energy-oracle`: exact representation census and popular-sum
   table cost.
2. `incidence-guided-base`: line census, checked relations and exact rank.
3. `sparse-fglm`: multiplication-matrix sparsity and matched conversion cost.
4. `local-search-semaev`: planted present/absent controls with every failed
   try and exact fallback charged.

The remaining execution PRs follow after their lead-specific native tooling
and positive controls are available.  No execution PR may report an unrun
experiment as a result.
