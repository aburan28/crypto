# Compiler instance review and proof map

[PR #8410](https://github.com/isogeny-labs/crypto/pull/8410) · [Earlier projection](../p61_tm2_cost_20261215/REPORT.md) · [pcc:unverified]

## Instance review before the first study declaration

| Field | Application |
|---|---|
| Structure | Use the original Factoring.Aux.SProg, Sim.Pre, Factoring.Aux.Copied.Program, PLib.Cmd and PLib.Lay.Rel. Naturals, lists, functions and order are supplied by Lean 4.35.0 and Mathlib 56a005855ea17e0b0958f73ec801ae140b0a1679. The compiler is pinned at d1deb5abe008e981206ed58cbd83012b6afc3740. The [CryptoLean inventory](../p61_interval_expectation_20261215/PROOF_MAP.md) covers 74f8e91395ec7dddc457f858b7aca9b34fe1a7a4. No parallel interface in that library is used. |
| Theorems as stated | cost_move, get_spec, cmp_spec, sim_ok, run_setK, comp_ok, run_pro, inP_spec. Apply their state and cost equalities at their actual types. The polynomial upper estimates alone do not imply any lower bound. |
| Object | The compiled function wrapper evaluated by the full stack simulator on an arbitrary input list. The length selector is a family of source commands with arbitrary continuations. No curve group or field hypotheses enter these semantics. |
| Probe | First check library declarations from the pinned imports, then combine the selected terms for an actual move and an actual literal assignment. Check that the real input type fits the wrapper. Use a probe in the replay. |
| Missing components | Establish the lower bound for the branch selected on a good memory by using the comparison post-state. Prove that the sum of charges for straight-line increments is bounded by actual simulation cost. Relate this sum to literal assignments by the source state relation. Specialize to the guarded descending selector. |
| Inheritance | Stack push and sequence by cost_push and cost_seq. Read by cost_read_true and cost_read_nil. Locality by exec_update. Reset by run_setK. Branching by the definitions of sim, Program.run and Cmd.run. Input by startingMemory and St.init. Combine naturals by Nat.add_le_add, transitivity and order arithmetic. |

## Order of work

1. Check the imports and exact versions. Define the charge for a program with its actual changing register state. Loops and unrelated instructions contribute zero to the charge.
2. At the simulator layer check the move, memory update and both conditional cases. At the source layer check the reset and the layout relation. These independent arguments meet at the wrapper on a list of bits.
3. Prove the descending arithmetic and check small boundary paths. Reject any reconstruction that assumes the sequence of increments or the minimum sought.
4. Report the remaining application to the upstream counting program explicitly. Keep the compiler result separate from time in seconds. [pcc:unverified]

## Where to check each implication

The build uses the original compiler and simulator. Two source definitions in [Result.lean](Result.lean) have a local namespace. See [NOTICE](NOTICE) and the two direct comparisons in [replay.sh](replay.sh). All names below are in `CostBridge`. [pcc:unverified]

| Source | Checked implication |
|---|---|
| [Charge](Charge.lean) | `increments` starts at the old destination value. `literal` uses the published reset and derives the charge of a literal assignment. |
| [Atomic](Atomic.lean) and [Less](Less.lean) | `increment` accounts for one push and the following move. `zero` and `less` relate each read and comparison to the selected simulation branch. |
| [Simulation](Simulation.lean) | `Free.replace` preserves the empty high stacks. `control` proves the lower bound with the simulator precondition and budgets. `run` discharges these for starting memory. |
| [Source](Source.lean) | `compileFee` transports the charge through the layout relation and compiled commands. `wrapper` includes the function prologue and the initial memory. |
| [Selector](Selector.lean) | `step` and `mono` control the cubic sum. `selection` and `guarded` follow the comparisons, including equality. `front` reaches the selector on two passing flags. `finite` checks the large integers. `sourceBound` combines them at scalar 1400 for a frame of at most 376. |
| [Clock](Clock.lean) | `beforeHalt` and `haltIndex` exclude a second stopping index. `clock` gives the exact sum for a recoder followed by simulation. |
| [Recoding](Recoding.lean) | `legal` checks stack indices and well-formedness. `reassemble` accounts for the two intermediate stacks. `reaches` constructs a halt. `elapsed` gives its clock including the five separators. |
| [Result](Result.lean) | `lookupShape` reduces the shifted dispatcher. `result` proves existence and bounds every halt under the three source observations. `boundary` satisfies them with an example front end on every input. |
| [Frames](Frames.lean) | `encoding` proves agreement with both public encodings. `short` uses reduction modulo the field prime and a prefix of at most 70 bits. `onWire` states the result over the public outer input, with the third observation expressed as exact frame length. |
| [Controls](Controls.lean) | `gates` checks both rejections, two passing lengths and the long arm. `tiny` checks the input overhead for six empty fields. |

## Scope and reproduction

The substitution table and validity argument in the [report](REPORT.md) apply these results to the published counting program in writing. Formalizing that application still requires identifying the concrete commands and proving both flags and the prepared frame observation on valid calls. Answer correctness, generation of the program and elapsed seconds are outside this lower bound. [pcc:unverified]

Use [the replay script](replay.sh) after the one-time setup in the report. The [named checks](axioms.log) cover 32 theorems, and the [complete audit](audit.log) includes generated declarations. The reported axiom set is contained in `propext`, `Classical.choice` and `Quot.sound`. The [separate probe](Probe.lean.in) compares the integer with the earlier projection. A deliberately invalid attribution of the passing charge to the second rejection must fail with a type mismatch. [pcc:unverified]
