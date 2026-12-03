# Flat-input Boolean runtime executor

The fixed 25-stack program reads six framed fields from initial stack 0,
executes valid encoded Boolean gates, and places the selected output bits on
stack 6. The program is independent of the supplied circuit, address width,
and input wires. The theorem concerns valid encodings with representable
addresses and correctly sized supplied width and count fields.

## Fidelity and cost

| Claim | Declaration | Scope |
| --- | --- | --- |
| Exact netlist state and counted execution | runtimeNetlist_spec | Valid flat gate stream; loaded width and unary gate count |
| Ordered selected outputs | runtimeGather_spec, runtimeGather_source | Representable output references; source gatherBinaryOutputs value |
| Complete compiled circuit execution | runtimeCompiled_spec, runtimeCompiled_source | Loaded stack interface; runCompiled and runBinaryProgram values |
| Fixed decoder extracts one field and preserves remainder | readRuntimeBlock_exec, readRuntimeBlock_cost | Valid L61.block prefix; scans and charges whole remainder |
| Six-field loading from initial stack 0 | runtimeInputLoader_spec | Full final state; cost at most 64R+44 |
| Flat-input execution returns source result | runtimeFlatExecutor_spec | Output on stack 6; loading plus compiled execution bound |
| Finite executable interface | runtimeFlatExecutor_wf, runtimeFlatExecutor_stacks | WF=true; StacksBelow 25=true |

Write n for gate count, m for output count, a for address width, w for
initial wire count, and R for the complete framed input length. The bound is

    64R + 44
      + n*((12a+24)*(w+n) + 8*(2a+2)*n + 42a+56)
      + m*((6a+12)*(w+n) + 8*a*m + 11a+18)
      + 4*a*m + 2*m + 5.

It charges loading, stream transfers, width copies, parsing, wire lookups,
Boolean evaluation, loop dispatch, and output reversal. Machine halt and
conversion to a clean stack-0 output interface are not included. The input
contains unary width and count templates; their length is charged in R, but
their construction and validation are not proved here. Program generation,
point-circuit instantiation, ECDLP collection/recovery, and a subexponential
bound remain separate obligations. No malformed-input rejection equivalence
or measured performance claim is made.

## Instance gate and sources

Structure: existing Factoring.Aux.SProg, Stacks, exec, cost, WF, StacksBelow.
Inherited laws: exec_move/copy/clear/read, their cost laws, loopCost_le,
List reverse/append/flatMap laws, encodeGateBits_length, eval_length,
readBinaryWire_encode, runCompiled_value and runBinaryProgram_value.
The loader reuses ECDLP.L61.block and block_cons'; the pinned L61_Parse
parser was inspected before implementation. KB unavailable: repository
scripts/research-kb reported no executable; fallback was pinned sources.
No novelty claim is made.

Dependency order: Transfer -> Stream -> Netlist; Transfer + Operand ->
Output; Netlist + Output -> Compiled; BlockReader -> InputLoader;
Compiled + InputLoader -> FlatExecutor. Generic SProg laws are upstream
candidates; study source-evaluator bridges retain their current owner.
Primitive bodies are opened only in their named step laws; downstream proofs
use exact state and cost contracts. No new limits, native proofs, axioms,
encoding, or curve model were introduced.

Integration preserves all 59 named laws and 17 definitions verbatim from the
checked assembly probe. Only imports, namespace packaging, assembly examples,
and print-axioms commands differ. Per-declaration inventory follows.

## Verification

Focused scratch check passed with standard axioms only and default limits.
Integrated focused build passed (9722 jobs). All 76 added declarations passed the separate axiom check with only
propext, Classical.choice, and Quot.sound. Full frozen proof gate: 2978 theorems, zero failing, zero trusted exceptions. Delta from 2904: 59 named laws and 15 generated equations, no removals. All 182 tracked source modules built. Focused build passed 9722 jobs and all 76 added declarations passed the separate axiom check. Source commit 7e49996aba2709c16948986efb7dd65ecd5ff272. The earlier 2904-declaration audit remains a separately pinned baseline.

### MachineRuntimeTransfer

`transfer`, `transfer_exec`, `transfer_cost`

### MachineRuntimeStream

`runtimeGateWidth`, `runtimeGateWidth_exec`, `runtimeGateWidth_cost`, `loadGatePrefix`, `loadGatePrefix_exec`, `loadGatePrefix_cost_le`, `loadGateBlock`, `loadGateBlock_exec`, `loadGateBlock_cost_le`, `loadGateBlock_wf`, `loadGateBlock_stacks`, `streamGateStep`, `streamGateStep_spec`, `streamGateStep_wf`, `streamGateStep_stacks`, `streamGateStep_control`

### MachineRuntimeNetlist

`encodedFlat_length`, `runtimeNetlist`, `runtimeNetlist_invariant`, `runtimeNetlist_spec`, `runtimeNetlist_source`, `runtimeNetlist_wf`, `runtimeNetlist_stacks`

### MachineRuntimeOutput

`outputStep`, `outputStep_spec`, `outputStep_wf`, `outputStep_stacks`, `outputStep_control`, `encodedRefs_length`, `runtimeOutputs`, `runtimeOutputs_invariant`, `runtimeOutputs_spec`, `runtimeGather`, `runtimeGather_spec`, `runtimeGather_source`, `runtimeGather_wf`, `runtimeGather_stacks`

### MachineRuntimeCompiled

`runtimeCompiled`, `runtimeCompiled_spec`, `runtimeCompiled_wf`, `runtimeCompiled_stacks`, `runtimeCompiled_source`

### MachineRuntimeBlockReader

`blockReaderStep`, `blockReaderStep_done`, `blockReaderStep_marker`, `blockReaderStep_stop`, `blockReaderStep_data`, `blockReaderStep_cost`, `blockReader_tail`, `blockReader_block`, `scanRuntimeBlock`, `scanRuntimeBlock_exec`, `scanRuntimeBlock_cost`, `readRuntimeBlock`, `readRuntimeBlock_exec`, `readRuntimeBlock_cost`, `readRuntimeBlock_wf`, `readRuntimeBlock_stacks`

### MachineRuntimeInputLoader

`loadRuntimeField`, `loadRuntimeField_exec`, `loadRuntimeField_cost`, `loadRuntimeField_cost_linear`, `loadRuntimeField_wf`, `loadRuntimeFields`, `loadRuntimeFields_invariant`, `runtimeInputLoader`, `runtimeInputLoader_spec`, `runtimeInputLoader_wf`, `runtimeInputLoader_stacks`

### MachineRuntimeFlatExecutor

`runtimeFlatExecutor`, `runtimeFlatExecutor_spec`, `runtimeFlatExecutor_wf`, `runtimeFlatExecutor_stacks`


Receipt: flat-runtime-audit-20261203.json. Sources, tools, dependency pins and six unchanged overlays are recorded; archived logs passed SHA-256 round-trip verification. Separate lean4checker unavailable. The machine-wrapper and quadratic-bound scratch draft is excluded.
