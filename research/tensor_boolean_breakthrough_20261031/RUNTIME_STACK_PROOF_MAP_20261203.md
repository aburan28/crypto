# Runtime stack proof map — 2026-12-03

## Scope and fidelity

These are fixed SProg programs over Boolean stacks, with existing compilation laws.
The gate endpoint covers valid source-encoded gates. Malformed gate rejection is NOT
implemented for all malformed payloads: prefix failure markers and leftover payload
must still be guarded by a future decoder. This is not a complete ECDLP solver.

| Claim | Contract | Assumptions / exclusions |
| --- | --- | --- |
| Runtime valid gate equals source interpreter | runtimeGate_source, runtimeGate_evalGate | Already-loaded wires0/template11/block8; scratch1/2/3/4/5/6/7/9/12 empty; address representability only for evalGate bridge |
| Gate runtime cost | runtimeGate_encoded | <=(12a+24)w+22a+28; includes parsing, two template copies, two lookups, save-left, opcode dispatch, Boolean evaluation and cleanup; excludes loading/template production and machine halt |
| Prefix parsing including short payloads | runtimePrefix_source_all | Already-loaded template7/payload8; stacks3/9/10 empty; failure represented by nonempty10; future flag dispatch cost separate |
| Canonical query serialization | runtimeQuery_exec, guardedRuntimeQuery_output | Loaded p/a/b/x/y on3..7; empty output0 and scratch1/2; finite flag8 for guard; loaded-stack interface, not standalone flat-input machine |
| Standalone block/word machines | runtimeBlock_machine, runtimeWordBlock_machine | Existing outputsInTime compilation; bounds13n+10 and23n+14 include halt |
| Query cost | guardedRuntimeQuery_cost_le | <=15*sum(word lengths)+37; word acquisition and point computation excluded |

## Instance gate and assembly

Structure: Factoring.Aux.SProg with exec, cost, Stacks, WF, StacksBelow and
outputsInTime. Existing laws: exec_move/copy/clear/frame, corresponding cost laws,
loopCost_le, outputsInTime and outputsInTime_mono. Counted source laws are
canonicalWordBits_value, zeroAddress/predAddress semantics, readBinaryWire_value,
splitBitPrefix_append/short and runBinaryGate_encode/value.

The runtime objects are compositions of existing read, push, loop, move and copy.
No new group, field, curve or elliptic-curve algorithm is introduced. Generic stack
laws are upstream candidates in the existing SProg namespace; counted-source bridges
remain project modules because their semantic models currently live here. This is
not a claim that an upstream crypto-lean release already contains these additions.

Dependency order: block -> word -> query, address -> wire, prefix -> operand -> gate.
Missing runtime laws were built immediately before their first consumer in checked
assembly probes; integration preserves every named declaration. The fixed normalizer
now specializes the general normalizer and applies its semantic/cost laws. Scratch
assembly examples and print-axioms commands are not duplicated as production laws.

Inheritance: bit transfer/read/push and looping from SProg; reversal/copy/cleanup
from existing library laws; address semantics from the counted source; canonical
encoding from encodeNat laws; whole-state frame preservation from exact update laws;
finite stack bounds and WF by kernel decide; standalone machines from existing
compiler. Raw exec/cost opening is confined to primitive branch/loop contracts,
with composite endpoints applying component laws. No raised limits or native proof.

## Verification

Full unmodified repository proof-gate passed **2904 theorems**, zero failing and
zero trusted exceptions. Compared with the prior2794 audit: 80 added named laws,
30 generated equations, no removals. All174 tracked modules built. Focused build
passed9716 jobs; separate foundations check covered all112 added declarations.
Only propext, Classical.choice and Quot.sound were used; separate lean4checker
was unavailable. Limits and trust configuration were unchanged.

Audited source commit: `0981aa9cddb2cf5d2a1a17836f62857bbc073ab2`.
[Audit receipt](lean/runtime-audit-20261203.json) pins sources, tools, dependency
revisions, six unchanged compatibility overlays, and archived-log checksums.
All13 log members passed SHA-256 archive round-trip checks; raw logs were retained.
Frozen scratch receipts remain input evidence; the complete audit supersedes their
verification status, not their explicit scope limits. Hosted checks are separate.

## Declaration inventory

Exact quantified assumptions and conclusions are in each linked source module.

| Declaration | Kind | Module | Status |
| --- | --- | --- | --- |
| `pairBits` | program / certificate | [MachineRuntimeBlock](lean/MachineRuntimeBlock.lean) | full2904 audit passed |
| `pairBits_exec` | law / endpoint | [MachineRuntimeBlock](lean/MachineRuntimeBlock.lean) | full2904 audit passed |
| `pairBits_cost_le` | law / endpoint | [MachineRuntimeBlock](lean/MachineRuntimeBlock.lean) | full2904 audit passed |
| `writeRuntimeBlock` | program / certificate | [MachineRuntimeBlock](lean/MachineRuntimeBlock.lean) | full2904 audit passed |
| `writeRuntimeBlock_exec` | law / endpoint | [MachineRuntimeBlock](lean/MachineRuntimeBlock.lean) | full2904 audit passed |
| `writeRuntimeBlock_cost_le` | law / endpoint | [MachineRuntimeBlock](lean/MachineRuntimeBlock.lean) | full2904 audit passed |
| `writeRuntimeBlock_wf` | law / endpoint | [MachineRuntimeBlock](lean/MachineRuntimeBlock.lean) | full2904 audit passed |
| `runtimeBlock` | program / certificate | [MachineRuntimeBlock](lean/MachineRuntimeBlock.lean) | full2904 audit passed |
| `runtimeBlock_exec` | law / endpoint | [MachineRuntimeBlock](lean/MachineRuntimeBlock.lean) | full2904 audit passed |
| `runtimeBlock_cost_le` | law / endpoint | [MachineRuntimeBlock](lean/MachineRuntimeBlock.lean) | full2904 audit passed |
| `runtimeBlock_wf` | law / endpoint | [MachineRuntimeBlock](lean/MachineRuntimeBlock.lean) | full2904 audit passed |
| `runtimeBlock_stacks` | law / endpoint | [MachineRuntimeBlock](lean/MachineRuntimeBlock.lean) | full2904 audit passed |
| `runtimeBlock_machine` | program / certificate | [MachineRuntimeBlock](lean/MachineRuntimeBlock.lean) | full2904 audit passed |
| `trimStep` | program / certificate | [MachineRuntimeWord](lean/MachineRuntimeWord.lean) | full2904 audit passed |
| `trimStep_exec` | law / endpoint | [MachineRuntimeWord](lean/MachineRuntimeWord.lean) | full2904 audit passed |
| `trimStep_cost_le` | law / endpoint | [MachineRuntimeWord](lean/MachineRuntimeWord.lean) | full2904 audit passed |
| `trimLoop` | program / certificate | [MachineRuntimeWord](lean/MachineRuntimeWord.lean) | full2904 audit passed |
| `trimLoop_exec` | law / endpoint | [MachineRuntimeWord](lean/MachineRuntimeWord.lean) | full2904 audit passed |
| `trimLoop_cost_le` | law / endpoint | [MachineRuntimeWord](lean/MachineRuntimeWord.lean) | full2904 audit passed |
| `normalizeWord` | program / certificate | [MachineRuntimeWord](lean/MachineRuntimeWord.lean) | full2904 audit passed |
| `normalizeWord_exec` | law / endpoint | [MachineRuntimeWord](lean/MachineRuntimeWord.lean) | full2904 audit passed |
| `normalizeWord_cost_le` | law / endpoint | [MachineRuntimeWord](lean/MachineRuntimeWord.lean) | full2904 audit passed |
| `runtimeNormalize` | program / certificate | [MachineRuntimeWord](lean/MachineRuntimeWord.lean) | full2904 audit passed |
| `runtimeNormalize_exec` | law / endpoint | [MachineRuntimeWord](lean/MachineRuntimeWord.lean) | full2904 audit passed |
| `runtimeNormalize_cost_le` | law / endpoint | [MachineRuntimeWord](lean/MachineRuntimeWord.lean) | full2904 audit passed |
| `runtimeNormalize_wf` | law / endpoint | [MachineRuntimeWord](lean/MachineRuntimeWord.lean) | full2904 audit passed |
| `runtimeNormalize_stacks` | law / endpoint | [MachineRuntimeWord](lean/MachineRuntimeWord.lean) | full2904 audit passed |
| `runtimeWordBlock` | program / certificate | [MachineRuntimeWord](lean/MachineRuntimeWord.lean) | full2904 audit passed |
| `runtimeWordBlock_exec` | law / endpoint | [MachineRuntimeWord](lean/MachineRuntimeWord.lean) | full2904 audit passed |
| `runtimeWordBlock_cost_le` | law / endpoint | [MachineRuntimeWord](lean/MachineRuntimeWord.lean) | full2904 audit passed |
| `runtimeWordBlock_wf` | law / endpoint | [MachineRuntimeWord](lean/MachineRuntimeWord.lean) | full2904 audit passed |
| `runtimeWordBlock_stacks` | law / endpoint | [MachineRuntimeWord](lean/MachineRuntimeWord.lean) | full2904 audit passed |
| `runtimeWordBlock_machine` | program / certificate | [MachineRuntimeWord](lean/MachineRuntimeWord.lean) | full2904 audit passed |
| `writeRuntimeWord` | program / certificate | [MachineRuntimeQuery](lean/MachineRuntimeQuery.lean) | full2904 audit passed |
| `writeRuntimeWord_exec` | law / endpoint | [MachineRuntimeQuery](lean/MachineRuntimeQuery.lean) | full2904 audit passed |
| `writeRuntimeWord_cost_le` | law / endpoint | [MachineRuntimeQuery](lean/MachineRuntimeQuery.lean) | full2904 audit passed |
| `runtimeQuery` | program / certificate | [MachineRuntimeQuery](lean/MachineRuntimeQuery.lean) | full2904 audit passed |
| `runtimeQuery_exec` | law / endpoint | [MachineRuntimeQuery](lean/MachineRuntimeQuery.lean) | full2904 audit passed |
| `runtimeQuery_wf` | law / endpoint | [MachineRuntimeQuery](lean/MachineRuntimeQuery.lean) | full2904 audit passed |
| `runtimeQuery_stacks` | law / endpoint | [MachineRuntimeQuery](lean/MachineRuntimeQuery.lean) | full2904 audit passed |
| `runtimeQuery_cost_le` | law / endpoint | [MachineRuntimeQuery](lean/MachineRuntimeQuery.lean) | full2904 audit passed |
| `guardedRuntimeQuery` | program / certificate | [MachineRuntimeQuery](lean/MachineRuntimeQuery.lean) | full2904 audit passed |
| `guardedRuntimeQuery_output` | law / endpoint | [MachineRuntimeQuery](lean/MachineRuntimeQuery.lean) | full2904 audit passed |
| `guardedRuntimeQuery_cost_le` | law / endpoint | [MachineRuntimeQuery](lean/MachineRuntimeQuery.lean) | full2904 audit passed |
| `guardedRuntimeQuery_wf` | law / endpoint | [MachineRuntimeQuery](lean/MachineRuntimeQuery.lean) | full2904 audit passed |
| `guardedRuntimeQuery_stacks` | law / endpoint | [MachineRuntimeQuery](lean/MachineRuntimeQuery.lean) | full2904 audit passed |
| `predStep` | program / certificate | [MachineRuntimeAddress](lean/MachineRuntimeAddress.lean) | full2904 audit passed |
| `predStep_exec` | law / endpoint | [MachineRuntimeAddress](lean/MachineRuntimeAddress.lean) | full2904 audit passed |
| `predStep_cost_le` | law / endpoint | [MachineRuntimeAddress](lean/MachineRuntimeAddress.lean) | full2904 audit passed |
| `predLoop` | program / certificate | [MachineRuntimeAddress](lean/MachineRuntimeAddress.lean) | full2904 audit passed |
| `predLoop_exec` | law / endpoint | [MachineRuntimeAddress](lean/MachineRuntimeAddress.lean) | full2904 audit passed |
| `predLoop_cost_le` | law / endpoint | [MachineRuntimeAddress](lean/MachineRuntimeAddress.lean) | full2904 audit passed |
| `predAndZero` | program / certificate | [MachineRuntimeAddress](lean/MachineRuntimeAddress.lean) | full2904 audit passed |
| `predAndZero_exec` | law / endpoint | [MachineRuntimeAddress](lean/MachineRuntimeAddress.lean) | full2904 audit passed |
| `predAndZero_cost_le` | law / endpoint | [MachineRuntimeAddress](lean/MachineRuntimeAddress.lean) | full2904 audit passed |
| `addressRecord` | program / certificate | [MachineRuntimeAddress](lean/MachineRuntimeAddress.lean) | full2904 audit passed |
| `addressRecord_exec` | law / endpoint | [MachineRuntimeAddress](lean/MachineRuntimeAddress.lean) | full2904 audit passed |
| `addressRecord_cost_le` | law / endpoint | [MachineRuntimeAddress](lean/MachineRuntimeAddress.lean) | full2904 audit passed |
| `addressRecord_wf` | law / endpoint | [MachineRuntimeAddress](lean/MachineRuntimeAddress.lean) | full2904 audit passed |
| `addressRecord_stacks` | law / endpoint | [MachineRuntimeAddress](lean/MachineRuntimeAddress.lean) | full2904 audit passed |
| `addressRecord_machine` | program / certificate | [MachineRuntimeAddress](lean/MachineRuntimeAddress.lean) | full2904 audit passed |
| `wireStep` | program / certificate | [MachineRuntimeWire](lean/MachineRuntimeWire.lean) | full2904 audit passed |
| `wireStep_exec` | law / endpoint | [MachineRuntimeWire](lean/MachineRuntimeWire.lean) | full2904 audit passed |
| `wireStep_cost_le` | law / endpoint | [MachineRuntimeWire](lean/MachineRuntimeWire.lean) | full2904 audit passed |
| `wireLoop` | program / certificate | [MachineRuntimeWire](lean/MachineRuntimeWire.lean) | full2904 audit passed |
| `wireLoop_invariant` | law / endpoint | [MachineRuntimeWire](lean/MachineRuntimeWire.lean) | full2904 audit passed |
| `defaultFalse` | program / certificate | [MachineRuntimeWire](lean/MachineRuntimeWire.lean) | full2904 audit passed |
| `defaultFalse_exec` | law / endpoint | [MachineRuntimeWire](lean/MachineRuntimeWire.lean) | full2904 audit passed |
| `defaultFalse_cost` | law / endpoint | [MachineRuntimeWire](lean/MachineRuntimeWire.lean) | full2904 audit passed |
| `wireLookup` | program / certificate | [MachineRuntimeWire](lean/MachineRuntimeWire.lean) | full2904 audit passed |
| `wireLookup_spec` | law / endpoint | [MachineRuntimeWire](lean/MachineRuntimeWire.lean) | full2904 audit passed |
| `wireLookup_wf` | law / endpoint | [MachineRuntimeWire](lean/MachineRuntimeWire.lean) | full2904 audit passed |
| `wireLookup_stacks` | law / endpoint | [MachineRuntimeWire](lean/MachineRuntimeWire.lean) | full2904 audit passed |
| `prefixStep` | program / certificate | [MachineRuntimePrefix](lean/MachineRuntimePrefix.lean) | full2904 audit passed |
| `prefixStep_exec` | law / endpoint | [MachineRuntimePrefix](lean/MachineRuntimePrefix.lean) | full2904 audit passed |
| `prefixStep_cost` | law / endpoint | [MachineRuntimePrefix](lean/MachineRuntimePrefix.lean) | full2904 audit passed |
| `prefixLoop` | program / certificate | [MachineRuntimePrefix](lean/MachineRuntimePrefix.lean) | full2904 audit passed |
| `prefixLoop_state` | law / endpoint | [MachineRuntimePrefix](lean/MachineRuntimePrefix.lean) | full2904 audit passed |
| `prefixLoop_exec` | law / endpoint | [MachineRuntimePrefix](lean/MachineRuntimePrefix.lean) | full2904 audit passed |
| `prefixLoop_cost_le` | law / endpoint | [MachineRuntimePrefix](lean/MachineRuntimePrefix.lean) | full2904 audit passed |
| `runtimePrefix` | program / certificate | [MachineRuntimePrefix](lean/MachineRuntimePrefix.lean) | full2904 audit passed |
| `runtimePrefix_state` | law / endpoint | [MachineRuntimePrefix](lean/MachineRuntimePrefix.lean) | full2904 audit passed |
| `runtimePrefix_cost_all` | law / endpoint | [MachineRuntimePrefix](lean/MachineRuntimePrefix.lean) | full2904 audit passed |
| `runtimePrefix_source_all` | law / endpoint | [MachineRuntimePrefix](lean/MachineRuntimePrefix.lean) | full2904 audit passed |
| `runtimePrefix_exec` | law / endpoint | [MachineRuntimePrefix](lean/MachineRuntimePrefix.lean) | full2904 audit passed |
| `runtimePrefix_source` | law / endpoint | [MachineRuntimePrefix](lean/MachineRuntimePrefix.lean) | full2904 audit passed |
| `runtimePrefix_wf` | law / endpoint | [MachineRuntimePrefix](lean/MachineRuntimePrefix.lean) | full2904 audit passed |
| `runtimePrefix_stacks` | law / endpoint | [MachineRuntimePrefix](lean/MachineRuntimePrefix.lean) | full2904 audit passed |
| `wireLookup_frame` | law / endpoint | [MachineRuntimeOperand](lean/MachineRuntimeOperand.lean) | full2904 audit passed |
| `cleanWireLookup` | program / certificate | [MachineRuntimeOperand](lean/MachineRuntimeOperand.lean) | full2904 audit passed |
| `cleanWireLookup_exec` | law / endpoint | [MachineRuntimeOperand](lean/MachineRuntimeOperand.lean) | full2904 audit passed |
| `cleanWireLookup_cost_le` | law / endpoint | [MachineRuntimeOperand](lean/MachineRuntimeOperand.lean) | full2904 audit passed |
| `loadedPrefix` | program / certificate | [MachineRuntimeOperand](lean/MachineRuntimeOperand.lean) | full2904 audit passed |
| `loadedPrefix_exec` | law / endpoint | [MachineRuntimeOperand](lean/MachineRuntimeOperand.lean) | full2904 audit passed |
| `loadedPrefix_cost_le` | law / endpoint | [MachineRuntimeOperand](lean/MachineRuntimeOperand.lean) | full2904 audit passed |
| `runtimeOperand` | program / certificate | [MachineRuntimeOperand](lean/MachineRuntimeOperand.lean) | full2904 audit passed |
| `runtimeOperand_exec` | law / endpoint | [MachineRuntimeOperand](lean/MachineRuntimeOperand.lean) | full2904 audit passed |
| `runtimeOperand_cost_le` | law / endpoint | [MachineRuntimeOperand](lean/MachineRuntimeOperand.lean) | full2904 audit passed |
| `runtimeOperand_wf` | law / endpoint | [MachineRuntimeOperand](lean/MachineRuntimeOperand.lean) | full2904 audit passed |
| `runtimeOperand_stacks` | law / endpoint | [MachineRuntimeOperand](lean/MachineRuntimeOperand.lean) | full2904 audit passed |
| `runtimePair` | program / certificate | [MachineRuntimeGate](lean/MachineRuntimeGate.lean) | full2904 audit passed |
| `runtimePair_spec` | law / endpoint | [MachineRuntimeGate](lean/MachineRuntimeGate.lean) | full2904 audit passed |
| `applyRuntimeOp` | program / certificate | [MachineRuntimeGate](lean/MachineRuntimeGate.lean) | full2904 audit passed |
| `applyRuntimeOp_spec` | law / endpoint | [MachineRuntimeGate](lean/MachineRuntimeGate.lean) | full2904 audit passed |
| `runtimeGateBody` | program / certificate | [MachineRuntimeGate](lean/MachineRuntimeGate.lean) | full2904 audit passed |
| `runtimeGateBody_spec` | law / endpoint | [MachineRuntimeGate](lean/MachineRuntimeGate.lean) | full2904 audit passed |
| `runtimeGate` | program / certificate | [MachineRuntimeGate](lean/MachineRuntimeGate.lean) | full2904 audit passed |
| `runtimeGate_encoded` | law / endpoint | [MachineRuntimeGate](lean/MachineRuntimeGate.lean) | full2904 audit passed |
| `runtimeGate_wf` | law / endpoint | [MachineRuntimeGate](lean/MachineRuntimeGate.lean) | full2904 audit passed |
| `runtimeGate_stacks` | law / endpoint | [MachineRuntimeGate](lean/MachineRuntimeGate.lean) | full2904 audit passed |
| `runtimeGate_source` | law / endpoint | [MachineRuntimeGate](lean/MachineRuntimeGate.lean) | full2904 audit passed |
| `runtimeGate_evalGate` | law / endpoint | [MachineRuntimeGate](lean/MachineRuntimeGate.lean) | full2904 audit passed |
