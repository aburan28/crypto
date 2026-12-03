# Supplied-program machine and point runtime

The fixed 25-stack runtime returns the source result on clean stack 0 and halts within 21R² steps, where R is the entire encoded input length. The point instantiation preserves the existing prime, short-Weierstrass, coordinate-reduction, capacity, constant-word and nonsingularity premises. Its explicit bound depends only on modulus N and word width w.

## Inheritance and order

| Structure or operation | Existing contract | Assembly |
| --- | --- | --- |
| SProg flat execution | runtimeInputLoader_spec, runtimeCompiled_spec | Full final-state equality |
| Ordered cleanup | exec_clear, transfer_exec, transfer_cost | Clear work stacks, two transfers preserve order |
| TM2 output and halt | outputsInTime, outputsInTime_mono | Fixed WF program, 25 stacks, clean output |
| Point circuit | canonicalPointAddition_valid, flattenRows_reference_fit | Representable gate/output references |
| Group addition | runPointBinaryWords_point_add | Transport existing byte semantics; premises unchanged |
| Concrete sizes | compilePointAddition_lengths | Instantiate canonical inputs, sum three output lengths |

Dependencies are MachineRuntimeMachine → MachineRuntimePoint → MachineRuntimePointSize. The generic full-state/cleanup runtime components are upstream candidates; point results instantiate existing Weierstrass and circuit laws. Checked scratch assembly sources are bound by runtime-machine-point-focused-20261203.json. Declaration proof text is preserved during extraction. No group law is rederived.

## Bound and scope

Set g = 2(58w²+3w)size(N−2)+203w²+360w+23, m=1+2w, a=size(7w+4+g). The point execution bound is 21[2(a+g+m+(2a+2)g+am+7w+4)+6]², including halt. Input fields, circuit and words are supplied. Input construction, validation, malformed-input rejection, collector coverage/rank and logarithm recovery remain separate. This is not a complete ECDLP solver or a measured speedup.

## Validation

Focused integrated build passed (9745 jobs); all 22 added declarations passed the separate standard-axiom check. All 186 tracked source modules built (185 registered builds and one private module). The resumed axiom audit completed 3000 checks across 2999 unique theorem names, with zero failing checks and zero trusted exceptions. The parent inventory had 2978 names; this adds 16 named theorems and 5 generated equations, with no removals.

The original proof-gate shell was interrupted. Completed batches were preserved; remaining modules ran through the same AuditAxioms.lean with matching frozen source and dependency hashes. One generated ECDLP.L114.evHom.congr_simp name appears in two successful batches; both raw checks are retained. This is a completed resumed audit, not a successful exit receipt for the interrupted shell. The receipt records the source, log archive and provenance. No proof-limit, trust or source changes were needed. Hosted CI is separate.

The later accepted-counter assembly probe and Python lead controls are outside this source snapshot and audit.
