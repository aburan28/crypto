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

The concatenated scratch assembly passed Lean with only propext, Classical.choice and Quot.sound. Integrated module build and full frozen proof gate are pending. The parent 2978-theorem audit excludes this batch. No trust or limit changes are intended.
