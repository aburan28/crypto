#set page(paper: "a4", margin: 18mm)
#set text(font: "DejaVu Sans", size: 10pt)
= Native signed-extension reproduction
Source PR6109 · local-20261130-a · record1856Z

All three original modes and fresh O2 modes passed. Three strict comparisons
matched; ten corrupted-result controls rejected. All27 fresh command exits and
post-call hashes passed. Original18:56:38–18:56:39Z; fresh18:57:02–18:57:32Z.

#image("flow.svg", width: 100%)

== Inspect the retained bytes
Validate publication/EXECUTABLES.sha256 and extract the frozen-executables
archive. Restore the hashed dependencies in publication/CUSTODY.txt, then
validate all37 FROZEN_INPUTS.sha256 paths. Compiler/runtime absolute paths
describe this host; a different host requires its own build/runtime record.

The original and fresh archives retain complete raw trees, commands, exits,
stdout/stderr and native wait4 resources. Direct toy/P192/carrier JSON copies
are also published. RESULT_INPUTS.sha256 binds these, the source receipt and
the previous guarded-jet toy/P192 records. Do not rewrite closed evidence.

A new reproduction needs a new record and new output identifiers. RUN.md
gives the wrapper commands. Both wrappers refuse existing directories. Each
command runs on CPU0 with a120-second deadline and2GiB virtual-memory cap.
Fresh O2 uses a separate output/build directory and read-only executable.
Native C++ performs all research computation; Python only formats presentation
and records metadata.

== Retain all costs and controls
Keep base arithmetic, extension arithmetic, constant-products subset,
conversions, guards, scaling, setup, references and opaque qualification work
separate. P192 extension counts decrease; the tiny toy counts increase.
Neither the counters nor outer workflow clocks1.157s/30.334s establish CPU gain.

Both actualR6 and nonrational-j1 wrong-derivative outputs must remain on the
codomain and reject signed equality. Retain their extra calls outside main
arm totals. Reject noncanonical second x coefficients and off-curve points.
All ten artifact mutations must reject, including five self-comparisons.

== Remaining scope
The fixed panels execute base-x poles but no nonrational-x kernel poles.
Full-order extraction, cheap same-curve CM action, quotient-walk gain, kernel
discovery and physical benefit remain open. No S3/L2 or independent arithmetic
replication claim follows from this local component qualification.
