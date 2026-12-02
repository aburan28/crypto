#set page(paper: "a4", margin: 18mm)
#set text(font: "DejaVu Sans", size: 10pt)
= Native guarded-jet reproduction
Run local-20261130-a · source PR6093 · record1815Z

Original modes completed18:15:18Z–18:15:19Z. Fresh qualification completed
18:15:32Z–18:15:57Z: one O2 build, three modes, three strict comparisons, eight
mutant creations and eight required rejections. All expected exits and final
hash checks passed. No positive result was replaced by an unchanged rerun.

#image("flow.svg", width: 100%)

== Inspect the exact retained evidence
At the repository root, validate publication/EXECUTABLES.sha256 and extract
publication/frozen-executables.tar.gz. Restore the hashed dependencies described
in publication/CUSTODY.txt, then validate all34 FROZEN_INPUTS.sha256 paths.
Absolute compiler/runtime paths describe this workspace; another system needs
its own build manifest. Source strings alone do not prove executable identity.

The original and qualification archives restore complete raw trees, commands,
stdout/stderr, exits and native wait4 resources. Direct toy.json, p192.json and
carrier.json copies are published. RESULT_INPUTS.sha256 also binds the prior
base-x toy/P192 outputs used in the counter chart. Preserve all original bytes.

A new authorized reproduction needs a new record and new output identifiers.
Invoke run-local.sh and qualify.sh as described in RUN.md. The wrappers refuse
existing output directories. Each command uses CPU0, a120-second deadline and
2GiB virtual-memory cap. Frozen binaries are read-only; fresh O2 gets a distinct
build/output directory and retains diagnostics. No scientific Python is used.

== Costs and controls that must remain
The 48-point signed toy census,45-call P192 panel and five carrier points must
all match their full signed references. The extra wrong-R′ R6 control must stay
on curve yet reject exact reference equality. Preserve its extra calls and
633-addition ledger separately from main arm totals.

Keep setup, base-core operations, scaling, both guards, generic/frozen/direct
references, scalar/group/subgroup checks and opaque work separate. The jet
method lowers P192 base-core calls while increasing the tiny toy cost. No CPU
ratio follows. Original wrapper0.973s and qualification24.801s include different
workflows and are descriptive only; native receipts hold per-command resources.

Strict comparison excludes six named timing/RSS observations, and validates
complete check/hash/root/nested rosters, unique identities and counter formulas
before equality. All eight mutated-copy controls must reject; four compare a
corrupted copy with itself. Shared arithmetic is not independent replication.

== Remaining obligations
Full-order scalar extraction, cheap same-curve CM action and quotient-walk
behavior remain open. Kernel discovery and opaque arithmetic internals are not
priced. No S3/L2 or admitted timing comparison is claimed; local/Git custody
retains the evidence while artifact credentials remain unavailable.
