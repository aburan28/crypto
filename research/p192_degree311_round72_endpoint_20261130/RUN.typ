#set page(paper: "a4", margin: 18mm)
#set text(font: "DejaVu Sans", size: 10pt)
#set par(justify: false)
= Native endpoint run and supplementary qualification
2026-11-30 · original 1656Z invalid · requalification 1716Z

The fixed matrix contains nine public-coordinate fixtures, two endpoints and
four solver arms. Known-answer fixture scalars stay in a separate file. All
positive bridge/solver outputs were produced once, then prospectively repeated
by a fresh O2 source build. The later supplement reuses those stored outputs.

#image("flow.svg", width: 100%)

#table(columns: (1fr, 2fr), inset: 5pt,
 [Stage], [Recorded outcome],
 [First frozen v2 schedule], [92 commands exited 0; 72 solver arithmetic checks; 48 scalar checks],
 [Fresh O2 schedule], [90 commands exited 0; final aggregate exited 1 with missing file bindings],
 [Supplement], [Binding check passed; four creations exited 0; four mutations rejected with exit 1; final check passed],
)

Original run 16:56:47Z–16:57:01Z, wrapper 13.922 s. Supplement 17:17:30Z–17:17:32Z,
wrapper 2.277 s. These describe different workflows and are not a timing ratio.
Xeon Platinum 8573C / CPU 0, hostname b7106ef79ae4; each scientific command has a
120-second deadline and 2-GiB virtual-memory limit. No dedicated occupancy
monitor, A/A comparison or L2 admission was used.

== Reproduction
From the repository root, restore published archives and matching dependencies;
validate FROZEN_INPUTS.v2.sha256 for the original matrix and REPAIR_INPUTS.sha256
for the supplement. Use new output directories and run records. Exact commands
and restoration instructions are in RUN.md and publication/CUSTODY.txt.

run-local.sh generates the matrix; qualify.sh builds O2 and retains its original
failed aggregate. run-repair.sh calls the separately frozen native binder, then
the four unreached mutation controls through the retained O2 driver, then the
final receipt checker. Do not overwrite or relabel the original failure.

Native wait4 receipts preserve exact argv, exits, user/system CPU, wall time
and RSS, including launch/timeout/taskset overhead. Raw archives preserve all
positive outputs, warnings, compiler failures and negative controls. Absolute
file bindings describe the original workspace; a new reproduction creates its
own receipts. Original solver verification, reference scans, map setup and
transport are distinct cost boundaries. Uninstrumented internals remain opaque.

The first source freeze was never executed: pre-call review fixed legacy
container float handling in v2 while preserving canonical mathematical parsing.
A later std::bind evidence defect caused the failed aggregation. Both source
histories and the invalid first record remain intact. Supplementary checks
supply complete byte custody; arithmetic primitives remain shared. Existing
local/Git custody applies; no S3 credential repair or admission is claimed.
