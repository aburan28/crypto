#set page(paper: "a4", margin: 18mm)
#set text(font: "DejaVu Sans", size: 10pt)
= Native base-x and carrier reproduction
Run local-20261130-a · source PR 6084 · record 20261130T1749Z

The frozen O3 dispatcher ran --toy, --p192 and --carrier once each, from
17:50:17Z to 17:50:18Z. All three exited 0. Fresh O2 qualification ran from
17:50:51Z to 17:51:19Z: build, three modes, three strict comparisons, eight
mutant creations and eight required rejections. All source and executable hashes
matched after calls. No positive result was replaced by a retry.

#image("flow.svg", width: 100%)

== Exact retained boundaries
Each command used CPU 0, a 120-second deadline and a 2-GiB virtual-memory cap.
Native wait4 records exact argv, exit, wall and user/system CPU time and peak RSS,
including timeout/taskset overhead. The original wrapper recorded 1.020 s and
fresh qualification 27.320 s including compilation. These are descriptive
workflow durations, not a timing comparison. No dedicated occupancy monitor.

The two P-192 modes each reconstruct the map from the supplied Fp5 kernel.
Generic and frozen-base references, signed controls, subgroup and matrix checks
remain charged as qualification work. Mathematical call counters and opaque
internals are distinct. Kernel discovery is absent. Shared arithmetic means
fresh compilation is not independent arithmetic replication.

== Restore, inspect and reproduce
From the repository root, check publication/EXECUTABLES.sha256 and extract
frozen-executables.tar.gz. Restore the hashed dependencies described in
publication/CUSTODY.txt; mathematical predecessor inputs are tracked Git files.
Check all 32 FROZEN_INPUTS.sha256 entries before any new call. Source/runtime
hashes bind this workspace; changed systems require their own manifests.

Inspect the completed evidence by extracting publication/local-20261130-a.tar.gz
and publication/qualification.tar.gz, then checking RESULT_INPUTS.sha256 and the
inner output manifests. Direct native toy.json, p192.json and carrier.json
copies are also provided. Never overwrite existing scientific output paths.

For an explicitly authorized new reproduction, use a new record and output IDs,
then call run-local.sh and qualify.sh as shown in RUN.md. The native comparator
requires complete schemas and identities before equality. Four one-sided and
four identical-corruption self-comparisons must reject. Preserve failed commands,
compiler diagnostics, raw outputs and post-call checks.

== Source custody and publication
All 35 changed study blobs were compared with remote Git at source
63eae45c7f211ffd5de9607f3f8784da5af8098e before execution. Parent and independent
review completed the comparator and accounting corrections before freezing;
initial compiler warnings remain archived. S3 migration still fails with
InvalidAccessKeyId, so existing local/Git custody applies without S3 admission.
Full-order scalar extraction remains a separate open objective.
