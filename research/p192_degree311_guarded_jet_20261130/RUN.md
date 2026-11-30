# Planned native execution and reproduction

No scientific mode has run for this candidate. Complete source review, immutable
native executable and input/runtime freeze, Git publication and remote blob
verification before invoking the two native wrappers under a new benchmark record:

```sh
bash research/p192_degree311_guarded_jet_20261130/run-local.sh
bash research/p192_degree311_guarded_jet_20261130/qualify.sh
```

The original script executes --toy, --p192 and --carrier once each. Qualification
builds fresh O2 code, repeats the three modes, compares every semantic field and
requires all eight existing corrupted-copy comparisons to reject. The separate
wrong-derivative control is internal to the frozen scientific modes. Exact argv,
stdout, stderr, exit, native wait4 resources and source/executable hash checks
are retained. The scripts refuse existing output directories. Each command uses
CPU0,120 seconds and2 GiB virtual memory, including timeout/taskset overhead.

Restore the frozen archive from the repository root as described in
[publication/CUSTODY.txt](publication/CUSTODY.txt). Reproduction on another host
must record that host's own compiler/runtime manifest. Do not claim source-hash
strings alone prove executable identity. Do not overwrite predecessor sources,
closed records, prior outputs or this candidate's eventual frozen evidence.

Shared arithmetic means fresh compilation is not independent arithmetic
replication. The direct toy Vélu cross-check uses a different map algorithm over
the same field primitives. Cost accounting keeps setup, all candidate/reference
calls, guards, scaling, scalar/matrix/subgroup work and opaque internals separate.
No timing ratio, GAE or full-order scalar-extraction result is inferred.
