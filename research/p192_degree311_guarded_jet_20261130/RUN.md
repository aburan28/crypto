# Executed native schedule and reproduction

Source commit 0a2f7737a18e6968948d96e00373956eafb034df in
[PR6093](https://github.com/isogeny-labs/crypto/pull/6093) preceded every scientific
call. The original schedule ended 2026-11-30T18:15:19Z and fresh qualification
ended 2026-11-30T18:15:57Z. Both launchers exited 0. All original/fresh modes and
three semantic comparisons passed; all eight corrupted-copy comparisons exited
1 with their expected rejection classes. [RESULTS.md](RESULTS.md) records counts,
regressions and the additional derivative control.

The recorded wrappers were:

```sh
bash research/p192_degree311_guarded_jet_20261130/run-local.sh
bash research/p192_degree311_guarded_jet_20261130/qualify.sh
```

The original script executed --toy, --p192 and --carrier once each. Qualification
built fresh O2 code, repeated the three modes, compared every semantic field and
required all eight existing corrupted-copy comparisons to reject. Its exact
23-command roster is one build, three modes, three comparisons, eight mutation
creations and eight expected rejections. The separately charged wrong-derivative
control is internal to --p192 and repeats in fresh qualification. Exact argv,
stdout, stderr, exit, native wait4 resources and source/executable hash checks
are retained. The scripts refuse existing output directories. Each command used
CPU 0, 120 seconds and 2 GiB virtual memory, including timeout/taskset overhead.

Reproduction requires a distinct output root and benchmark record; never invoke
these defaults to overwrite retained results. Preserve source review, immutable
executables, source/input/runtime hashes, publication and remote-blob verification
before positive modes. The original and fresh archives are linked from RESULTS.

Restore the frozen archive from the repository root as described in
[publication/CUSTODY.txt](publication/CUSTODY.txt). Reproduction on another host
must record that host's own compiler/runtime manifest. Do not claim source-hash
strings alone prove executable identity. Do not overwrite predecessor sources,
closed records, prior outputs or this candidate's frozen evidence. Preserve any
failed reproduction unchanged; a concrete source correction requires a new
source checkpoint and distinct output set.

Shared arithmetic means fresh compilation is not independent arithmetic
replication. The direct toy Vélu cross-check uses a different map algorithm over
the same field primitives. Cost accounting keeps setup, all candidate/reference
calls, guards, scaling, scalar/matrix/subgroup work and opaque internals separate.
No timing ratio, GAE or full-order scalar-extraction result is inferred.
