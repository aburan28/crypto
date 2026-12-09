# Pre-output launch incident

The first top-level launch stopped before creating the runner output directory:

```text
create fresh output .../evidence/b16_20261208T0220Z/artifacts:
No such file or directory (os error 2)
```

The selected output had a fresh nested `artifacts/` child, but its run parent
did not yet exist. The runner stopped at `fs::create_dir` before relation
generation, formula rendering, manifest creation or a solver process. The only
correction was to create the run parent. The identical native runner argv was
then invoked once; that successful invocation is recorded exactly in
`artifacts/pre_call_manifest.json`.

This was an operational launcher failure, not a registered solver-row retry.
No cap, target, backend, order, executable, receipt or source changed.

