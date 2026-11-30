# Prospective local execution

No scientific mode has run in this source checkpoint. From the repository root,
restore the dependencies and immutable executables described in
[publication/CUSTODY.txt](publication/CUSTODY.txt), then check the source/runtime
manifest. Source review and remote publication must precede positive modes.

A new benchmark record records the frozen source commit and calls:

```sh
bash research/p192_degree311_basex_carrier_20261130/run-local.sh
bash research/p192_degree311_basex_carrier_20261130/qualify.sh
```

The first script runs --toy, --p192 and --carrier once each under native wait4,
CPU 0, 120 seconds and 2 GiB virtual memory. It refuses existing output paths.
The second script builds fresh O2 code into a distinct directory, repeats all
three fixed modes, compares semantic fields, makes four altered toy copies and
requires four rejected comparisons. Four further incomplete or duplicate copies
are compared against themselves and must also reject. Every argv/stdout/stderr/exit/resource record
is retained, together with immutable pre-call and post-call checks.

Fresh replay uses the same arithmetic sources, so it is not a separate arithmetic
implementation. Direct toy Vélu is an algorithmic cross-check over shared field
primitives. Counts preserve setup, candidate/reference map calls, scalar/group
qualification, guards and opaque internals. Whole-process times are descriptive,
with no speed ratio, A/A admission or end-to-end cost conversion.

Do not rerun an unchanged failed mode to replace its result. Preserve failures,
publish additive source fixes on a successor checkpoint and retain the original
requirement. Full-order scalar extraction is open independently of this qualifier.
