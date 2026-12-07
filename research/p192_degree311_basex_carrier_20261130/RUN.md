# Local execution and reproduction

The fixed run and qualification completed as recorded below. From the repository root,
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

## Completed local-20261130-a

Record `20261130T1749Z-p192-degree311-basex-carrier` used source
63eae45c7f211ffd5de9607f3f8784da5af8098e published in PR6084. All 35 study blobs
were checked remotely before calls. Original schedule: 17:50:17Z–17:50:18Z,
three native modes exited0. Fresh schedule: 17:50:51Z–17:51:19Z, warning-free O2
build, three repeated modes, three comparisons, eight mutant creations and
eight expected comparison rejections. All post-call hashes passed.

The wrappers recorded 1.020 s and 27.320 s respectively; these cover different
workflows and are not a performance comparison. Reports are RESULTS.md/pdf;
publication/RESULT_INPUTS.sha256 binds both deterministic raw archives, direct
JSON copies and the pre-call remote source-custody receipt. Restore archives
from the repository root for inspection. Use new identifiers for a new run.

The execution tool reported exit1 when resuming completed wrappers, while the
persisted launcher, benchrec and native positive command receipts consistently
show exit0 and complete end stamps. Both wrapper outputs are preserved. No
positive scientific command failed or was rerun to replace a failure.
