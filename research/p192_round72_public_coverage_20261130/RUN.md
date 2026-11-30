# Planned native execution

No scientific mode has run. Review source, compile only, freeze immutable source,
input/runtime/executable identities, publish and verify remote blobs, then create
a new benchmark record from the clean published source.

```sh
bash research/p192_round72_public_coverage_20261130/run-local.sh
bash research/p192_round72_public_coverage_20261130/qualify.sh
```

The original wrapper runs24 cases plus audit. The fresh wrapper builds O2,
repeats24 cases, compares each original/fresh pair, audits the complete fresh
roster and requires eight corrupted/incomplete artifact rejections. Wrappers
refuse existing output directories and retain native resources, argv, all exits,
stdout/stderr and pre/post hashes. CPU0,120 seconds and2GiB per command.

Do not rewrite frozen predecessors, completed outputs or closed records.
Preserve failures and use additive repairs with new source/record/output identity.
Resources are descriptive; no timing ratio,L2,S3 or full-order extraction follows.
