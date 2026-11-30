# H116 GitHub custody replay-gating erratum

This post-execution, pre-inspection erratum changes only the non-scientific
step-summary and replay scheduling in protocol
`H116-CHIRAL-FROBENIUS-AFFINE-TORSOR-GITHUB-CUSTODY-002`.

GitHub run `46355568234` passed the contract and build jobs.  Its result job
then passed all of the following before uploading evidence artifact
`15348705374`, GitHub digest
`sha256:809b36f816ab6c8e8250a15e8cd991b5b052b699ab9f2613f38f96f808283e35`:

- internal build hashes;
- two byte-identical Rust producer executions;
- one complete independent Python recomputation and full-object comparison;
- internal result-artifact hashes.

The next human-readable summary step failed to compile its `jq` program because
double quotes inside an `if` expression were escaped even though the shell
already passed a single-quoted jq program.  GitHub therefore marked the result
job failed and skipped the separate replay job.  The workflow log did not print
the result statistic, and this erratum was filed without downloading or
inspecting the evidence values. [pcc:unverified]

The repair replaces the complex interpolated jq string with fixed scalar jq
reads followed by `printf`.  The summary step is explicitly non-gating because
it is not an evidence check.  Producer, verifier, build, result manifest,
artifact upload and separate replay failures remain gating.

No scientific bytes, source revision, group, observable, control, statistic,
decision rule or claim boundary changes.  A new deterministic main dispatch
must pass the separate third producer execution and second independent
verification before any collision value is reported.
