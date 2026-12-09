# Ordinary-CNF B16 runner receipt

`RUNNER_BUILD_RECEIPT.json` binds the dedicated feature build to source commit
`ac9edbca91`, the inherited selector toolchain receipt, the unchanged isolated
grader and the new release executable. At receipt freeze, no B16 formula had
been generated and no B16 solver call had occurred.

The executable is intentionally not committed. Its path, length, SHA-256 and
ELF build ID are checked by the runner before relation generation. The
generator, external wrapper, CaDiCaL and `drat-trim` identities remain bound by
the inherited `BUILD_RECEIPT.json` supplied as the runner's other receipt.

The owner directed Git-only scientific custody; that applies to run artifacts,
not to committing generated compiler output. No S3 operation is part of this
receipt.

