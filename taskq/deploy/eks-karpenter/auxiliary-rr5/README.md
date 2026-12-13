# Auxiliary RR5 software bundle

`build-bundle SOURCE_DIR INTEGRATION_REVISION OUTPUT_DIR` builds the bounded
collector CLI and the supplied-row recovery interface from three explicit
source identities:

- Native dependencies: `bcd25017ba85f8926d9b9e2b6ce585bd9bcf2c91`.
- Qualified collector CLI: `6d93975e09bf7cfffdd404df6735bf8f88171ab4`.
- Recovery interface and this builder: the supplied full integration commit.

The source checkout must have that HEAD and clean tracked files; the builder's
own bytes must match the supplied commit. The output directory must not exist.
The script creates a detached sparse dependency worktree inside the output and
exports each overlay directly from its committed subtree. It runs the two
focused software suites and release builds with Rust 1.99.1, two Cargo jobs,
one test thread and `-C target-cpu=x86-64`. These tests do not call F4 on a
supported target. No cluster job, experiment or upload is launched.

Use a shell with `git`, `tar`, `jq`, GNU coreutils, `readelf`, `ldd` and the
Rust toolchain on PATH. The fixed target is `x86_64-unknown-linux-gnu`.
These are dynamically linked Linux/amd64 binaries, with the observed linkage
recorded; this bundle is not a claim of musl/static or container compatibility.

The output retains build/test logs, both executables, source-prefix Git object
IDs, overlay byte hashes, the inherited native source manifest, compiler
identity, lockfile hashes and executable/linkage hashes. `build-info.json`
appears only after all steps pass. `build.exit` records termination through
the shell's EXIT trap. An external kill can leave partial output without that
receipt; absence is not success. Failed directories are retained and never
silently replaced. Keep the source worktree until evidence is archived; normal
`git worktree remove` can remove it after archival.

This script packages source and qualifies software. Budget/pool/checkpoint
admission, complete counted costs, matched baselines and the solver experiment
protocol remain prerequisites for any later execution study.
