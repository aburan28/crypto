# Source-pinned Rust production build

The earlier Rust summation-polynomial screens linked a hash-pinned prebuilt
helper library whose complete source revision was not independently pinned.
This attempt builds `crypto_lib` from the tracked source at commit
`788cf523066f6d2f53445d438d8d4f684cd82fe1`, which contains the merged tensor
loop. Its production `split_domain/mod.rs` SHA-256 is
`0563a1e407dc80388229532eba8f2df126be8383174d406cbbb1ced9d5ae99d4`.
The `Cargo.toml` and `Cargo.lock` hashes are respectively
`c078508bca0a3a63af06f7a0ca36a45004e3b48714e3b7f691d4c5828d9f478a` and
`192c1d7e8bf2c3bbfb084721d192a6ab08d86d67adbb452cc3f79cff70ccfec0`.

`build.sh` exports the source and required path dependencies from that commit,
then adds the tracked auxiliary files listed in `additional-inputs.txt`. The
list was generated before compiling the library by `find_missing.rs`, which
scans Rust sources for literal relative file references and checks each against
the pinned commit. This is a source snapshot, not a proof that every possible
feature or test input has been included. The actual build adds those files
before the library is compiled. [pcc:unverified]

The attempted build is offline, locked, release, `--no-default-features`, one
job, low CPU and I/O priority, 4 GiB virtual memory per process and a 900-second
timeout. Those limits protect unrelated workloads on the shared machine. Its
result is a build outcome, not a benchmark and not evidence of elapsed-time
performance. A successful artifact must be hash-recorded and used in a
separately frozen Rust replay; a failure or timeout remains an open build
limitation. Hardware counters and isolated timing remain unavailable.

To reproduce from the repository root with local Cargo dependencies cached:

```sh
research/summation_split_source_build_20261207/build.sh /absolute/path/to/new/build-directory
```

This records source hashes, Rust version, Cargo metadata, build log, and exit
status. It requires the pinned commit to exist in the local repository and
uses only a newly created build directory. Dependencies are not downloaded;
the cached registry inputs and Rust toolchain must be independently verified
for a full supply-chain reproduction. [pcc:unverified]

The first capped attempt reached `crypto_lib` but exited 101 because
`tools/generalized-rootfinder/src/solver.rs` referenced the missing sibling
`field.rs`. Its [log](attempt1-build.log) and
[exit status](attempt1-exit-status.txt) are retained. The export procedure now
includes the complete tracked `tools/generalized-rootfinder/src` directory
from the same commit. The literal-reference discovery helper did not descend
into newly extracted auxiliary Rust files. The failed build's compiled
dependencies can be reused in the existing scratch directory after restoring
that directory from the pinned commit; a clean reproduction uses the amended
script. [pcc:unverified]

The second attempt restored the nested module and reached a later library
input, `forward-dual.json`, which is referenced through a multiline
`concat!(env!("CARGO_MANIFEST_DIR"), ...)` and was not found by the literal
relative-path scan. The compiler also aborted at the 4 GiB virtual-memory
limit. Its [log](attempt2-build.log) and
[exit status](attempt2-exit-status.txt) are retained. The export now includes
that tracked input from the same commit. A third attempt uses a 6 GiB
per-process virtual-memory cap, one low-priority job, and the same 900-second
timeout; the first two attempts used 4 GiB. This is a build attempt, not a
performance measurement. [pcc:unverified]

The third attempt included the missing tracked input but the compiler again
aborted on allocation at the 6 GiB virtual-memory cap. Its
[log](attempt3-build.log) and [exit status](attempt3-exit-status.txt) are
retained. A fourth attempt raises the per-process virtual-memory cap to 8 GiB,
retaining the single low-priority job and 900-second timeout. The host reported
16 GiB available memory immediately before this decision; the limit bounds
virtual address space, not actual resident memory. [pcc:unverified]

The fourth attempt also aborted on compiler allocation at the 8 GiB
virtual-memory cap; its [log](attempt4-build.log),
[exit status](attempt4-exit-status.txt) and
[resource summary](attempt4-resources.txt) are retained. The peak resident
set was 6,896,704 KiB. The host reported 16 GiB available after the compiler
exited. A fifth attempt permits 10 GiB of virtual address space, retains one
low-priority job and the 900-second timeout, and will be monitored for impact
on the shared host. [pcc:unverified]

The fifth release attempt also exceeded its 10 GiB virtual-memory cap; its
[log](attempt5-build.log), [status](attempt5-exit-status.txt) and
[resource summary](attempt5-resources.txt) are retained. Peak resident memory
was 8,884,368 KiB. To seek correctness-only source evidence without raising
the cap, a sixth attempt reuses the same source and dependencies but invokes
`cargo rustc --lib --release --no-default-features -- -C opt-level=0`, keeping
one low-priority job, 10 GiB virtual-memory cap and 900-second timeout. This
changes optimization of the root library and cannot reproduce or establish
production performance. [pcc:unverified]
