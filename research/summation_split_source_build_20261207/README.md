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

The sixth, root-library `opt-level=0` attempt also failed under the 10 GiB
virtual-memory cap while creating encoded Rust metadata. Its
[log](attempt6-build.log), [status](attempt6-exit-status.txt) and
[resource summary](attempt6-resources.txt) are retained. No library artifact
was produced. The cap applied to virtual mappings as well as resident memory.

A producer-written [Rust snapshot verifier](verify_snapshot.rs) checked all
4,458 regular files actually present in the exported source tree against Git
blobs at the pinned commit. Its [summary](snapshot-check.txt),
[paths](snapshot-paths.txt), [Git hashes](snapshot-git-hashes.txt), and
[mutation control](snapshot-mutation.log) are retained. This verifies the
files present, not that the snapshot contains every input a build may need.
[pcc:unverified]

A seventh attempt uses the same source and cached dependencies, with optimized
release settings, but runs inside a temporary user systemd scope rather than a
virtual-address limit: `MemoryMax=9G`, `MemoryHigh=8G`, `MemorySwapMax=0`,
`CPUQuota=100%`, one low-priority Cargo job and a 900-second timeout. A small
scope probe confirmed these effective cgroup settings. This caps actual scoped
memory and prevents the build from using swap while allowing address mappings;
it does not alter system-wide settings. [pcc:unverified]

`build-cgroup.sh` reproduces this continuation on an already exported build
directory, rechecking every present source file first. It needs a user systemd
manager with delegated memory and CPU controllers. Its outcome is a build
result, not a timing benchmark. A successful library still needs a separately
frozen Rust replay and uncontended timing.

During the seventh attempt, the compiler reached approximately 8.35 GiB of
scoped memory and recorded over 30,000 `memory.high` throttling events without
hitting the 9 GiB hard limit. The planned adjustment raises only `memory.high`
to 8,960 MiB (8.75 GiB), keeping the 9 GiB maximum, no-swap setting, CPU
quota, priority and timeout. The reproduction script starts at the adjusted
high-water mark; the original run began at 8 GiB. [pcc:unverified]

The seventh attempt stopped with exit 143 after the kernel killed processes in
its 9 GiB scope. The scope reported `oom-kill` and a 9 GiB memory peak; its
[status](attempt7-scope-status.txt), [build log](attempt7-build.log),
[exit status](attempt7-exit-status.txt), and
[high-water adjustment](attempt7-scope-adjustment.txt) are retained. The
`time` output was empty because the scoped process was terminated. No
source-built library was produced. [pcc:unverified]

An eighth attempt is planned with a 10 GiB hard cgroup memory limit and
9,728 MiB high-water mark, still no swap, one CPU, low priority and the same
900-second timeout. After attempt seven, the host reported 16 GiB available.
The maximum limits all processes in this scope and does not alter system-wide
settings. `build-cgroup.sh` now accepts an existing absolute build directory
and a unique run label, retaining each attempt's files separately. This is a
build attempt, not a timing measurement. [pcc:unverified]

The eighth attempt was manually stopped after host `MemAvailable` fell to
approximately 4.2 GiB while the compiler was near its 10 GiB hard limit. Its
[journal](attempt8-scope-journal.txt), [build log](attempt8-build.log),
[exit status](attempt8-exit-status.txt), and
[snapshot check](attempt8-snapshot-check.txt) are retained. The scope reported
a 9.7 GiB peak and no completed library artifact; stopping it restored host
availability. This was a deliberate stop, not an out-of-memory verdict.
[pcc:unverified]

For a later retry, the continuation script monitors host `MemAvailable` every
five seconds and stops only its own named scope if availability falls below
5 GiB or cannot be read. It retains the 10 GiB hard scoped limit, no swap,
one CPU, low priority and 900-second timeout. This operational threshold
protects the shared host and is not a benchmark admission rule. The fresh
40-case panel remains unused by any solver. [pcc:unverified]

The guard checks available memory before launching Cargo and during the run.
A low-memory preflight leaves the scope unstarted; a later guard event stops
only the uniquely named scope and records exit 125. Both paths passed local
mocked-command checks, and a real short named-scope probe passed. The guard is
not a substitute for the separate isolated benchmark admission check.

Run `test-build-guard.sh` to exercise the low-memory and unreadable-memory
preflight cases and an unreadable-memory event during a mocked build. The
mocked commands start no real build or scope. An unreadable memory reading
fails closed and records exit 125 rather than leaving a build unmonitored.

A separate `correctness` mode of `build-cgroup.sh` requests root-library
`-C opt-level=0` under a 9 GiB memory maximum and 8.5 GiB high-water mark,
with no swap, one CPU and the same host-availability guard and timeout. It
reuses the pinned source and cached dependencies. A successful artifact can
support a separately frozen correctness replay, but its changed optimization
profile cannot establish production performance. Run it with a unique label:

```sh
research/summation_split_source_build_20261207/build-cgroup.sh /absolute/path/to/existing/build-directory LABEL correctness
```

The guard's mocked tests also check that this mode selects the intended memory
limits and compiler argument. [pcc:unverified]

The bounded correctness attempt was stopped automatically when host available
memory fell below 5 GiB. It returned guard status 125; systemd reported an
8.7 GiB scope peak and no completed library artifact. Its
[build log](correctness9-build.log), [status](correctness9-exit-status.txt),
[guard record](correctness9-memory-guard.txt),
[scope journal](correctness9-scope-journal.txt) and
[snapshot check](correctness9-snapshot-check.txt) are retained. This was a
host-protection stop, not an out-of-memory verdict. The fresh 40-case panel
remains unused by any solver. [pcc:unverified]
