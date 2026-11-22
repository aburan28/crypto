# RCKangaroo integration and host database optimization

This bundle builds RetiredCoder's secp256k1 interval solver from pinned,
locally retained sources, runs bounded single-target jobs, and independently
checks every returned scalar. It also replaces the host distinguished-point
database's whole-table bookkeeping scans with a maintained record count and
an occupied-bucket list.

Upstream: <https://github.com/RetiredC/RCKangaroo>, commit
`618473acd7f5e696be5ec4f8377c18cc55c1361c`. The upstream GPLv3 license,
copyright notices, complete source snapshot and supplied CUDA cubins are
retained in `vendor/`. `upstream.json` records original and local SHA-256
digests. `patches/` records the local changes separately. GPU arithmetic,
walks and the supplied cubins retain their upstream bytes.

## Build and solve

Run these commands from this directory on an x86-64 Linux CUDA host:

```sh
python3 build.py --destination /tmp/rckangaroo-optimized --cuda-root /usr/local/cuda-12.8
python3 runner.py --executable /tmp/rckangaroo-optimized/build/bin/rckangaroo \
  --pubkey 0279be667ef9dcbbac55a06295ce870b07029bfcdb2dce28d959f2815b16f81798 \
  --start 1 --range-bits 32 --gpu 0 --dp-bits 14 \
  --timeout 300 --max-multiplier 5 --artifacts /tmp/rckangaroo-check-001
```

Both destinations must be new. `build.py` verifies every vendor hash before
copying sources and writes a build receipt. `--variant upstream` reverses
both patches and checks every restored file against the original byte hash.
`--source-only` prepares either source tree without a compiler or GPU.

The runner supports compressed/uncompressed SEC1 public keys and intervals
`[start, start + 2**range_bits)` with `32 <= range_bits <= 170`. It validates
the point and scalar bounds, selects explicit GPU devices, applies operation
and wall-time caps, and retains request, log and result artifacts. Every
answer is checked using independent Python scalar multiplication. Its
`process_seconds` includes launch and shutdown; `online_seconds` remains
null until the upstream executable exposes the required online boundary.

## Optimization

Upstream's `GetBlockCnt()` visits all `256**3 = 16,777,216` buckets each
time it reports a count. The optimized version updates `record_count` on
insertion and load and returns it directly. Duplicate lookups leave the
count unchanged. `Clear()` visits only occupied buckets and the 256 memory
pools, then resets the count. This adds a 4-byte index per occupied bucket,
plus vector capacity retained across clears; constructor initialization
and the on-disk bucket order retain the upstream layout.

The loader records occupied buckets as it allocates them. Short reads reject
the file and clear partially loaded state, including allocations. Valid
database files retain the same serialization. The host portability patch
replaces x86 SHRD/SHLD helpers with equivalent unsigned 128-bit expressions
and makes the database translation unit testable on ARM64. The complete
GPU solver still uses upstream's x86 arithmetic intrinsics.

## Reproducible checks

```sh
python3 validate_host.py --output /tmp/rckangaroo-host-check --benchmark
```

The frozen `PROTOCOL.json` specifies the mechanism, baseline, invariants,
inputs, repetitions and caps. The runner builds the same deterministic trace
against upstream-plus-portability and the optimized database. It checks
lookup/duplicate behavior, clear/reuse, a 65,535-record bucket, byte-identical
snapshots, and cross-loads in both directions. Both builds run under ASan
and UBSan; the candidate also rejects truncated files. Raw commands, compiler
version, source hashes, outputs, failed runs and diagnostic timings remain
in `receipt.json`.

Optional timings alternate reference/candidate order over five repetitions
at 256, 4,096 and 65,536 records and separate insertion, 16 count queries
and clear. Local host timings are exploratory component diagnostics; the
reported end-to-end speedup remains null.

For actual CUDA correctness, build an upstream executable as well, then run:

```sh
python3 build.py --variant upstream --destination /tmp/rckangaroo-upstream
python3 validate_gpu.py \
  --upstream /tmp/rckangaroo-upstream/build/bin/rckangaroo \
  --optimized /tmp/rckangaroo-optimized/build/bin/rckangaroo \
  --gpu 0 --output /tmp/rckangaroo-device-pairs
```

This freezes five known-scalar public points in 32-bit intervals, alternates
the two executables on each point, checks all recovered scalars, and retains
device information and every outcome. It measures process-level diagnostics.
A single-target online performance comparison additionally needs online
timer instrumentation and the repository's resource/noise receipts.
