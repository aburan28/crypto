# Batched tangent-cone specialization timing

This diagnostic extends [PR #7289](https://github.com/isogeny-labs/crypto/pull/7289).
The workload is 58 sign-deduplicated, preselected kernel witnesses across
the eight rational cubic pencils archived in
[PR #6960](https://github.com/isogeny-labs/crypto/pull/6960). The benchmark
lists the parameters at which those witnesses specialize to zero.

The tangent-cone arm uses the lower-degree sign representative, removes
variables forced to zero by multiplicity at the origin, solves the compact
interpolation matrix, and extracts its tangent cone. Each selected witness
is already known to vanish at the source parameter. That supplies a
projective root and leaves an affine polynomial of degree at most two.
The program includes per-pencil inverse and square-root tables.

The direct arm evaluates every rational projective pencil parameter and
reuses tables of small multiples of the eight marked points and the
hyperplane class across all witnesses on each member. It performed 1,791,395
nontrivial group additions. It is a cached pointwise comparator.

Both arms matched all 117 archived root locations. Interpolation also
matched their multiplicities. The pointwise comparator verified root
locations only. The same scratch programs assert the archived lists while
running. The compact arm assembled 147,864 matrix entries and performed
3,708,546 elimination cell updates.

| Arm | Minimum ms | Median ms | Maximum ms | Runs |
| --- | ---: | ---: | ---: | ---: |
| Compact tangent cones | 10.702 | 11.899 | 14.333 | 10 |
| Cached pointwise | 220.889 | 229.411 | 256.999 | 10 |

The ratio of medians was 19.28 on one pinned AMD EPYC 9V74 CPU, using GCC
14.2.0 and `-O3 -std=c++17 -Wall -Wextra -Werror`. Runs alternated order
after one warm-up pair. The interval is subprocess wall time and includes
input parsing, setup, root evaluation, and verification. Archive input
conversion and witness selection were outside the interval.

The private record is `EXP-SURFACE-TANGENT-VS-DIRECT-BATCH-20261208`.
Its scope is enumerating specialization roots for known witnesses. This
experiment did not select witnesses for a held-out target or compare to a
symbolic batch baseline.

## Replay identities

| Artifact | SHA-256 |
| --- | --- |
| Compact source | `1924dcda03f43f7b2c7cbb246e1c2df91fba2e92c96362d3b9cbb30b56208734` |
| Compact input | `81e4245567668e1677073a279cea22c38a95c9e83941771d27137c9d915cdd67` |
| Compact output | `f3e2fd12fadeff55d6f23628f98da9d88a5fd097f46e43394d7ba9963a58272b` |
| Direct source | `f629a21f0f60d74fe70e59751338be1f37c0a734fe571e4e525086dadb86e875` |
| Direct input | `11529b9ec12a4e8ccc97322a1daf40e6f6e0a40f3858606a0810b7c119f106c9` |
| Direct output | `a1c9284142cab17b4c2a075f87a0972b7f349f5e424fd9ee07da025bedacc33a` |
