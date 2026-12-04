# Frozen E40 coordinate-filter control: run record

Date: 2026-12-04 UTC. This is the descriptive record for the one
source-frozen [protocol](../../PROTOCOL.md) confirmation on
`E/F_8191: y²=x³−3x+40`, `D_32` base and `D_512` middle-sum filter.
The [interpretation](../../REPORT.md) is separate. All relation and target
findings remain `[pcc:unverified]` under the repository claim policy.

## Source, input and launch

- Frozen source HEAD: `4d583cb6e38f7c3d7c0a1fa195bc9a6450d8c801`,
  committed before this scientific call. The runner confirmed the protocol
  and all three crate sources/locks were tracked and clean. The benchmark
  record marked the *whole checkout* dirty because the prior invalid
  launcher record and progress files were uncommitted; the scientific
  source directory was clean and hash-pinned pre/post.
- The committed m8 compressed truth input has SHA-256 beginning
  `30a16f03…`; the decompressed JSON presented to both children begins
  `8aaa84d1…`. Full digests are in the source-frozen protocol, build
  manifest and benchmark record.
- The Rust runner's [build](../../evidence/run-20261204T0511Z/custody/build_manifest.json),
  [pre-call](../../evidence/run-20261204T0511Z/custody/pre_call_manifest.json)
  and [post-call](../../evidence/run-20261204T0511Z/custody/post_call_manifest.json)
  manifests were distinct create-new files. It copied the **independent
  verifier** to a mode-0555 qualifier, ran both verifier and producer
  self-checks before the producer, and then performed one producer call,
  one original-receipt verifier call, one mutation-copy call and one
  rejection check. Each child had 10 s wall and 536,870,912-byte address
  space caps, with `RAYON_NUM_THREADS=1` and `OMP_NUM_THREADS=1`.
- Linux 6.18.64 x86_64, AMD EPYC 9V74 80-Core Processor; no dedicated
  isolation was recorded. Rust 1.100.0 compiled the release executables.
  Benchmark record
  [`20261204T0511Z-m61-m8-coordinate-filter-p8191-b32-confirmation`](../../../../benchmarks/records/20261204T0511Z-m61-m8-coordinate-filter-p8191-b32-confirmation.json)
  pins the command and raw files.

| Bound object | SHA-256 prefix |
|---|---|
| Protocol | `197b918f2ea8…` |
| Producer / verifier / runner crate source | `d6a4135494ba…` / `9e2445499b7c…` / `0654bf2e22f2…` |
| Producer executable / copied verifier qualifier | `bb139d154a9f…` / `88941f213e4b…` |
| Build / pre-call / post-call manifests | `6b8acc41f17f…` / `0b4955f38e58…` / `99ebdc38188e…` |
| Producer / independent verifier stdout | `a97f6511fca6…` / `a7210665afa3…` |
| Panel summary | `4b42af1eff32…` |

The linked custody manifests and panel summary carry all full digests;
the prefixes above keep the PDF table readable.

The [panel summary](../../evidence/run-20261204T0511Z/panel_summary.json)
reports `verified_complete`, `custody_valid=true`, and no timeout or
address-space censor. The copied verifier executable is omitted from Git;
its source, bytes and mode are hash-pinned in custody manifests. Raw
nonbinary call receipts and outputs are retained under the evidence path.
The benchmark record's content-addressed S3 URIs are metadata; upload was
unavailable in this environment (`uploaded=false`).

## Calls and controls

| Child call | Exit / timeout | Wall | User CPU | Peak RSS |
|---|---:|---:|---:|---:|
| Copied verifier self-check | `0 / false` | 5.542 ms | 1.272 ms | 1,284 KiB |
| Producer self-check | `0 / false` | 5.432 ms | 1.132 ms | 1,180 KiB |
| Explicit filter producer | `0 / false` | 18.596 ms | 16.767 ms | 6,692 KiB |
| Independent verifier | `0 / false` | 26.018 ms | 23.965 ms | 7,684 KiB |
| One-field mutation copy | `0 / false` | 6.304 ms | 1.339 ms | 1,284 KiB |
| Mutated-row refusal | `1 / false` | 25.715 ms | 24.537 ms | 7,748 KiB |

System CPU was recorded as zero for these short child calls. The wrapper
wall figures include its polling overhead; they are not a matched-rho
comparison or a separately timed target-query phase.

The producer [stdout](../../evidence/run-20261204T0511Z/calls/producer.stdout)
records 512 `D_512` roots, 548 rational points over them, 18 fixed
partitions, 14,976 explicit middle joins, 750 first and 319 translated
second filter hits, 1,448 sign-blind proxy candidates, 335 unfiltered
relation occurrences and 26 filtered occurrences. There are 25 distinct
rows, rank 18/18 over `F_59` and full 18-column coverage. The independent
[verifier stdout](../../evidence/run-20261204T0511Z/calls/verifier.stdout)
rebuilt every partition, compared exact signed row IDs with the complete
1,385-row m8 census, replayed point sums, solved and checked projected
base logs, and verified the held-out coordinate target. The first target
partition tested 256 second joins including misses, found two witnesses
and recovered `d=21 mod 59`, checked by `[d]G=Q`.

The [mutation-copy output](../../evidence/run-20261204T0511Z/calls/mutation_copy.stdout)
records one sign-field change in a copied aggregate row ID. The unchanged
qualifier's [stderr](../../evidence/run-20261204T0511Z/calls/mutation_refusal.stderr)
identified the missing original and added mutated row ID, exited 1, and
left the original producer stdout unchanged. The mutated receipt SHA-256
begins `c32fcd85…`; its full digest is in the panel summary.

## Full cost boundary and earlier invalid launcher

The 14,976 count covers only explicit middle pair tests:
`18·(24²+16²)`. The producer additionally built 1,440 signed pair-list
entries, translated 4,608 second sums, and performed 9,618 extra
`A−B` additions for its sign-blind proxy. These loop components invoke
30,642 point additions before the held-out query's 512 additions. Root
scans, Dickson evaluations, truth-census comparison, replay, rank and
scalar checks remain charged conceptually but have no complete operation
counter in this source. The toy unfiltered reference map stores 576
first-join entries per partition; extrapolating it gives `Θ(B⁴)` memory.
Explicit discovery remains `Θ(B⁴)` time even if that audit map is removed.

An earlier [invalid benchmark record](../../../../benchmarks/records/20261204T0510Z-m61-m8-coordinate-filter-p8191-b32.json)
documents a launcher that exited before any child call because the parent
evidence directory had not been created. It produced no qualifier,
producer or scientific receipt and was closed `invalid`. The fresh
`0511Z` call above is the sole scientific panel. This study does not
measure M61 performance, matched rho, or the missing implicit pair finder.

![Exact toy filter and M61 conditional cost](../../figures/coordinate-filter.png)
