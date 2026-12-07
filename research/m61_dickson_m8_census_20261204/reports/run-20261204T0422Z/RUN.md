# Frozen native m8 E40 toy census: run record

Date: 2026-12-04 UTC. This is a descriptive record of the single
[preregistered](../../PROTOCOL.md) p8191/B32 census. The evidence directory
label `0422Z` was chosen before launch; the actual native start in the
immutable summary was **04:20:19.762 UTC** and finish was **04:20:20.004
UTC**. All numerical results here are `[pcc:unverified]` under the
repository claim policy. The [interpretation](../../REPORT.md) is separate.

## Source, inputs and launch

- Frozen source HEAD `a9b92095562cf189bc6d52eea37fed65ceb39b60`, already
  pushed to draft PR #6746 before launch. The initially registered
  p131071/B32 input was superseded in commit `a9b9209556` before any
  scientific call, after a native non-relation sizing probe.
- Fixed `E/F_8191: y²=x³−3x+40`, `D_32`, canonical smaller y,
  signed distinct x-columns, and `R=G` selected by the deterministic
  coordinate scan in the protocol. One Rust thread, 512 MiB `RLIMIT_AS`
  and 120 s wall cap for each child. No process reached either cap.
- Benchmark record
  [`20261204T0419Z-m61-dickson-m8-toy-p8191-b32`](../../../../benchmarks/records/20261204T0419Z-m61-dickson-m8-toy-p8191-b32.json)
  pins the clean source commit and exact launcher command.
- Native panel runner invoked through `tools/benchrec.py run`; it copied the
  verifier into an immutable mode `0555` qualifier, wrote distinct build and
  pre-call manifests, ran verifier and producer planted self-checks, then the
  census and independent verifier, and finally wrote the post-call manifest.
  The independent verifier scanned all field x values and used Jacobian
  group arithmetic. The producer used torus roots and affine arithmetic.

| Bound object | SHA-256 |
|---|---|
| Protocol | `71ee759d552934f543db677783ed6c4aee2afc98e9e834a2afb5331b080a750a` |
| Producer source (main.rs, Cargo.toml, Cargo.lock) | `1d7867e6b19e332f9e3ceb969bfbe89aaf917af540f9e66860619499c7b48674` |
| Verifier source | `6291dfb07c853fa66228648bb6be4bed9563fc363e5638c0ac15dcd92becd7c5` |
| Runner source | `23ad0fa9251c1475e9f656bee34170ec45e4520f1dbf2b262d243dfad05413f1` |
| Producer release executable | `b52a8f524525d0dbe4a3e988a7d033e4cff63984cc1195a6cb2f3086d9bbc3e0` |
| Copied verifier qualifier | `cbf43acffc54ffd47218fb28a7a35020a7ef9c0701fba3a7784d4dfd2eb8982a` |
| Build / pre-call / post-call manifests | `ba84df65a0b49a18f2f36eeebae66255a7b3e8b93c743b3e74096db49a2eaa46` / `9e36b61fab499f00f6e2a4477dd043a8b54b5609eaa425aac7ca4fb7134a1f81` / `0ea38df08b35c17051b7913bdcaa9a1c5f3411db32793295cf77449fbeb0d9ec` |
| Census JSON / panel summary | `8aaa84d1abc6d8082348c9a62902377468d95e01661f1e0560af022b3d214cd1` / `836d909d38f230a45c30d6d5e2d1791c1a0993ec15ac52ededd890f58558b407` |

The [build](../../evidence/p8191_b32_20261204T0422Z_packed/raw/custody/build_manifest.json),
[pre-call](../../evidence/p8191_b32_20261204T0422Z_packed/raw/custody/pre_call_manifest.json),
and [post-call](../../evidence/p8191_b32_20261204T0422Z_packed/raw/custody/post_call_manifest.json)
manifests are distinct and create-new; the pre-call manifest was not
replaced. The native analysis, stored as
[`analysis.json.gz`](../../evidence/p8191_b32_20261204T0422Z_packed/packed/analysis.json.gz),
checks raw hashes and reports `custody_valid=true` and
`verified_complete`. The host was Linux 6.18.64 x86_64, AMD EPYC 9V74,
Rust 1.100.0; the benchmark record reports no dedicated isolation.

The post-run [Rust packer](../../evidence_pack/README.md) did not change
the local raw folder. Its
[manifest](../../evidence/p8191_b32_20261204T0422Z_packed/manifest.json)
(SHA-256 `23c2515ceed934d732c9247d24ed8c17d3a2f0fd11ecae7ab05d8628af4e0d5c`)
records exact original lengths/hashes for 19 nonbinary raw files and
packs them into components under 64 KiB. The copied verifier executable
is omitted from Git; its original 721,632-byte length and
`cbf43acf...` hash are pinned. Packer `verify ARCHIVE RAW` and an
actual `unpack ARCHIVE /tmp/... QUALIFIER` followed by `verify` both
passed byte for byte. The independent
[archive audit](../../evidence/archive_audit_p8191_b32.json)
(source SHA-256 `0c905aa06f8424942d1bcebd876a63d0edc3730a02f5149f350c625628270f0a`,
receipt SHA-256 `f4ed50b2c2e578355893efd1022f2bf10c98fc2ccb2fa4c9ffdbf290a1cdeec7`)
passed on the packed archive. It pins all 19 original text-file hashes,
checks every compressed and copied component, then rechecks the recovered
1,385-row census metadata. It is separate from the pre-call qualifier.

## Calls and exact output

| Call | Exit / timeout | Wall | CPU user + system | Peak RSS |
|---|---:|---:|---:|---:|
| Copied verifier self-check | `0 / false` | 20.508 ms | 0.989 + 0 ms | 1,300 KiB |
| Producer self-check | `0 / false` | 22.553 ms | 0 + 5.071 ms | 1,452 KiB |
| Exact signed census | `0 / false` | 100.904 ms | 80.109 + 7.951 ms | 11,364 KiB |
| Independent verifier replay | `0 / false` | 61.112 ms | 52.580 + 3.761 ms | 9,892 KiB |

The full producer JSON is preserved as
[`census.json.gz`](../../evidence/p8191_b32_20261204T0422Z_packed/packed/census.json.gz)
with original SHA-256 pinned in the
[archive manifest](../../evidence/p8191_b32_20261204T0422Z_packed/manifest.json). It
records 32 Dickson roots, 18 lifted base columns, group order 8,024,
largest prime 59, cofactor 136, and coordinate residual `(2228,404)`.
Its explicit table contains 48,960 signed four-sums and 48,960 complement
lookups. It counted 297,521 raw matches, rejected 200,571 overlapping
four-tuples, and retained 96,950 disjoint matches, exactly 70 for each of
the 1,385 unique eight-column rows. All 18 columns appear; the row matrix
has rank 18 over `F_59`. The independent
[verifier stdout](../../evidence/p8191_b32_20261204T0422Z_packed/raw/checks/verify.stdout)
agrees on the 1,385 row set, rank and full coverage, section identities,
and 1,385 projected known-log checks.

The signed distinct tuple universe is 11,202,048, giving the uniform-sum
heuristic `λ₈=11,202,048/8,024=1,396.0678`. The observed `u` histogram
has 1,275 distinct values and maximum bin four: 1,171 singleton bins,
99 doubletons, four tripletons and one quadrupleton. Its 117 pair
collisions are close to the independent-uniform baseline 117.0089; that
baseline is not a certificate for larger fields or joint coefficients.

## Full cost ledger and limitations

| Producer phase | `F_8191` multiplications | Inversions | Group-add calls |
|---|---:|---:|---:|
| Root and base construction | 1,664 | 3 | 0 |
| Exact curve-order scan | 212,897 | 0 | 0 |
| Deterministic generator scan | 506 | 16 | 19 |
| Explicit four-sum table | 3,964,800 | 146,842 | 195,840 |
| Complement search and row replay | 1,583,139 | 58,634 | 60,040 |
| Section recovery and divisibility | 1,546,047 | 11,080 | 0 |
| Projected subgroup log replay | 5,781 | 200 | 221 |
| **Total** | **7,314,834** | **216,775** | **256,120** |

Inversions are reported separately but their exponentiation
multiplications are already included in the multiplication column. Rank
over `F_59` added 176,598 multiplications and 18 inversions. The 48,960
table payloads occupy 1,566,720 bytes before map/vector/index overhead.
The verifier independently recomputed row mathematics, but did not
independently instrument these producer field-operation counts.

The frozen verifier's adversarial post-run check rejected one-field
mutations of a row label, section coefficient, rank and full `u` histogram.
It accepted mutations of redundant `u_distinct`, `u_max_bin`, `roots`,
`partition_multiplicity` and `four_table_payload_bytes` receipt fields.
The original frozen receipt is unchanged and hash-bound. A separate
[post-run native audit](../../evidence/p8191_b32_20261204T0422Z_packed/raw/postrun_audit.json)
(source SHA-256 `e282ccef9133d334ad1e465198d26991f988b512a136556943b4abcf25fb6d89`,
receipt SHA-256 `66130e80dd09e87d9402d5531d9eb9708d1bba45ed1fb2ef835f87768232ab8b`)
independently checked the original roots, signed four-entry count, byte
identity, rank, coverage, 70-fold multiplicity, and row-derived `u`
histogram/distinct/peak; its tests reject mutations of the deficient
fields. It does not replace the pre-call qualifier or remeasure operations.
The fundamental remaining algorithmic cost is
the explicit `Θ(B⁴)` four-sum reference, with no fast target-guided
extractor, sparse-log solve, or arbitrary-target descent demonstrated.

![Exact m8 reference cost and coefficient occupancy](../../figures/m8-toy.png)
