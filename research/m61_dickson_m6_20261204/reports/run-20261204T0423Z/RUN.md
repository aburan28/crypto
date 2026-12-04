# Native m6 six-column toy census, 2026-12-04 04:22 UTC

Status: **complete and independently replayed at the frozen toy scope**. Draft PR #6748;
no PCC claim, M61 execution, `Õ(B²)` extractor, or matched-rho speed claim.
The [results report](../../REPORT.md) derives the cost boundary.

![Exact toy supply and rank](../../figures/m6-toy-status.png)

## Frozen source and transport

The first pre-run source freeze `94af1d25fc` had an independent
raw-mutation control gap. An independent audit caught it **before any
m6 scientific run**. Corrected source/protocol/verifier commit
`978c96ac968e57ff014bf59289b2a4e015f665e8` was pushed to
draft #6748 before this one scientific call. Its binary and source
hashes in [pre_call_hashes.txt](../../evidence/native_census_20261204T0423Z/pre_call_hashes.txt)
equal the [post-call manifest](../../evidence/native_census_20261204T0423Z/post_call_hashes.txt).
The table shows prefixes; the manifests hold each full SHA-256:

| Artifact | SHA-256 |
| --- | --- |
| Frozen protocol | `58c6e1f81a7cdf42…` |
| Rust producer source | `1f949277b15f55a0…` |
| Rust verifier source | `c4ad903604e7945a…` |
| Release producer binary | `f853c9a3b9a00787…` |
| Release verifier binary | `735287942eb21b77…` |

The open [benchmark record](../../../../benchmarks/records/20261204T0415Z-m61-dickson-m6-census-local.json)
predates the call and pins the corrected source commit. The release
binary was invoked directly with `BENCHREC` set, under
`timeout --signal=TERM --kill-after=5s 120s` and
`prlimit --as=2147483648`. The frozen native verifier ran separately;
no Python experiment harness or replay tool was used.

Start: `2026-12-04T04:22:46.536560790Z`.
End: `2026-12-04T04:22:46.635856415Z`.
External wall: 0.099236877 s; producer exit 0.
The host was a shared five-vCPU AMD EPYC Cloud instance, with no
concurrent m8 scientific call. Local timing is diagnostic outside
EKS timing admission. [Transport receipt](../../evidence/native_census_20261204T0423Z/transport.txt)
and [raw stdout](../../evidence/native_census_20261204T0423Z/producer.stdout)
are retained. Raw stdout is 28,038 bytes, SHA-256
`761ed1433bf342ef1fdbdebfc1088a447705bfe7c730f74da0d01ea2db35aa5f`;
stderr is empty.

## All scheduled decisions

The 256 coordinate targets were `[k]G`, `k=1,...,128`, for each
`B∈{16,32}`, with `G=(0,81538)`, `#E=131017=37·3541`.
Independent scanning and generator-order checks passed. None took
the direct-base branch. Every row was a complete relation-or-miss
decision by the explicit cubic-table method.

| B | Rational columns | Signed triples | Signed six-tuples in direct truth | Hit queries | Relations | Rank mod 37 / 3541 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 8 | 448 | 1,792 | 2 | 2 | 2 / 2 |
| 32 | 11 | 1,320 | 29,568 | 27 | 29 | 11 / 11 |

The B16 direct truth has 1,792 distinct supported group elements;
B32 has 27,418. The 128-query complementary candidate counts before
the distinct-column filter were 190 and 1,615. The B16 rows do not
span its eight columns. B32's full ranks over both prime factors
yielded CRT logs for all eleven base columns; the producer checked
them by scalar multiplication of `G`.

The held-out point `Q=[257]G` was supplied to the descent routine
as coordinates. It reused the previously built B32 triple table;
`t=0` was a fresh complete six-sum miss and `t=1` was a fresh
six-sum witness, `0,1,2,3,4,6:33`, at target
`(3188,85548)`. Both calls scanned all 1,320 table entries.
The [descent receipt](../../evidence/native_census_20261204T0423Z/producer.stdout)
has `column=-`, so it was no direct-base bypass or precomputed row
reuse. The recovered log was 257. This one control supplies no
arbitrary-target expected or worst-case descent bound.

## Independent replay and refusal

The separate native verifier exited 0 in 0.073167376 s and printed
acceptance lines for both degrees. It independently reconstructed the
entire group log table for validation, scanned all x for the Dickson
base, used a Euclidean-inverse affine law to enumerate each signed
six-tuple, compared every target coordinate, exact miss/count,
all relation witnesses, ranks and the held-out descent. Its
[stdout](../../evidence/native_census_20261204T0423Z/verifier.stdout)
has SHA-256
`83bbbfc64c11370b5282e3c8929da09a12bde7414dfbe58fa8f18fd8e695e7c3`.

The verifier's `mutate` mode changed exactly one field of a copy of
the producer TSV: B16/k1 `x=0` to `x=1`; every other line and field
was byte-identical. Replaying the mutated copy exited **101** at the
target-coordinate assertion, while the unmodified copy passed.
The [mutation receipt](../../evidence/native_census_20261204T0423Z/mutation_transport.txt),
[diffable mutated TSV](../../evidence/native_census_20261204T0423Z/mutated_target_x.tsv)
and [refusal stderr](../../evidence/native_census_20261204T0423Z/refusal.stderr)
are retained. Pre/post source and binary hashes match.

## Interpretation

The producer's B16/B32 internal elapsed values were 24/67 ms, and
its field counters appear in the [results ledger](../../REPORT.md).
These timings include whole-field and direct-six validation; the
stage counters omit hash lookup/allocation and some validation.
Neither is a complete attack cost or a matched-rho interval.
The explicit table has `M=8·binom(L,3)=Θ(B³)` entries and each
coordinate query scans `M`. The exact toy rank and descent are useful
controls, but they leave the `Õ(B²)` multi-output extractor and full
M61 complexity law unbuilt.
