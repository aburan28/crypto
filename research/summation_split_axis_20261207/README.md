# Rust tensor contraction loop-order experiment

The candidate moves the domain-coordinate and exponent loops outside the
prefix loop, so a coordinate power is computed once and reused across
prefixes. It retains the existing checked accumulation bound and preserves
the exponent order of updates to each output. The baseline and candidate are
source copies compiled as sibling modules in one Rust example; both use the
same production-library helpers. The candidate is experimental and is not
integrated into the production solver.

## Frozen panel and comparison

Before the first solver replay or profile, the panel is fixed at 20 S4
systems: one seed for each combination of prime 4099, 8191, 65519,
2147483647, or 4294967291 and domain width 4, 6, 8, or 11. The generator
uses the curve `y² = x³ + x + 1` and checks a nondegenerate planted relation.
For decimal P and W, each public seed is the unsigned big-endian integer in
the first eight bytes of SHA-256 of the exact ASCII string without a newline:
`split-domain-axis-confirm-v1|master=71a8f3c26de90b45|prime=P|width=W|replicate=0|stream=fixture`.
SplitMix64 and the generator are defined in the retained Rust sources.

| File | SHA-256 |
| --- | --- |
| `manifest.rs` | `fee044c002ed7d082c77e9275fdb02b8596312f970951d57af11514c49186e37` |
| `seeds.tsv` | `261416e99e0aab7dbc1c5e77912607082f3330bd84bf9bb532a7871474f7fbc2` |
| `generate.rs` | `915f38dab242d1ad3bd0aad32ec9fb144298051505df271c41f15628e815a884` |
| `fixtures.tsv` | `f524523846a82d694c4f9b743924353fc869b8fc48f9531eb4a198f4e13c48ff` |
| `baseline.rs` | `4330151c1626eec5170485e559bf5a3e83d9226b98da1f7dda5b2647aced22d1` |
| `axis_reorder.rs` | `0ff4fe28f7ecb2fcfad1496edcc0ee32ef53a9fb243bc1ee08cd0a851f58959c` |
| `examples/split_domain_axis_bench.rs` | `1dedef8f0a9b853c1b19ce511b86b8597a092c193feb1fcfb9ee2aca7ad77869` |

The initial release-profile binary SHA-256 is
`97b3fdd5817b69db9e7022f5ff887c48cddf76cc03fc626fb8545b93e1b39387`.
It was built with rustc 1.100.1 and `-C opt-level=3`, linking a prebuilt
helper library with SHA-256
`ad35fa4cc0a5e1bd31bf2a3759ef57cf3261c4bdbcb1a5c049b50d52c634f22a`.
That library's complete source revision has not been independently pinned.
Observations using it are exploratory; a clean source build and independent
review are required before integrating the candidate. Even sibling modules
can differ in code generation or placement.

First run `--verify-only fixtures.tsv` to compare complete bases. Then use
Callgrind 3.26.0 with collection initially disabled and toggles
`*baseline::basis`, `*axis_reorder::basis`, and `*baseline::basis`, in that
order. Each run uses `9 fixtures.tsv`, one precheck and ten calls per arm per
case. Compare complete bases on every call, retain the digests, and count
function-inclusive `Ir`. Any output mismatch or changed repeated-baseline
count invalidates the comparison. Record all commands, profiles, CSVs, logs,
inputs, host details and hashes. Use `RAYON_NUM_THREADS=1`.

There is only one input per field/width cell. Instruction counts do not
establish a wall-clock or end-to-end solve speedup. If the host is contended,
clock fields are invalid; an isolated paired wall-time experiment would be
separate.

## Local instruction screen

The [run report](reports/run-20261207T2305Z/report.pdf) and adjacent raw
files retain the comparison. Baseline, candidate and repeated baseline
recorded 76,207,508, 69,416,834 and 76,207,508 instructions, respectively.
The candidate count was 8.911% lower for these fixed inputs. Full basis
digests matched. A producer-written Rust algebraic checker also checked the
returned bases against the grid and rejected one changed basis. The result
has not received independent review or a signed replay and is not a wall-time
claim. `[pcc:unverified]`

Recheck the saved instruction data from the repository root with:

```sh
rustc --edition=2021 -O research/summation_split_axis_20261207/reports/run-20261207T2305Z/verify.rs -o /tmp/axis-ir-verify
/tmp/axis-ir-verify research/summation_split_axis_20261207/reports/run-20261207T2305Z research/summation_split_axis_20261207/fixtures.tsv
```

The algebraic check used `examples/split_domain_algebraic_check.rs` with the
fixture TSV and the run's `verify.csv`; its output and mutation diagnostic are
retained alongside the profiles. The locally linked checker's binary SHA-256
was `2bf15d7618cc3113290f5fc15705cd09e3c42aaa94f6b5676f93a5d5398524d1`.
