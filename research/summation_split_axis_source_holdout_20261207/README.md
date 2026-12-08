# Fresh Rust S4 source-replay holdout

Before generating seeds or evaluating any solver, fix 40 toy S4 systems: one
for each combination of prime 4099, 8191, 65519, 2147483647 or 4294967291,
and domain width 4, 6, 8, 11, 16, 32, 48 or 58. Each case has a separately
derived seed and polynomial; the three variable domains within a case are the
same. Width 58 yields 195,112 grid points, within the 200,000-point limit.
There is only one observation per field/width cell, so this is not a broad
workload distribution. The family uses the public toy curve `y² = x³ + x + 1`.
[pcc:unverified]

For decimal `P` and `W`, the seed is the unsigned big-endian integer in the
first eight bytes of SHA-256 of this exact ASCII string without a newline:

```text
split-domain-axis-source-holdout-v1|master=a5d91f23c47b086e|prime=P|width=W|replicate=0|stream=fixture
```

`manifest.rs` enumerates the 40 cells; `sha256.rs` is the repository's native
Rust SHA-256; `generate.rs` uses SplitMix64, selects three distinct summand
x-coordinates and a nondegenerate target, and checks the planted polynomial
relation. It was adapted from the earlier generator solely to add the four
larger widths. Its seed manifest argument is mandatory for this experiment;
the generator's old fallback seeds must not be used.

Frozen source SHA-256 values:

| File | SHA-256 |
| --- | --- |
| `manifest.rs` | `67c4e3356fc648c8f4567348e1d84aeaef1a6629da0f12e731835f9fc5e7009e` |
| `generate.rs` | `4144e3fd3ac88076dee27eb3a43deb1a29ad6ae901724f007008047b426d2466` |
| `sha256.rs` | `2bafe271f1b2f6e6eb1a100f672f81e2b16bbe30b6db29ac579c0740dfe9eddf` |

Build the manifest and generator with Rust, generate the seed manifest, verify
all SHA-256 rows against the formula, generate the fixtures, and record their
hashes and exact bytes in a commit before any solver replay. A generation
error, duplicate seed, missing cell or failed planted relation invalidates
the panel. No timing or performance observation may be used to replace a case.
[pcc:unverified]

The intended replay compares the pre-reorder prefix-major and merged Rust
implementations with equal inputs and helpers built from the source snapshot in
PR #7249. The source build is still in progress and no replay is authorized by
this plan alone: freeze the actual binary, fixture hashes, case limits,
verifiers, repeat control and complete profiling procedure first. The panel is
new relative to the earlier tuning cases; it does not independently establish
wall speed on a contended host. [pcc:unverified]

## Frozen generated panel

The seed manifest SHA-256 is
`f27504cb977594355e4a0fa58e2a96f0e2deadb52a60dbf91eedd49a72dfac31`;
the fixture SHA-256 is
`5d4e221042b573a4df612b31e8720d742d83cda15d98846a4e626f02de4869ff`.
All 40 seed digests were independently checked using `sha256sum`; no seed
matched the previously inspected 28-case panel. The Rust structural checker
`check_panel.rs`, SHA-256
`f12a9620060974ecc1219be5d9992f4d384492d269980e1347268c0185ba6455`,
checked all 40 field/width cells, domains, coefficient ranges, unique
monomials and the 195,112 maximum grid size, and rejected a mutated fixture.
The generator checked each planted relation. No solver has evaluated this
panel. These are producer checks, not independent review. [pcc:unverified]

## Replay harness preparation

The Rust [replay harness](../../examples/split_domain_axis_source_holdout.rs)
compares complete results from the pre-reorder baseline source, the linked
`crypto_lib` production function, and a sibling module compiled from the
current production source. Matching `too many points for interpolation`
refusals are recorded as censored; mismatched or other errors fail closed.
This distinguishes the actual linked function from the sibling source copy,
which can have different code generation. [pcc:unverified]

For development only, the harness was built with the earlier prebuilt helper
whose complete source revision is not independently pinned. Ten Rust tests,
including matched-refusal and error controls, passed with overflow checks;
direct Clippy passed. On the already inspected 28-case panel, all complete
bases and digests matched the retained references
([development output](development-verify.csv)). The fresh 40-case panel has
not been passed to the harness. The development binary is not a frozen
performance artifact. [pcc:unverified]

A source-built helper, actual replay binary, fixture hashes, call counts,
profiling and refusal procedure, and independent verification must still be
frozen before running the fresh panel. Wall-time comparison also requires the
repository isolation admission check to pass.
