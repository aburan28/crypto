# Pencil-discriminant local toy execution

**Date**: 2026-12-10

**Execution PR**: https://github.com/isogeny-labs/crypto/pull/7611

**Status**: two frozen public toy cases executed locally; all results
`[pcc:unverified]`.

## Scope and execution record

The native Rust harness ran on a local arm64 host with rustc 1.93.1. The runs
were non-isolated correctness/mechanism diagnostics, not benchmarks. No wall
time is reported and no cross-unit cost ratio is inferred.

The checkpoint upload token remained expired at `2026-12-01T17:10:14Z`. The
user explicitly authorized a one-time checkpoint bypass for the two local cases
and the required deterministic replay. No checkpoint upload succeeded, no EKS
job was submitted, and the bypass was not used for any other workload.

Before execution, `cargo test --release` passed all seven tests. The exact
frozen inputs are in `seed-manifest.json`; no target scalar or private key is
used.

## Inputs and controls

| case | p | seed | curve `(a,b)` | curve points | sampled | net rank | degenerate | discriminants | degree |
|:--|--:|--:|:--|--:|--:|--:|--:|--:|:--|
| development | 127 | 20261210 | `(78,118)` | 126 | 32 | 3 | 1 | 31 | 12 for all 31 |
| holdout | 8191 | 20261211 | `(3941,6265)` | 8138 | 32 | 3 | 0 | 32 | 12 for all 32 |

| case | basis covariance | planted gcd | malformed control | replay |
|:--|:--|:--|:--|:--|
| development | pass | pass | pass | byte-identical |
| holdout | pass | pass | pass | not replayed |

The replay is a same-source deterministic check, not an independent replay.

## Observed outcomes

| case | spectrum collisions | coordinate-artifact gcd pairs | common-frame shared pairs | shared roots | relation candidates | exact relations | harness verdict |
|:--|--:|--:|--:|--:|--:|--:|:--|
| development | 0 | 9 | 2 | 4 | 4 | 0 | `negative_for_shared_factor_relation_inverse` |
| holdout | 0 | 0 | 0 | 0 | 0 | 0 | `inconclusive_no_shared_factor` |

| case | direct reference relation checks | discriminant evaluations | resultant determinants | gcd calls |
|:--|--:|--:|--:|--:|
| development | 7440 | 403 | 403 | 465 |
| holdout | 7936 | 416 | 416 | 496 |

These counters are reported in their native units and are not combined into a
headline cost.

## Interpretation at the measured scope

- **Development, p=127:** nine raw gcd matches were classified as coordinate
  artifacts. Two common-frame shared-factor pairs produced four relation
  candidates, but zero candidates passed the exact `Q+R+P=O` curve-arithmetic
  check. This is the protocol's negative shared-factor-inverse outcome for this
  case, not a universal nonexistence result.
- **Holdout, p=8191:** no common-frame shared factor was observed, so the
  shared-factor inverse was not exercised. The harness's
  `inconclusive_no_shared_factor` verdict is retained even though all three
  controls passed.
- **Lead closure:** positive closure is not established. The run covers two
  sizes rather than three consecutive development sizes plus fresh holdouts,
  recovers no exact relation, and supplies neither sufficient relation rank nor
  the fully charged candidate/reference `C/R <= 0.90` comparison. No matched-rho
  or end-to-end performance conclusion is made.

![Observed pencil-discriminant outcomes](results.svg)

## Reproduction

From `native/pencil-discriminant/`:

```sh
cargo test --release
cargo run --release -- --p 127 --seed 20261210 --max-points 32 \
  > ../../runs/development-p127.json
cargo run --release -- --p 8191 --seed 20261211 --max-points 32 \
  > ../../runs/holdout-p8191.json
cargo run --release -- --p 127 --seed 20261210 --max-points 32 \
  > ../../runs/development-p127.replay.json
cmp ../../runs/development-p127.json \
  ../../runs/development-p127.replay.json
```

SHA-256:

```text
2cbd2889efecafca714f6316f71af665401b9cdf6837235d1b4f1a4d62bd75f0  development-p127.json
2cbd2889efecafca714f6316f71af665401b9cdf6837235d1b4f1a4d62bd75f0  development-p127.replay.json
0b9e54011253619af594f36e355aef6d8cc6178c3262b8024510adf0379786b7  holdout-p8191.json
```

The small raw JSON and stderr files remain loose under `runs/` because this
report and its reproduction commands name the individual records. `results.typ`
is the PDF source; `results.svg` and `results.png` come from the same observed
values. No number in the visual is computed from another number in the report.
