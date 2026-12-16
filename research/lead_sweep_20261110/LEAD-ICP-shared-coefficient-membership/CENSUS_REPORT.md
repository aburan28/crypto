# Native shared-divisor-coefficient membership census

**Status:** complete deterministic correctness/yield census; `[pcc:unverified]`.
**PR:** #7797. **Implementation:** `9bc5f9e512c90b71bffb4093911d2d101246971c`.
**Execution record:** `8f94d3c443eef055a1fe6cd637fadc507fc72314`.

## Result

The native Rust execution completed the frozen 140,000-trial protocol and a second
deterministic replay. All acceptance checks pass. This establishes the tested
zero/root-point correspondence and Abel sums on these toy arms, plus agreement of
the fully split yield with the generic degree-6 model within the preregistered
limits. It does **not** establish a decomposition, solver, runtime, asymptotic, or
matched-rho advantage. A separately frozen matched native `m=3` cost control is
now justified; no such cost outcome is reported here.

| arm | trials | split | split rate | generic 1/720 | arm z (informational) |
| --- | ---: | ---: | ---: | ---: | ---: |
| p=521, seed 11 | 60,000 | 71 | 0.0011833333 | 0.0013888889 | -1.351988 |
| p=521, seed 12 | 60,000 | 88 | 0.0014666667 | 0.0013888889 | 0.511563 |
| p=1031, seed 13 | 20,000 | 28 | 0.0014000000 | 0.0013888889 | 0.042193 |
| pooled | 140,000 | 187 | 0.0013357143 | 0.0013888889 | -0.534240 |

The p=521 A/A statistic is `-1.3481876957`; its absolute value is below the frozen
4-sigma limit. A/A compares complete seeded arms, including their different seeded
curves, not a same-curve isolation estimate. The p=1031 arm has 28 split trials;
the frozen minimum of 30 applies to the pooled census, which has 187.

## Correctness and controls

- Nondegenerate root points and brute-force zero points agree exactly:
  **0 chart violations**. Both totals are 140,378.
- Fully split Abel sums are the identity on every trial: **0/187 violations**.
- Negating the first sorted summand produced **0/187** false identity sums, within
  the frozen at-most-2% negative-control limit. Zero hits give only a loose upper
  bound (about 1.6% at 95% by the rule of three); the control is not claimed to be
  more sensitive than that.
- Historical curve identities and all historical primary counts reproduce exactly.
- Degenerate charts are counted separately and excluded from the correspondence,
  split, and Abel tests: 125/126/18 trials by arm (269 total), 269 roots, and 242
  affine zero points. A degenerate `x` need not have an affine curve point, so the
  zero-point total can be smaller than the root total.
- Replay comparison: `trials_byte_equal=true`,
  `summary_semantically_equal=true`, 140,000 rows on each side,
  `verdict=replay_match`.

## Evidence

- Frozen protocol: [`NATIVE_PROTOCOL.md`](NATIVE_PROTOCOL.md), SHA-256
  `4dc471099f1564b25ed1c305bada17e13f95740fcfbc6f9213a939697b272049`.
- Frozen seeds: [`seed-manifest.json`](seed-manifest.json), SHA-256
  `8ceb292085149c2b17eeddf68f16624e92ecdab141ddd28e88ca89fcf1216618`.
- Pre-run custody: [`evidence/PRE_RUN_MANIFEST.json`](evidence/PRE_RUN_MANIFEST.json).
- Primary summary: [`evidence/native-census-summary.json`](evidence/native-census-summary.json),
  SHA-256 `3b0a598e0d4770286e9ea9ea573cc41be9c3bd5e50636f8ef4a9d4c9da985e0e`.
- Replay comparison: [`evidence/native-census-replay-comparison.json`](evidence/native-census-replay-comparison.json).
- Run receipt, host, and exact commands: [`evidence/RUN_RECEIPT.json`](evidence/RUN_RECEIPT.json),
  [`evidence/HOST_MANIFEST.txt`](evidence/HOST_MANIFEST.txt), and
  [`evidence/COMMANDS.txt`](evidence/COMMANDS.txt).
- Raw primary and replay JSONL: 140,000 rows and 39,866,066 bytes each, both
  SHA-256 `3c95cb25944dff0d8ea22e59f60e905847724cea4bae2b34aed865f3c19522b1`.
  The content-addressed object is
  `s3://clyde-frog/store/sha256/3c/3c95cb25944dff0d8ea22e59f60e905847724cea4bae2b34aed865f3c19522b1`;
  names and sizes are pinned in [`evidence/.artifacts.json`](evidence/.artifacts.json).
  Remote verification completed with 2 entries and 0 problems.
- Resume checkpoints:
  `s3://clyde-frog/checkpoints/crypto/research__shared-coefficient-membership-20261211/20261211T070706Z-8f94d3c443ee/`
  and `.../20261211T070929Z-8f94d3c443ee/`.

## Reproduction and validation

The exact build, selftest, primary, replay, comparison, and artifact commands are
in [`NATIVE_RUN.md`](NATIVE_RUN.md) and `evidence/COMMANDS.txt`. The standalone
crate passes 8/8 release tests and warnings-denied Clippy. The artifact tool
passes 69/69 tests. The execution is local and single-threaded as requested;
wall time is not a metric and no benchmark record was created.

The repository-wide `cargo test --release --lib` requirement remains unresolved:
both the ordinary and `CARGO_BUILD_JOBS=1` attempts were SIGKILLed while compiling
the root lib-test crate before any test ran, under host memory pressure. This is a
resource blocker, not a test pass/fail and not a defect attributed to this branch.
It remains open for PR readiness.

## Interpretation and next decision

The census supports only the mathematical correspondence and generic split-yield
model at the tested parameters. The divisor identity alone supplies no cheaper
membership circuit. The next experiment must compare implicit and explicit
membership on identical `m=3` targets and factor bases, charge factor-base/setup,
query construction, root and `y` recovery, failed queries, and group-law
verification, and retain every mismatch. No advantage over explicit membership
will kill that cost lead. No `PCC-*` claim is made.

## Sources

The protocol's KB receipt and primary-source review are in `NATIVE_PROTOCOL.md` §6.
The sampling implementation was additionally checked against CPython v3.12.0
`Modules/_randommodule.c` and `Lib/random.py`; the historical Python artifacts in
this directory are preserved unchanged as historical, unverified evidence and were
not used to execute the native census.
