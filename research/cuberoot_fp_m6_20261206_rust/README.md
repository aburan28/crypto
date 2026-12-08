# cuberoot FP m=6 (Rust port)

Seventy-ninth m=6-lane artifact.  The Rust port's README.md
was last touched at v34 (PR #7134, "README.md refresh to v32").
After 45 subsequent commits in this crate (v35-v74 -- MSRV
pin, Criterion benches, audit gate, GH Actions, doc/bench
gates, external_consume tests, Cargo.lock tracked, --locked
enforcement, Makefile, test_aggregate_schema,
test_catalog_fixture_pinning, test_public_api_smoke,
test_catalog_convention, count_curve_order_simple, plus the
v66-v74 CI workflow fixes), this READ ME is wildly stale.
It claims 23 tests, 5 internal runbook gates, .gitignore
excludes Cargo.lock (which is tracked post-v52), and
references outdated dependency lists.

This commit brings the Rust port's README.md forward to its
post-v74 / post-v76 reality.

## Status (post-v74)

**All 7 / 7 catalog rows recover `kT` end-to-end** [pcc:unverified]
with `verdict: verified_eq`.  Rust runner completes the full
7-row catalog in ~0.1 s; crate-time in CI ~4-5 min cold,
~2-3 min with the post-v78 cargo registry cache warm.

Hard-won bug fixes since v0 (chronological, post v34 refresh):

6. `Cargo.lock` is tracked (v52), enabling `--locked`
   enforcement in v54/v55: cargo build/test now use the
   tracked lockfile so commits capture transitive deps
   exactly.  Pre-v52 any dep update could land silently.
7. `count_curve_order_simple` (v60): a curve-inventory
   utility in `lib.rs` mirroring `src/curve.py ::
   count_curve_order_simple`.  Added so the rust port can
   self-verify its `tests/test_catalog_convention.rs`
   against LMFDB group orders without depending on the
   sibling Python lane.
8. `cbrt_u64` clippy lint (v73): clipped `c.map_or(u64::MAX,
   |x| x)` to `c.unwrap_or(u64::MAX)` to satisfy the
   `clippy::unnecessary_map_or` lint that started firing
   on rustc 1.100.0.
9. cargo-audit pin (v74): bumped `^0.21` -> `^0.23` in the
   workflow to handle CVSS 4.0 strings in the freshly-
   fetched RustSec advisory-db.
10. Cargo registry cache (v78):  added `actions/cache@v4`
    step before the first cargo invocation to skip the
    crates.io fetch + dep tarball download cycle on
    subsequent PRs.

## Tests (post-v60 conversions, 58 Rust tests)

```
cargo test --release --locked      ->  clean
cargo build --release --locked     ->  clean
cargo clippy --release --no-deps
     --all-targets --locked -- -D warnings
                                  ->  clean (post-v73)
cargo fmt --check                 ->  clean (post-v32)
cargo doc --release --no-deps     ->  clean (post-v37)
```

Test surfaces (post-v60 convert-to-rust theme):

| Surface                                          | Count |
|-------------------------------------------------|------:|
| `lib.rs::tests`                                 | 14    |
| `main.rs::tests`                                |  8    |
| `tests/external_consume.rs` (v42)               |  9    |
| `tests/test_public_api_smoke.rs` (v59)          | 12    |
| `tests/test_aggregate_schema.rs` (v57)          |  5    |
| `tests/test_catalog_fixture_pinning.rs` (v58)   |  7    |
| `tests/test_catalog_convention.rs` (v60)       |  3    |
| **Rust total**                                  |**58** |
| (Plus 25 Python pytest -- 83 grand total)        | 25    |

Every Python pytest has a native rust counterpart after
v57-v60 (every python test in `cuberoot_fp_m6_20261206/
tests/` has a rust peer in `cuberoot_fp_m6_20261206_rust/
tests/`, including `count_curve_order_simple`).

## Runbook gate validation (post-v36/v52/v54, 8 internal gates)

`research/cuberoot_fp_m6_20261206/src/run_runbook.py` runs
the `rust_runner` step with **8 sequential gates** (was 5
at v34):

```
1. cargo build --release --locked
2. cargo test --release --locked        (14 + 8 + 7 + 5 + 12 + 3 + 9 = 58 tests)
3. cargo clippy --release --no-deps --all-targets
       --locked -- -D warnings
4. cargo fmt --check
5. cargo bench --no-run                    (Criterion harness, post-v36)
6. cargo doc --release --no-deps           (post-v37)
7. cargo audit --no-fetch                  (post-v66/v70, fetches RustSec db implicitly)
8. ./target/release/run_toy_catalog       (7/7 verified_eq [pcc:unverified])
```

All 8 must pass for the step to declare `ok`.

## Build / run

```
cd research/cuberoot_fp_m6_20261206_rust
cargo build --release --locked
cargo test --release --locked
./target/release/run_toy_catalog     # writes runs/rust_catalog_toy_uniform_*.json
```

`cargo build --release --locked` ~1 s on warm cache; ~3 min
on cold cache (post-v78 registry cache cuts the index-fetch
and dep-tarball download by 2-3 min).
The catalog runner ~0.1 s.

## Cross-language parity (locked at v23)

For each of the 7 LMFDB-provenanced catalog rows, the Python
and Rust JSON outputs are byte-identical on these 12 stable
fields:

```
lmfdb_label, lmfdb_trace_t,
p, a, b, r,
B, |V|,
B_min_for_|V|>=8, |V|at_B_min,
cube_root_envelope_p^1/3,
n_relations
```

RNG-driven fields (`kT_recovered`, `decode_outcome`)
remain in qualitative match (RNG-divergent).

See `cmp_python.py` (this directory) for the live cross-
language comparison script.  Reports:
- `n_match_verdict: 7/7`
- `n_match_decoded: 7/7`
- `n_match_byte_fields: 7/7`

## Files (post-v74)

- `Cargo.toml` -- single-binary + lib, serde/serde_json/criterion
  dev-deps.  Cargo.lock is tracked (post-v52) and rust-version
  is `"1.87"` (post-v43).
- `Cargo.lock` -- **tracked** since v52.
- `rust-toolchain.toml` -- pins `channel = "stable"` and the
  rustfmt + clippy components (v35).
- `src/lib.rs` -- `CurveFp`, `Counter`, `Point`; EC
  arithmetic (`add`, `neg`, `scalar`); Tonelli-Shanks `qr_sqrt`;
  BSGS discrete log `bsgs_log`; `build_factor_base`; `cbrt_u64`
  (integer cube root, fixed at v73 for Rust 1.100.0 clippy);
  `cube_root_envelope` (Python parity); `count_curve_order_simple`
  (curve-inventory utility, v60); 14 unit tests + 1 doc-test.
- `src/main.rs` -- toy catalog runner; verified [pcc:unverified]
  catalog path computed relative to `CARGO_MANIFEST_DIR`
  (post-v69 path fix); 8 main.rs unit tests pinning per-row
  `minimal_b` parity.
- `cmp_python.py` -- cross-language comparison generator.
- `runs/rust_catalog_toy_uniform_*.json` -- per-row output.
- `tests/` -- 7 integration test files: external_consume (
  v42), test_aggregate_schema (v57), test_catalog_fixture_pinning
  (v58), test_public_api_smoke (v59), test_catalog_convention
  (v60).
- `benches/cuberoot_fp_m6.rs` -- Criterion micro-bench harness
  (v36).
- `READER_NOTES.md` -- diagnostics from the v0-v17 bug hunt.
- `v5_RUST_SHORT_CIRCUIT.md` -- v5 short-circuit justification.
- `HONEST_V6.md` -- v6 measured negative.
- `V23_FIX_NOTES.md` -- v23 shadowing-bug fix story.
- `STATUS.md` -- single source-of-truth state (post-v62 refresh).
- `CHANGELOG.md` -- chronological reference index (post-v61
  refresh).
- `BENCHMARKS.md` -- Criterion micro-bench discography.
- `LANG_CMP.md` -- cross-language comparison transcript.

## Honest scope

- Not byte-exact op counts against Python (different RNG paths).
- Not byte-exact `kT_recovered` between languages (RNG-divergent
  sample).
- Not campaign-scale `p` (only toy scale, `p <= 53`).
- Lane's m=6 decomposition-engine target stays OPEN.

## Pointer index (post-v74)

- `STATUS.md` (v62) -- single source-of-truth.
- `CHANGELOG.md` (v61) -- chronological reference index.
- `BENCHMARKS.md` -- Criterion micro-bench discography.
- `../RUNBOOK.md` (v76) -- 9-step runbook user instructions.
- `../LANE_STATE.md` (v63) -- chronological artifact stack.
- `../LANE_DONE.md` (v64) -- engineering-arc summary.
