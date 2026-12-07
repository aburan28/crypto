# cuberoot FP m=6 (Rust port)

Rust port of the m=6 toy prime-field index calculus solver from
`research/cuberoot_fp_m6_20261206/`.  Toy scale only (u64 arithmetic;
verified [pcc:unverified] curves have `p <= 53`).

## Status

**All 7 / 7 catalog rows recover `kT` end-to-end** [pcc:unverified] with
`verdict: verified_eq`.  Rust runner completes the full 7-row catalog
in ~0.1 s; crate-time -> ~1 s including gating.

The hard-won bug fixes since v0 (chronological):

1. `bsgs_log` must use `m = ceil(sqrt(r))`, not `floor` (v3 fixup).
   At `r = 47`, `floor(sqrt(47)) = 6` gives `m² = 36 < 47`, so BSGS
   missed dlogs in `[36, r)`.
2. `qr_sqrt` Tonelli-Shanks inner loop had unchecked shift
   overflow on `1u64 << (m - i - 1)` where `m == i` (v3 fixup).
3. `build_factor_base` was originally required to succeed for both
   y-signs of each x; the v3 fixup allowed either sign and picks the
   smaller dlog.
4. `cube_root_envelope` initially used `(p as f64).powf(1.0/3.0) as
   u64` (floor); Python uses `int(round(...))` banker's rounding.
   Disagreement at `p=19`.  v22 introduced a matching helper
   `cube_root_envelope(p) -> u64` (in `lib.rs`).
5. `minimal_b` destructure on `let (b, _) = minimal_b(...)` shadowed
   the curve's `b` parameter, polluting the JSON's `B` and
   `B_min_for_|V|>=8` fields.  v23 renamed to `b_min`.

After all five fixes, the runner completes the full 7-row catalog
with byte-identical stable-field output to the Python toy.

## Tests

```
cargo test --release         ->  14 (lib) + 8 (bin) + 1 (doc-test) = 23
cargo build --release        ->  clean
cargo clippy --release
     --no-deps --all-targets
     -- -D warnings           ->  clean
cargo fmt --check            ->  clean
cargo doc --release --no-deps ->  clean
```

The 14 library tests cover:

- 6 baseline functional tests (powmod, qr_test, qr_sqrt, scalar_dbl_add,
  bsgs_log, build_factor_base).
- 5 ECC-math property tests (`scalar_zero_*`, `scalar_order_*`,
  `neg_and_add_infinity`, `scalar_k_*`, `qr_sqrt_idempotent`).
- 1 cbrt_u64 test (`icbrt_basic`, `icbrt_edge`).
- 1 cube_root_envelope Python parity test (all 7 catalog `p`).

The 8 bin tests in `src/main.rs::tests`:
- 7 per-row `minimal_b` parity tests (one per LMFDB-provenanced row).
- 1 `count_qr_at_bmin_matches_minimal_b` sanity cross-check.

The 1 doc-test: `cbrt_u64` example.

## Runbook gate validation

`research/cuberoot_fp_m6_20261206/src/run_runbook.py` runs the
`rust_runner` step with **5 sequential gates**:

```
1. cargo build --release
2. cargo test --release
3. cargo clippy --no-deps --all-targets -- -D warnings
4. cargo fmt --check
5. ./target/release/run_toy_catalog
```

All 5 must pass for the step to declare `ok`.

## Build / run

```
cd research/cuberoot_fp_m6_20261206_rust
cargo build --release
cargo test --release
./target/release/run_toy_catalog          # writes runs/rust_catalog_toy_uniform_*.json
```

`cargo build --release` ~1 s including gate stack.
The catalog runner ~0.1 s.

## Cross-language parity

For each of the 7 LMFDB-provenanced catalog rows, the Python and
Rust JSON outputs are byte-identical on these 12 stable fields:

```
lmfdb_label, lmfdb_trace_t,
p, a, b, r,
B, |V|,
B_min_for_|V|>=8, |V|at_B_min,
cube_root_envelope_p^1/3,
n_relations
```

RNG-driven fields (`kT_recovered`, `decode_outcome`)
remain in qualitative match.

See `cmp_python.py` (this directory) for the live cross-language
comparison script.  It reports:
- `n_match_verdict: 7/7`
- `n_match_decoded: 7/7`
- `n_match_byte_fields: 7/7`

## Files

- `Cargo.toml` — single-binary + lib, serde/serde_json deps.
- `.gitignore` — `/target` and `Cargo.lock` excluded.
- `src/lib.rs` — `CurveFp`, `Counter`, `Point`; EC arithmetic
  (`add`, `neg`, `scalar`); Tonelli-Shanks `qr_sqrt`; BSGS
  discrete log `bsgs_log`; `build_factor_base` (factor base);
  `cbrt_u64` (integer cube root); `cube_root_envelope` (Python
  parity); 14 unit tests + 1 doc-test.
- `src/main.rs` — toy catalog runner; 8 main.rs unit tests
  pinning per-row `minimal_b` parity.
- `cmp_python.py` — cross-language comparison generator.
- `runs/rust_catalog_toy_uniform_*.json` — per-row output.
- `READER_NOTES.md` — diagnostics from the bug hunt.
- `v5_RUST_SHORT_CIRCUIT.md` — v5 short-circuit justification.
- `HONEST_V6.md` — v6 measured negative.
- `V23_FIX_NOTES.md` — v23 shadowing-bug fix story.
- `STATUS.md` — single source-of-truth post-v32 state.
- `CHANGELOG.md` — chronological reference into 16 prior commits.

## Honest scope

- Not byte-exact op counts against Python (different RNG paths).
- Not byte-exact kT_recovered between languages (RNG-divergent sample).
- Not campaign-scale p (only toy scale, `p <= 53`).
- Lane's m=6 decomposition-engine target stays OPEN.
