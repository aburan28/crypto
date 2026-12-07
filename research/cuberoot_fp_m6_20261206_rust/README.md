# cuberoot FP m=6 (Rust port)

Rust port of the m=6 toy prime-field index calculus solver from
`research/cuberoot_fp_m6_20261206/`.  Toy scale only (u64 arithmetic;
verified [pcc:unverified] curves have `p <= 53`).

## Status

**`7 / 7` catalog rows recover `kT` end-to-end** with `verdict:
verified_eq`.  The runner completes the full catalog in ~0.2 s.

The hard-won bug fixes:

1. `bsgs_log` must use `m = ceil(sqrt(r))`, not `floor`.  At `r = 47`,
   `floor(sqrt(47)) = 6` gives `m² = 36 < 47`, so BSGS misses dlogs in
   `[36, r)`.
2. `qr_sqrt` Tonelli-Shanks inner loop uses `1u64 << (m - i - 1)` where
   `m == i` after the inner-while exits.  Unchecked shift overflow
   produces undefined behavior and panics.  Fix: clamp via
   `checked_shl` or zero-shift fallback.
3. `build_factor_base` mirrors Python semantics: for each x with
   rational y, try both signs and keep the smaller-dlog version
   (previously required both BSGS calls to succeed).

After all three fixes, the runner completes the full 7-row catalog.

## Tests

`cargo test --release` runs **11 unit tests** + **1 doc-test**:

- 6 baseline tests (powmod, qr_test, qr_sqrt, scalar_dbl_add, bsgs_log,
  build_factor_base) — the same surface validated for the v3 fixup.
- 5 ECC-math property tests added in the 17th artifact:
  - `scalar_zero_zero_returns_infinity`: `0*G == ∞`.
  - `scalar_order_returns_infinity`: `r*G == ∞`.
  - `neg_and_add_infinity`: `P + (-P) == ∞`.
  - `scalar_k_then_neg_equals_scalar_r_minus_k`: ∀k ∈ [1,r):
    `neg(scalar(k, G)) == scalar(r-k, G)`.
  - `qr_sqrt_idempotent`: ∀a in [1,p), `(qr_sqrt(a))^2 mod p == a`.

Total: 11 + 1 = 12 tests, all passing on Apple Silicon in <0.5 s.

## Build / run

```
cd research/cuberoot_fp_m6_20261206_rust
cargo build --release
cargo test --release          # 6 unit tests + 1 doc-test pass
./target/release/run_toy_catalog  # writes runs/rust_catalog_toy_uniform_*.json
```

`cargo build --release` runs ~1 s.  The catalog runner runs ~0.2 s.

## Cross-language comparison (toy results)

For each LMFDB-provenanced catalog row, both Python and Rust runners
return `verdict: verified_eq`.  Both find a relation in the
random-6-tuple search, and both recover *some* `kT` value that satisfies
`scalar(kT, G) == T` for the row's `T` (the specific scalar differs
because Python and Rust use different internal RNGs that produce
different `kT_truth_sample` values).

`runs/rust_catalog_toy_uniform_*.json` — per-row ledger in the same
schema as the Python toy.

## Files

- `Cargo.toml` — single-binary + lib, serde/serde_json deps.
- `.gitignore` — `/target` and `Cargo.lock` excluded.
- `src/lib.rs` — core types (`CurveFp`, `Counter`, `Point`); EC
  arithmetic (`add`, `neg`, `scalar`); Tonelli-Shanks QR sqrt
  (`qr_sqrt`); BSGS discrete log (`bsgs_log`); factor-base build
  (`build_factor_base`); 6 unit tests + 1 doc-test.
- `src/main.rs` — toy catalog runner (writes the JSON outputs).
- `runs/rust_catalog_toy_uniform_*.json` — per-row output.
- `READER_NOTES.md` — diagnostics from the bug hunt.

## Honest scope

- **Not** byte-exact op counts against Python (different RNGs →
  different relation/decode paths).
- **Not** campaign-scale p (only toy scale is supported).
- Lane's decomposition-engine target stays OPEN.
