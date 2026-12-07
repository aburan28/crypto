# Reader notes — bug hunt in the Rust port

Three bugs were discovered during the v0 -> v1 -> v2 -> v3
progression.  All are now fixed; this document records them for
future port authors.

## Bug 1: BSGS uses `floor(sqrt(r))`, not `ceil`

Original line: `let m = ((r as f64).sqrt() as u64).max(1);`

For `r = 47`, `floor(sqrt(47)) = 6`, so `m² = 36 < 47`.  BSGS only
covers `[0, 36)`; dlogs in `[36, 47)` return `None`.

**Fix**: `let m = ((r as f64).sqrt().ceil() as u64).max(1);`.

For `r = 47`, `m = 7` gives `m² = 49 ≥ 47`.  Coverage is sufficient.

Effect: rank of the homogeneous relation system moves from
incomplete to complete when we also fix Bug 3; before, even with
correct BSGS, `build_factor_base` dropped rows where both sign BSGSs
failed.  After fixing Bug 3, BSGS success on at least one sign gives
`|V| ≥ 8`.

## Bug 2: qr_sqrt Tonelli-Shanks unchecked shift overflow

Original line (inside Tonelli-Shanks inner loop):

```rust
let b = powmod(c, 1u64 << (m - i - 1), p);
```

For `q ≡ 5 mod 8` (Tonelli-Shanks path), the inner loop's `i` reaches
`m`, so `m - i - 1 = -1`.  Unchecked `1u64 << (m - i - 1)` is
undefined behavior in Rust release mode — either a panic (out-of-
range shift) or a 4-billion-iteration `powmod` loop.

**Fix**:

```rust
let shift = if m > i { m - i - 1 } else { 0 };
let b = if shift < 64 {
    powmod(c, 1u64 << shift, p)
} else { 1 };
```

This is in `qr_sqrt`, `src/lib.rs`.

Effect: for `p ≥ 5` with `q ≡ 5 mod 8` (i.e. `p ≡ 21 mod 40`), `qr_sqrt`
was UB.  Tests where `qr_sqrt` happens to terminate return the right
answer; the stall is for specific `(p, rhs)`.  `p = 41` with `rhs =
5` is the reproducing example (see `examples/probe_141.rs` for a
standalone probe).

## Bug 3: build_factor_base requires both signs' BSGS to succeed

Original line:

```rust
bsgs_log(curve, p1, cnt)
    .and_then(|k| bsgs_log(curve, p2, cnt).map(|k2| (p1, p2, k, k2)))
```

This drops the entire row if either sign's BSGS returns `None`.  The
Python prototype picks the smaller-dlog sign independently.

**Fix**:

```rust
let mut best_dlog: Option<u64> = None;
let mut best_pt: Point = None;
for &candidate in &[p1, p2] {
    if let Some(k) = bsgs_log(curve, candidate, cnt) {
        let kk = if k > curve.r / 2 { (curve.r - k) % curve.r } else { k };
        if best_dlog.is_none() || kk < best_dlog.unwrap() {
            best_dlog = Some(kk);
            best_pt = candidate;
        }
    }
}
if let Some(_) = best_dlog {
    v.push((best_pt, best_dlog.unwrap()));
}
```

This is in `build_factor_base`, `src/lib.rs`.

Effect: rows where one sign has `None` and the other succeeds are now
retained.  Combined with Bug 1, the runner's `|V|` for `1.37.ab`
goes from `6` (drops) to `8` (mirrors Python).

## Reproduction recipe

`examples/probe_141.rs`:

```rust
use cuberoot_fp_m6::*;
fn main() {
    let cv = CurveFp::new(41, 1, 5, 47, (0, 28));
    let mut c = Counter::new();
    let v = build_factor_base(&cv, 15, &mut c);
    println!("|V|={}, ops={}", v.len(), c);
}
```

Before fixes: hangs (Bug 2 stalls on `x=4`, fails to return).

After all three fixes: prints `|V|=8, ops=Counter(add=317, mul=543)`.
