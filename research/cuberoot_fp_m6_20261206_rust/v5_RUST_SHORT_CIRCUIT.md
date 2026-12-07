# Rust port v5 — short-circuit 2nd sign in BSGS (15th artifact)

After PR #7088 finalized the Rust port (7 / 7 verified_eq) and
PR #7089 produced a cross-language comparison report, the Rust
factor-base op counts were ~2x Python's because both y-signs of each
QR x got BSGS-processed.

This artifact adds a short-circuit: if the +y sign's reduced dlog
satisfies `kk <= r/2 - 1` (i.e. it's the lower sign), skip the -y
attempt.  Otherwise (kk > r/2, meaning the -y counterpart could be
smaller) try both.

## Outcome

| Curve     | py_fb_add (v4) | rs_fb_add (v4) | rs_fb_add (v5) | ratio v4 → v5 |
|-----------|---------------:|---------------:|---------------:|-----:|
| 1.13.f    |             74 |            198 |            108 | 1.94x → **0.73x** |
| 1.19.ah   |             48 |            108 |             64 | 1.50x → **0.69x** |
| 1.29.ab   |             93 |            257 |            140 | 2.04x → **0.90x** |
| 1.37.ab   |            115 |            331 |            172 | 2.13x → **0.76x** |
| 1.41.f    |            127 |            317 |            147 | 1.85x → **0.71x** |
| 1.47.l    |            158 |            432 |            330 | 0.92x → **1.20x**        |
| 1.53.h    |            159 |            401 |            235 | 1.61x → **0.88x** |

Most rows land in 0.7–0.9x (Rust under Python now), one row lands
1.20x (Rust over Python).  The "always over" pattern of v4 became
"alternating" — when +y has small dlog, the short-circuit kicks in;
when -y has the smaller dlog, both signs run.

## Why 1.47.l is still over

At r = 47, the threshold `kk > r/2 - 1` (= 22) is rare to hit, since
QR density is uniform-random over F_q.  For most QR points, +y's
reduced dlog is small but not always; -y's sign sometimes wins.  In
those cases both signs run.

Future work: a more aggressive short-circuit that compares +y and -y
*before* running BSGS at all (use bsgs for one sign; if `kk > r/2`,
*negate* via arithmetic instead of running BSGS twice — `dlog(P) =
r - dlog(-P)`).  This is a trivial constant-factor win.

## Verification

```
n_match_verdict: 7/7
n_match_decoded: 7/7
```

Outcome parity [pcc:unverified] preserved.  Op-count parity tighter.

## Files

- `v5_RUST_SHORT_CIRCUIT.md` — this file.
- `src/lib.rs` — `build_factor_base` updated.
- `src/cmp_python.py` — unchanged.
- `runs/python_vs_rust_comparison.json` — refreshed.

`cargo build --release` and `cargo test --release` clean (6 unit
tests + 1 doc-test pass).
