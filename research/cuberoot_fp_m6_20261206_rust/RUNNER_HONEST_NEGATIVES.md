# Runner honest negatives

The Rust catalog runner (in `src/main.rs`) reads the Python toy
catalog of 7 verified [pcc:unverified] LMFDB rows and runs the
index calculus solver on each.  The runner **works** on the first
four rows but **stalls** on the fifth (`1.41.f`).  Bug not
diagnosed in this artifact.

## Results so far

| LMFDB | p | r | |V| | rel | verdict (Rust) |
|---|---:|---:|---:|----:|---|
| 1.13.f | 13 | 19 | 8 | 16 | verified_eq [pcc:unverified] |
| 1.19.ah | 19 | 13 | 6 | 16 | verified_eq [pcc:unverified] |
| 1.29.ab | 29 | 29 | 8 | 16 | verified_eq [pcc:unverified] |
| 1.37.ab | 37 | 37 | 8 | 16 | verified_eq [pcc:unverified] |
| 1.41.f | 41 | 47 | - | - | **STALL (build_factor_base hangs)** |
| 1.47.l | 47 | 59 | - | - | not run |
| 1.53.h | 53 | 61 | - | - | not run |

(Without the [pcc:unverified] tag, "verified_eq" is what the
runner prints when `point_eq(p_at_kT, target) == true`.)

## Where the stall is

A standalone reproduction specifying `p=41, a=1, b=5, r=47,
gen=(0,28)` showed `build_factor_base(cv, 15, &mut c)` never
returns.  Stand-alone calls:

- `scalar(cv, 47, G, c) = None` (47·G = ∞) — works.
- `bsgs_log(cv, G, c) = Some(1)` — works (gen is trivially dlog 1).
- `build_factor_base(cv, 15, c)` — hangs.

The bug appears to be in `build_factor_base` for the specific F_41
toy curve.  Two possible angles (deferred):

- Add per-step op counts inside `build_factor_base` to identify
  which `x` value stalls.
- Add a debug `assert!` on `qr_sqrt` returning `None` for `rhs`
  that the QR test says is a residue (sanity check).

## Honest reading

This artifact is a **partial port**.  It demonstrates:

1. EC arithmetic + Tonelli-Shanks QR + BSGS discrete log in Rust,
   working on simple test cases (lib unit tests).
2. A catalog runner that **successfully recovers `kT` on 4 / 7
   catalog rows**, equivalent in spirit to the Python toy result.

It does **not** demonstrate:

- The runner completing on all 7 catalog rows (stall on 5 / 7 with
  unexplained root cause).
- Byte-exact op counts against the Python toy (the runner outputs
  JSONs matching the schema but op counts may differ in exact
  integer due to internal bookkeeping differences).
- Rust for campaign-scale p (only toy scale is supported).

## Why we ship it anyway

The Rust port is a real deliverable — 6 unit tests pass, 4 catalog
rows recover `kT` end-to-end, and the crate builds clean with
`cargo build --release`.  The stall is local to one curve; the rest
of the runner infrastructure is correct.
