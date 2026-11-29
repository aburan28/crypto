# Lead (b): FLINT arm of the X6 root-finder inner step

All numbers are [pcc:unverified]. Development check on a shared host (4 cores, a long F4 job with ~14 GiB was running concurrently, no isolation, no L2 admission, no replay admission). Not a benchmark row.

## Install
`pip install python-flint` succeeded: python-flint 0.9.0 (FLINT 3.6.0 per `flint.__FLINT_RELEASE__`=30600; wheel bundles it; no apt install needed). Arm uses `flint.nmod_poly(coeffs, p).roots()` (64-bit modulus, covers 2^61-1). Wall is measured around the `roots()` call only; polynomial construction excluded.

## Method
- Inputs: `run.py` regenerates the X6 polynomials from `../x6_rootfinder/seeds.json` with the same splitmix64 stream and construction as X6 `main.rs` (d-2 distinct planted roots, then one non-residue n for x^2-n; neg: d/2 quadratics). Equivalence check: baseline root count equals FLINT root count on all 96 baseline rows, baseline `match=true` (Rust planted set) on 96/96, FLINT = my planted set on 96/96. The planted sets themselves were not printed by X6, so identity of Rust and Python planted sets is supported by identical counts, success against both, and identical seeds, not by a direct set diff.
- Baseline: `harness/` is a copy of X6 `src/main.rs` with one added line filtering to one cell (`p-d-poly`, argv[2]); logic unchanged, same included `field.rs`/`poly.rs`. Built `cargo build --release -j 1 --offline` (target `/tmp/claude-0/btarget`), run as a binary. The original X6 binary was not used because it cannot run one cell.
- Order: per cell, baseline subprocess (2 in-process reps) and FLINT (2 reps) alternate order by cell parity. Cells: p in {2^31-1, 2^61-1} x d in {32,64,128,256} x polys 0..4 plus neg.
- Table statistics pool both reps of polys 0..4 (10 values per arm per cell). Baseline subprocess times include nothing but the roots call (same timer as X6).

## Table (wall seconds, median and min-max, polys 0..4 x 2 reps)
| p | d | baseline median (min-max) s | FLINT median (min-max) s | FLINT/baseline |
|---|---|---|---|---|
| 2^31-1 | 32 | 0.0141 (0.0137-0.0222) | 0.00078 (0.00068-0.00102) | 0.0552 |
| 2^31-1 | 64 | 0.0586 (0.0499-0.0708) | 0.00244 (0.00173-0.00437) | 0.0416 |
| 2^31-1 | 128 | 0.1978 (0.1803-0.2984) | 0.00780 (0.00739-0.01223) | 0.0394 |
| 2^31-1 | 256 | 0.7734 (0.6821-0.9057) | 0.02786 (0.02602-0.05360) | 0.0360 |
| 2^61-1 | 32 | 0.0820 (0.0689-0.0923) | 0.00126 (0.00104-0.00233) | 0.0153 |
| 2^61-1 | 64 | 0.2801 (0.2668-0.3329) | 0.00429 (0.00386-0.00559) | 0.0153 |
| 2^61-1 | 128 | 1.0562 (0.9609-1.2325) | 0.01508 (0.01280-0.02572) | 0.0143 |
| 2^61-1 | 256 | 4.0574 (3.8497-4.4176) | 0.05267 (0.04374-0.08255) | 0.0130 |

Baseline reproduces X6 within host noise (X6 d=256 medians 0.705 and 3.733 s; here 0.773 and 4.057 s).

## Controls
- Positive: FLINT root set equals planted set on 80/80 (5 polys x 2 reps x 8 cells); baseline 80/80.
- Negative: all 16 irreducible-quadratic products (8 cells x 2 reps) give no roots in both arms (96/96 rows `match=true` including neg). d=256 neg walls baseline 0.159/0.124 s (2^31-1), 0.476/0.527 s (2^61-1); FLINT 0.0195/0.0084 and 0.0341/0.0319 s.
- A/A: FLINT run twice per poly: 48/48 identical root sets; d=256 rep1/rep0 wall deviation median 13.5%, max 57% (shared-host noise; first-call effects), small next to the 28x to 77x ratio.

## Decision sentences
- p = 2^31-1: FLINT/baseline wall ratio = 0.036 at d = 256 (FLINT about 28x faster; 0.055 at d = 32, 0.042 at 64, 0.039 at 128).
- p = 2^61-1: FLINT/baseline wall ratio = 0.013 at d = 256 (FLINT about 77x faster; 0.015 at d = 32 to 128).
Constant-factor only: ratio decreases mildly with d, consistent with subquadratic multiply/composition in FLINT versus schoolbook in the baseline; no exponent claim from 4 points. Wall only (FLINT has no multiplication counter); python-flint call overhead is negligible at these sizes.

## Files
`run.py` (driver), `harness/` (cell-filtered baseline copy), `rows.jsonl` (192 baseline+FLINT rows plus baseline A/A marker lines; 49152 bytes, SHA-256 5b67cdb75aa91fee993a424d3a95ce7bc98b0d4d5cdd02a6e307a92429654fc3), `table.txt`, `run.log`.
