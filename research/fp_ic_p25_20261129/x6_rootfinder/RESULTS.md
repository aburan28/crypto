# X6 root-finder inner step: baseline cost growth (no lead arm)

All numbers are [pcc:unverified]. Development check on a shared host (4 cores, other work running, no isolation, no L2 admission). Not a benchmark row.

## Arms
- Baseline: `tools/generalized-rootfinder/src/{field,poly}.rs` unmodified (schoolbook `poly::mul`, `div`, `powmod`, `gcd`, Cantor-Zassenhaus `split`; `poly::roots`). Counted work = `field::op_tally()` multiplications (BigUint, each `Field::mul` counts 1; includes inversions by exponentiation).
- Lead (FLINT): NOT RUN. `import flint` fails, no libflint/headers on this host (`/usr/include/flint` absent), and `flint_helper/root_nmod` is not built (needs libflint, libgmp, libmpfr). The qualify study's FLINT path is a separate nmod_poly_factor binary, not a multiply plugged into poly.rs, so no ratio is reported. Per the task, the X6 result is the baseline growth in d.

## Deviation from the instrument path
The generalized-rootfinder crate depends on the whole `crypto` lib; its build was SIGKILLed by the container memory limit after about 17 min (28 CPU-min), so it was not usable. The harness (`src/main.rs`, `Cargo.toml`, built with `cargo build --release -j 2 --offline`, binary run directly) instead includes the two unmodified sources `field.rs` and `poly.rs` by `#[path]`; they have no `crypto` dependency. Same code, same counter. The solver.rs wrapper was not exercised.

## Inputs
For p in {2^31-1, 2^61-1}, d in {32,64,128,256}, polys 0..4: d-2 distinct planted roots from splitmix64 seeded by the first 64 bits of SHA-256("fp_ic_p25:X6:0:<p>-<d>-<i>") (seeds in `seeds.json`), times one irreducible quadratic x^2 - n (n a non-residue from the same stream); total degree d. Negative control "neg": d/2 distinct irreducible quadratics (seed key `...-neg`). The splitting RNG state is seeded by the same seed.

## Table (replicate 0; min / median / max over 5 polys)
| p | d | counted muls | wall s |
|---|---|---|---|
| 2^31-1 | 32 | 484134 / 501443 / 522694 | 0.012 / 0.013 / 0.023 |
| 2^31-1 | 64 | 1701491 / 1726351 / 1741046 | 0.039 / 0.039 / 0.087 |
| 2^31-1 | 128 | 6097221 / 6147722 / 6214381 | 0.153 / 0.195 / 0.223 |
| 2^31-1 | 256 | 22847584 / 22954781 / 23133967 | 0.621 / 0.705 / 0.895 |
| 2^61-1 | 32 | 1307231 / 1430508 / 1535908 | 0.061 / 0.081 / 0.087 |
| 2^61-1 | 64 | 3973085 / 4110782 / 4469570 | 0.276 / 0.291 / 0.308 |
| 2^61-1 | 128 | 13927003 / 14031704 / 14332394 | 0.986 / 1.067 / 1.181 |
| 2^61-1 | 256 | 50446344 / 50724748 / 51239605 | 3.234 / 3.733 / 3.909 |

## Controls
- Positive: 40/40 polynomials returned exactly the planted root set (quadratic factor excluded), no errors.
- Negative: all 8 irreducible-quadratic products returned the empty set (counted muls at d=256: 4455528 for 2^31-1, 10341798 for 2^61-1).
- A/A: each polynomial run twice in-process with identical seeds: 48/48 identical root sets and identical (muls, invs) counts. Wall times differ, as expected.
- Raw: `rows.jsonl` (144 lines, 19854 bytes, not gzipped), SHA-256 10b11922526c2abd6fce252bb998680d6f89fb5b45e1603859a8a021c91c4838. `table.txt` has the summary computation.

## Growth in d (slope of ln median against ln d, 4 points)
| p | counted muls, d 32..256 | counted muls, d 128..256 | wall, d 32..256 | wall, d 128..256 |
|---|---|---|---|---|
| 2^31-1 | 1.84 | 1.90 | 1.97 | 1.86 |
| 2^61-1 | 1.72 | 1.85 | 1.84 | 1.81 |

Cost grows close to d^2 at fixed p (schoolbook multiply and division in the 61/31-step powmod), so the plain-schoolbook bound is about quadratic in d; larger p costs about 2.2x to 3.3x more multiplications than 2^31-1 at equal d (more squarings in x^q mod g, and the equal-degree splitting powmods).

## Decision sentence
No lead arm was run, so no ratio is stated: baseline counted multiplications grow as d^1.7 to d^1.9 and wall as d^1.8 to d^2.0 over d = 32..256 (constant-factor claim for a fast multiply untested here; FLINT unavailable on this host).
