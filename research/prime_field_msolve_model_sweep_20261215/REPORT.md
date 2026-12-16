# msolve model sweep: nine coordinate systems at larger primes and base sizes

Follow-up to PR #8314 (one prime `F_1019`, one base size). Protocol:
`PROTOCOL.md` in this directory, committed before the first run. All numbers
below are this session's own readings of the msolve logs and unverified
`[pcc:unverified]`.

## Setup

- Systems: the nine models of `examples/gb_cas_export.rs` (eight with the
  planted two-term relation `[9]G + [27]G = [36]G`, one unsatisfiable
  control), exported by the new `coordinate-sweep` subcommand of this branch
  on `v^2 = u^3 + 5u^2 + u` over `F_p` with the factor base
  `{[s]G : s in the base scalars}`. The factor-base constraint in each
  coordinate is a product over the base, so its degree is the base size `B`;
  the addition relation is unchanged.
- Ladder. Prime (`B = 2`): `p = 1019, 2029, 4099, 8209, 16427`. Base size
  (`p = 1019`): `B = 2, 3, 4, 6, 8` with scalars `9,27`, `9,27,1`,
  `9,27,1,2`, `9,27,1,2,3,4`, `9,27,1,2,3,4,5,6`. Nine instances, 81 systems.
- The unchanged `coordinate` export of the #8314 fixture was also run
  (`inputs/fixture/`); its nine `.ms` files have the SHA-256 values #8314
  recorded, and they are byte-identical to the `B = 2`, `p = 1019` sweep
  inputs (`inputs/P1/`), so the sweep generator coincides with the fixture
  generator there.
- msolve: `/home/adamburan/msolve/msolve` (first on `PATH`, version string
  `0.11.0`), SHA-256 `a9add2c1...9883e` (`run-20261215T1900Z/msolve_binary.sha256`).
  This is a different binary from #8314's Debian package; on the fixture
  inputs it reports the same largest degree steps (5, 6, 16).
- Command per system: `msolve -f <input.ms> -o <out> -v 2 -t 1`, one thread,
  one at a time, through `exp compute`, 30-minute limit (`run_one.sh`).
  Shared, unisolated host (`HOST.txt`).
- Input hashes: `inputs.sha256` (90 files). Raw logs and outputs:
  `run-20261215T1900Z/msolve/<instance>/`. Reduced records:
  `run-20261215T1900Z/reduced.jsonl`, written by
  `examples/prime_field_msolve_model_sweep_reduce.rs` from the logs, which
  also writes `table.md` (all 90 rows) and `sweep.svg`.

## Table

"Largest degree step" is the largest `deg` among all F4 round lines of the
verbose log (signature-based F4 rounds and plain F4 rounds). "Largest
matrix" is msolve's `max. matrix data`. Every system finished (exit status
0); no system reached the limit. Total wall time of the 90 runs was 12.8 s
(largest single run 0.4 s), a practicality note only.

Prime ladder, `B = 2`:

| Model | p = 1019 | 2029 | 4099 | 8209 | 16427 | Largest matrix, every p |
|:--|--:|--:|--:|--:|--:|:--|
| `montgomery-u-semaev` | 5 | 5 | 5 | 5 | 5 | `3 x 9` |
| `weierstrass-x-semaev` | 5 | 5 | 5 | 5 | 5 | `3 x 9` |
| `edwards-y-semaev` | 5 | 5 | 5 | 5 | 5 | `3 x 7` |
| `quotient-w-squarefree` | 5 | 5 | 5 | 5 | 5 | `3 x 9` |
| `quotient-w-raw-norm` | 16 | 16 | 16 | 16 | 16 | `78 x 81` |
| `montgomery-affine-slope` | 6 | 6 | 6 | 6 | 6 | `7 x 15` |
| `edwards-affine-bilinear` | 5 | 5 | 5 | 5 | 5 | `94 x 87` |
| control (`montgomery-u-unsatisfiable`) | 5 | 5 | 5 | 5 | 5 | `7 x 8` |

(`montgomery-u-aa` is the same input as `montgomery-u-semaev` and has the
same row.) Every system reported the designed answer: a variety of degree of
ideal 2 for the eight planted systems, the unit ideal for the control.

Base-size ladder, `p = 1019`:

| Model | B = 2 | B = 3 | B = 4 | B = 6 | B = 8 | Largest matrix at B = 8 |
|:--|--:|--:|--:|--:|--:|:--|
| `montgomery-u-semaev` (= `montgomery-u-aa`) | 5 | 6 | 7 | 9 | 11 | `25 x 39` |
| `weierstrass-x-semaev` | 5 | 6 | 7 | 9 | 11 | `25 x 39` |
| `edwards-y-semaev` | 5 | 6 | 7 | 9 | 11 | `25 x 39` |
| `quotient-w-squarefree` | 5 | 6 | 7 | 9 | 11 | `25 x 39` |
| `quotient-w-raw-norm` | 16 | 16 | 16 | 16 | 17 | `27 x 66` |
| `montgomery-affine-slope` | 6 | 7 | 8 | 8 | 9 | `265 x 298` |
| `edwards-affine-bilinear` | 5 | 5 | 8 | 7 | 9 | `231 x 303` |
| control (`montgomery-u-unsatisfiable`) | 5 | 6 | 7 | 9 | 11 | `25 x 39` |

Designed answers held at every step. The largest matrices of the two
systems with more variables (`montgomery-affine-slope`, 5 variables;
`edwards-affine-bilinear`, 7 variables) grow with `B` (for
`edwards-affine-bilinear`: `94 x 87`, `290 x 222`, `14 x 16`, `221 x 214`,
`231 x 303` over `B = 2, 3, 4, 6, 8`), while those of the two-variable
systems stay small (`3 x 9` to `25 x 39`). Matrices per step are in
`table.md`.

## Reading

- **Prime.** The table shows no change with the prime: every model has the
  same largest degree step and the same largest matrix at `p = 1019` through
  `16427`. At these primes the coefficient values are the only thing that
  changes between inputs, and the F4 rounds do not depend on them.
- **Base size.** The models separate with `B`. The four two-variable x-only
  or y-only systems with the square-free relation (`montgomery-u`,
  `weierstrass-x`, `edwards-y`, `quotient-w-squarefree`) and the control
  move together: 5, 6, 7, 9, 11. `quotient-w-raw-norm` stays at 16 from
  `B = 2` to `B = 6` and is 17 at `B = 8`: it is the highest at `B = 2` and
  the highest at every step, but it rises by one step where the others rise
  by six. `montgomery-affine-slope` goes 6, 7, 8, 8, 9 and
  `edwards-affine-bilinear` 5, 5, 8, 7, 9 (not monotone). At `B = 8` the
  lowest largest degree step is 9 (`montgomery-affine-slope`,
  `edwards-affine-bilinear`) against 11 for the two-variable square-free
  models; those two systems pay for it with the largest matrices.
- **No model keeps a lower degree at every size.** The only model that
  stays flat over a range (`quotient-w-raw-norm`, 16 for `B = 2..6`) is
  flat at the highest value, and it moves at `B = 8`.

## Limits of this table

- Two-term relations only. A larger base in an index-calculus relation is
  normally used with a longer decomposition, which brings a summation
  polynomial in more variables; that system is not exported by this
  repository's coordinate study and was not run.
- The base ladder adds points `[1]G, [2]G, ...` to the base; the planted
  relation still uses `[9]G` and `[27]G`. A different choice of extra base
  points changes the coefficients, not the shape, and (as the prime ladder
  shows) coefficients did not move any degree step here.
- One binary (msolve `0.11.0`), one thread, one host; five primes and five
  base sizes; the largest matrices are small, so no step approached the
  30-minute limit and no unfinished system was observed.
- "Largest degree step" pools the signature-based F4 rounds and the plain
  F4 rounds, as #8314's table does.

## Not attempted

- Decompositions with three or more terms; other curves or coefficients
  `a`; primes below 1019, where field equations could change the rounds;
  other msolve options (`-s`, `-l`) or a second solver; any timing
  comparison.
