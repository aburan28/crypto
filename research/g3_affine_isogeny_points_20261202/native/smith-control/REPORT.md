# smith-control: native port of the Smith pair-type control, and the kappa_p test above p = 47

Standing: every number below is [pcc:unverified]. Toy public parameters only (split even models over `F_p`,
`p < 100`, random 8-point root sets). No algorithm, exponent or speed claim is made.

## What this is

A dependency-free Rust crate (`cargo build --release`, binary `target/release/smith-control`) that ports
`research/g3_affine_twist_20261121/smith.py` line for line: `solve_kernel`, `maps_for_pairing` (rationality
check of the trigonal map for a pair-type kernel), `norm_mod` and `prop4_symbols` (Smith Prop. 4 fibre-norm
symbols). Scope limit kept: no isogeny is evaluated on points, no quartic model is built, nothing beyond what
`smith.py` computes. Files:

- `src/smith.rs`: the port. Map order and the smallest-square-root choice follow the Python, so the per-map
  symbol lists compare in order, not as sets.
- `src/field.rs`, `src/json.rs`: copied unchanged from `native/chi18` (chi18 itself is not modified).
- `src/chi.rs`: copied from `native/chi18/src/main.rs` and `census.rs` (formula loader, `eval_formula`, `in_fp`,
  `lag_key`, `permutations8`, `sigma_table`, `random_irreducible_septic`); logic unchanged.
- `formulas/f_000000.json`: copy of the pair-type formula from the earlier study (9 KB).
- `src/main.rs`: subcommands `verify` and `large`.
- `results/`: small outputs of the runs below (all under 3 KB).

The chi_18 value is evaluated with base field `K = F_p[z]/(f)`, `f` a septic (the chi18 tower is fixed at degree
7), with the 8 roots embedded from `F_p`. The earlier Python used base field `F_p`. The value is an element of
`F_p` either way; the check below shows they agree on all recorded rows.

## Gates

- G1 (all recorded rows reproduced): for each of the 5040 rows of `control.jsonl`, rebuild `F = c * prod (x - u_i)`
  from the recorded `u`, `c`, `pairs`, rerun the native check, and compare `n_maps`, `smith_symbols` (ordered,
  per map) and the `degenerate_system` marker. Result: 5040/5040 reproduced, 0 mismatched; native counts
  degenerate 13, `n_maps` 0: 3307, 1: 151, 2: 1569, which equal the recorded counts. As an extra check the
  recorded `vals[0]` (chi_18 value, first sigma) was recomputed with the native chi_18 evaluator on the 5027
  non-degenerate rows: 5027/5027 equal. Outputs: `results/verify_g1.txt`, `results/verify_g1.json`.
- Negative control: perturb an input and show the output changes. (a) `--perturb u0`: `u[0] -> u[0] + 1 mod p`;
  only 2471/5040 rows reproduced, 2569 mismatched (`results/negctl_u0.txt`). (b) `--perturb c`: `c` times a
  non-square; 3320/5040 reproduced, 1720 mismatched, all of them symbol flips with `n_maps` unchanged
  (`results/negctl_c.txt`). So the comparison can fail and the match is not vacuous. The `none` run exits
  nonzero on any mismatch; perturbed runs do not gate.
- Replay: the `large` run was executed twice; the 2673 emitted row lines are byte-identical (`cmp`), FNV-1a
  digest `b60f2eb3b00c7207`.

## kappa_p test at p = 53 .. 97

Design (frozen before the run, as written in the task): primes 53, 59, 61, 67, 71, 73, 79, 83, 89, 97; 6 curves
per prime; seed 20261204. Streams are per prime and independent of thread scheduling:
curve stream `SplitMix64(seed + 1000003 * p)` (8 distinct `u` by partial Fisher-Yates over `0..p`, then
`c = 1 + below(p-1)`); tower and root-choice stream `SplitMix64(seed + 7 * p)` (septic, tower, fourth-root
choices). All 105 pair-type kernels per curve, same classification as `analyze.py`: degenerate, no rational map,
inconsistent symbols, `S = 0` (chi_18 value 0), else compare. For each compared kernel with Smith symbol `s`:
`row_kappa = s * chi_p(c) * chi_p(val)`; the earlier calibration says `row_kappa = chi_p(-1)`.

| p | p mod 4 | kernels | degenerate | no map | `S = 0` | compared | agree | disagree | observed kappa | `chi_p(-1)` | holds / fails |
|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 53 | 1 | 630 | 1 | 386 | 7 | 236 | 236 | 0 | +1 | +1 | 236 / 0 |
| 59 | 3 | 630 | 0 | 379 | 8 | 243 | 0 | 243 | -1 | -1 | 243 / 0 |
| 61 | 1 | 630 | 0 | 352 | 9 | 269 | 269 | 0 | +1 | +1 | 269 / 0 |
| 67 | 3 | 630 | 0 | 357 | 13 | 260 | 0 | 260 | -1 | -1 | 260 / 0 |
| 71 | 3 | 630 | 1 | 372 | 8 | 249 | 0 | 249 | -1 | -1 | 249 / 0 |
| 73 | 1 | 630 | 0 | 342 | 11 | 277 | 277 | 0 | +1 | +1 | 277 / 0 |
| 79 | 3 | 630 | 0 | 363 | 6 | 261 | 0 | 261 | -1 | -1 | 261 / 0 |
| 83 | 3 | 630 | 0 | 368 | 9 | 253 | 0 | 253 | -1 | -1 | 253 / 0 |
| 89 | 1 | 630 | 0 | 363 | 5 | 262 | 262 | 0 | +1 | +1 | 262 / 0 |
| 97 | 1 | 630 | 0 | 343 | 9 | 278 | 278 | 0 | +1 | +1 | 278 / 0 |

Total: `kappa_p = chi_p(-1)` holds on 2588 compared kernels and fails on 0; no mismatch, so there is no first
mismatch to report. No kernel had inconsistent symbols or a chi_18 value outside `F_p`. Wall time of the whole
`large` run 2.67 s (4 threads; per prime 0.7 to 2.7 s), and of the `verify` run with chi_18 values 14.3 s
(without chi_18 values 0.2 s). Outputs: `results/large.txt`, `results/large.json`.

Reading: on this small panel the calibration `kappa_p = chi_p(-1)`, which was fitted on 8 primes up to 47,
extends to the 10 primes 53 to 97 with every compared kernel on one side (all primes pass the same all-agree or
all-disagree pattern as before). That is a consistency result for the extrapolation, not a derivation of it.
Limits: 6 curves per prime (about 240 to 280 compared kernels each, drawn from only 6 curves, so the kernels of one curve are not independent), `p < 100`, one sigma per kernel, and chi_18 invariance under root choices was not
re-tested at these primes here (it was gated in `native/chi18`).

## Commands

```
cd research/g3_affine_isogeny_points_20261202/native/smith-control
cargo build --release
C=../../../g3_affine_twist_20261121/data/control.jsonl
F=formulas/f_000000.json
target/release/smith-control verify --control $C --formula $F --vals --out results/verify_g1.json
target/release/smith-control verify --control $C --perturb u0 --out results/negctl_u0.json
target/release/smith-control verify --control $C --perturb c  --out results/negctl_c.json
target/release/smith-control large --formula $F --rows /tmp/rows.jsonl --out results/large.json
```

The optional `--rows` file (one line per compared kernel, 441,597 bytes for 2673 rows) is over 64 KiB and was
not placed in Git; the digest above identifies it, and the run regenerates it in seconds.

## Not done

No pcc claim was filed, nothing was committed, and `target/` is build output that should not be committed.
The ports of `sigma_table` and the chi_18 evaluator are copies, so a bug in chi18 would be shared here; the
5027/5027 agreement with the Python `vals` limits that risk for the recorded primes only.
