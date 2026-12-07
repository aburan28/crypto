# Census label replay (R7) and fair-coin power control (R4)

Study `research/g3_affine_isogeny_points_20261202`. Role: validator agent (report text relayed and written to disk by the producer session). Date: 2026-12-04. Standing of every number: `[pcc:unverified]` (one validator session, no pcc claim filed, no second reader). Public toy data only (primes 53 to 97). No isogeny evaluation on points, no quartic model, no exponent or speed statement.

## 0. Disposition

| # | Requirement | Result |
|:--|:--|:--|
| 1a | New Rust, no-dependency evaluator, not copied from `native/chi18/src` | PARTIAL. Crate written; it implements what the named documents define. It does not implement `S_L`, because they do not define it (section 2.1). |
| 1b | If the spec is insufficient, say so and stop with the gap | DONE (section 2.1). |
| 1c | Compare every row | NOT ATTEMPTED for `S_L`. DONE for the label arithmetic from the recorded `val` and the instance gates: 0 mismatches. This is not a replay of `S_L`. |
| 2 | Fair-coin null, seed 20261205 | DONE. Observed fractions are inside the null central 95% on every statistic, in both null variants. |

Overall: the `val` values of the 1000 main and 100 A/A rows were **not** recomputed (`insufficient_evidence`, because of the spec gap, not a mismatch). The power control is complete. `[pcc:unverified]`

## 1. Binding

- Branch `claude/g3-census-replay-179640407424672` (draft PR #6863); base commit `a00cbf5ed7`; design freeze `8d6a8a8efa` (pushed before the first run); results `587eb8a4a6`; ledger `1bf4e20f43`.
- Inputs: `data/census_main.jsonl` sha256 `6724d34b6104fb0abe2ea362cdd6c7d05c4a0f8b5c586213584cf47c7e689584`; `data/census_aa.jsonl` `020fe39f8374b1b657bb124fbaf2641edee59f97de2e5913805165517dffc343`; formula file `548ddebb57813fc4f5ce589e9581a3e4cb3df669b60941f57246c73e0c4e0f62`; equal to `data/census_manifest.json`.
- Producer binary hash `52e4774bbf76e5b78477ed1a437457b5698ba0e169005a7f57e8bd84fa705510` equals the manifest (hashed only, not run, sources not opened).
- Toolchain rustc 1.97.0, cargo 1.97.0. This crate's binary `0cd9f2a3ee82a93a57b57e73c4161accd7178edcc4d656aa3602c12f29aa3f9c`, identical after `cargo clean` and rebuild. `target/` gitignored; 4 unit tests pass.
- Commands (`run.sh`): `cargo build --release`; `census-replay check` (29 s); `census-replay null` (4.8 s).

## 2. Part 1: label replay

### 2.1 Spec gap: `S_L` is not defined by the named documents

The label is `s = kappa_p * chi_p(f(t)) * chi_p(S_L)` (`native/PROTOCOL_CHI18_CENSUS.md:17`). `kappa_p`, `f(t)` and the Legendre symbol are defined there; `S_L` is not. The protocol names the formula file and `sigma` (line 27) and nothing more. The three named documents contain no definition of the keys `a`, `b1`, `b2`, `terms`, `pairs`, `L_subsets`, of the 28 fourth roots, of the odd-to-even `u_i` model, of the `sigma` convention, or of the degree-28 field. These are defined in `research/g3_affine_twist_20261121/{fpeval.py,derive.py,run.py}` and `formulas/`, which this validator did not read (nor `native/chi18/src`, nor `validation/chi18-replay/src`).

To unblock: (a) authorise those files as the specification and re-dispatch an `S_L` evaluator over all 1100 rows (the shared-specification caveat of `CHI18_REPLAY.md` then applies), or (b) run the existing `validation/chi18-replay` binary on the census rows (the red team's R7 remedy). `[pcc:unverified]`

### 2.2 What the documents do define, recomputed (not an `S_L` replay)

From `out/check.out`; the label arithmetic takes the recorded `val` as given.

| check (main panel, 1000 rows, 2000 kernels) | result |
|:--|:--|
| `f` monic degree 7, `f(0) != 0`, coefficients in `[0,p)` | 0 failures |
| `f` irreducible | 0 failures |
| recorded `c` equals `f(t) mod p` | 0 failures |
| kernels `L = 0, 1`; every `aa` true | 0 failures |
| label `chi_p(-1) chi_p(c) chi_p(val)` equals recorded label | 0 mismatches of 2000 |
| `N1, N2, N3` recounted over `F_p, F_p^2, F_p^3` | 0 of 1000 rows differ |
| Weil roots real in range; `#J` equals recorded `nJ`; `nJ` prime | 0 failures |
| per-prime table and pooled tallies of `REPORT_CHI18.md` (977 jac, 996 twist, 27 degenerate, at-least-one 736, 740 under kappa = +1, agreement 493/973) | equal |

A/A panel (100 rows, 200 kernels): 0 failures, 0 label mismatches, `N1..N3` equal on 100 of 100 rows, `r = 92/199 = 0.4623 [0.394, 0.532]`, 1 degenerate kernel. Negative controls: `val + 1` gives 1067 label mismatches of 2000; `f[0] + 1` changes `N` on 30 of 30 rows. This adds nothing about whether `val` is the right `S_L`. `[pcc:unverified]`

## 3. Part 2: fair-coin null (R4)

Design frozen before the first run (`PROTOCOL_NULL.md`, `seed_manifest_null.json`). SplitMix64, seed 20261205, one stream per prime per replicate. Null A keeps the 27 degenerate kernels and flips a coin on the rest; null B flips a coin on all 2000; label shuffle permutes the 1973 observed labels. 100000 replicates each (20000 per alternative); a rerun is byte-identical. `[pcc:unverified]`

Observed: `r = 977/1973 = 0.4952 [0.4732, 0.5172]`; usable `736/1000 = 0.7360 [0.7078, 0.7624]`; agreement `493/973 = 0.5067 [0.4753, 0.5380]`.

| null | statistic | null centre | z | two-sided p |
|:--|:--|:--|--:|:--|
| A | r | 0.5000 | -0.43 | 0.6853 (exact) |
| A | usable | 0.7432 | -0.53 | 0.6108 (exact) |
| A | agreement | 0.5000 | +0.42 | 0.7005 (exact) |
| B | r | 0.5000 | -0.43 | 0.6707 (MC) |
| B | usable | 0.7500 | -1.02 | 0.3067 (exact) |
| B | agreement | 0.5000 | +0.42 | 0.6803 (MC) |
| shuffle | usable | 0.7385 | -0.32 | 0.7499 (MC) |
| shuffle | agreement | 0.4998 | +0.43 | 0.6776 (MC) |

Frozen decision rule (three clauses) pass rate under coins: 0.9477 (null A), 0.9405 (null B).

Power against `P(jac) = q`:

| q | detect-r | detect-usable | rule-fails |
|--:|--:|--:|--:|
| 0.500 | 0.0483 | 0.0491 | 0.0519 |
| 0.516 | 0.2878 | 0.1990 | 0.0524 |
| 0.550 | 0.9929 | 0.9434 | 0.1089 |
| 0.600 | 1.0000 | 1.0000 | 0.9866 |
| 0.700 | 1.0000 | 1.0000 | 1.0000 |

## 4. What this shows and does not show `[pcc:unverified]`

Shows: (1) the three census fractions are not distinguishable from independent fair-coin labels (largest |z| 1.02; p 0.31 to 0.70); (2) the frozen decision rule has no power against "the labels are noise" (passes 94 to 95 times in 100 on coins), agreeing with red-team R4; (3) the statistics are weak even against modest departures (at q = 0.516, detect-r 0.2878); (4) the kernel pairing is inside the shuffle null.

Does not show: that the labels are noise (the study's theory predicts coin-like aggregates for a correct label too), that they are correct, anything about `kappa_p`, or anything per kernel. Per-kernel evidence would be label invariance in `t` at `p > 47`, the explicit quartic point-count check above `p = 47`, and an independent `S_L` replay. Wording consistent with the results: "the label function returns +1 on 0.736 of curves", not "a usable kernel exists for about three quarters".

## 5. Not done

`S_L` recomputation; formula re-derivation; `kappa_p` calibration; explicit quartic; label invariance in `t`; census rerun; same-seed rerun of one prime (R6); `val` distribution and the earlier NC1 excess (R7 second half); the recorded `aa` values beyond being `true`. Caveats: f64 Weil check (tolerance 1e-9), `#J` primality by trial division, null B compares fractions with different denominators (1973 against 2000, 973 against 1000).
