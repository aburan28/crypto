# S_L replay: an independent evaluator of S_L on every census kernel (R7)

Study `research/g3_affine_isogeny_points_20261202`, PR #6949. Role: validator agent (report text relayed and written to disk by the producer session). Date: 2026-12-05. Standing of every number: `[pcc:unverified]` (one validator session, no pcc claim filed, no second reader). Public toy data only. No isogeny evaluation on points, no explicit quartic model, no exponent or speed statement.

## 0. Disposition

`S_L` reproduced under the specification (replay `validated`, with the shared-specification caveat of section 4). The earlier gap (`census-replay/REPORT.md` section 2.1) is closed for the 1000 main and 100 A/A rows. This is a replay of the function, not a proof that the function or the labels are correct. `[pcc:unverified]`

- New no-dependency Rust crate `validation/sl-replay/` with its own SHA-256, JSON reader, SplitMix64 and field tower, written from `fpeval.py`, `derive.py`, `run.py`, `formulas/` and `CHI18_REPLAY.md`. `native/chi18/src` and `validation/chi18-replay/src` were not opened.
- Design note `DESIGN.md` committed as `c9bc6acb80` and source as `014838e925`, both before the first full run. Results `4295feb1c1`.
- Toolchain rustc 1.97.0; binary sha256 `6872f1ca23196ad71877341c444489e807bf112aedcafcd967452c94092be157`, identical after `cargo clean` and rebuild.

## 1. Inputs (pinned in the binary, equal to `data/census_manifest.json`)

| file | sha256 |
|:--|:--|
| `data/census_main.jsonl` | `6724d34b6104fb0abe2ea362cdd6c7d05c4a0f8b5c586213584cf47c7e689584` |
| `data/census_aa.jsonl` | `020fe39f8374b1b657bb124fbaf2641edee59f97de2e5913805165517dffc343` |
| `formulas/f_001000.json` | `548ddebb57813fc4f5ce589e9581a3e4cb3df669b60941f57246c73e0c4e0f62` |
| `fpeval.py` | `3d250f60b7dae88fb957f5152f912cc04fe759cc63c020a8275479b02c4ac3b2` |
| `derive.py` | `2de49d8827c85dadff3793a5888efa188449a3347148945dfe7d88ebaf445011` |
| `run.py` | `d4e855eb988e984b4f572b5cd7941a62072707fd6551765d06095cff36867db5` |
| `data/main.jsonl` (known-answer arm) | `3df1c091266d81721caf3cfb2107408c45c4bc7aa4074a1711775c2183556721` |

## 2. Results

Main panel (1000 curves, 2000 kernels, seed 20261205): `S_L` in `F_p` 2000/2000; recorded `val` equal 2000/2000; label equal 2000/2000; pooled 977 jac, 996 twist, 27 degenerate, equal to the recorded tally and to `REPORT_CHI18.md`. By prime 53, 59, 61, 67, 71, 73, 79, 83, 89, 97 each of the 200 kernels per prime matched (jac / twist / degenerate: 101/94/5, 108/89/3, 100/97/3, 105/93/2, 79/118/3, 85/112/3, 96/102/2, 101/98/1, 104/93/3, 98/100/2).

A/A panel (100 kernels at each of p = 53, 59): 200/200 `S_L` in `F_p`, 200/200 `val`, 200/200 labels; 92 jac, 107 twist, 1 degenerate.

Known-answer arm (earlier study's own `data/main.jsonl`, p in 17..47): `val` equal 1680/1680; my stable-kernel ordering equals the recorded `L_subsets` on 1680/1680.

Variation runs (AA1 to AA3, seeds 20261251 to 20261253; different `zeta8` power, `sigma` within its class, quadratic non-residue `n`, non-square `m`, fourth-root phases): all agree with the primary run value for value. A fresh-process rerun is byte-identical on all 24 per-kernel files plus summary and hash list (`out/rerun_check.txt`: 26 lines, all `identical`). 21 of 21 self-tests pass. An independent Python cross-check (`crosscheck.py`, shares no code with the crate) gives 0 mismatches; its own self-test gives exactly 1. `[pcc:unverified]`

Per-kernel files (30 KB to 348 KB) are gitignored; their hashes are in `out/HASHES.txt` (sha256 `475c4c52938e3cd5a587d889db498e139d176e96a0a5a148ed788d5430d4ca0a`).

## 3. Negative controls (2200 kernels, seed 20261261)

| control | perturbation | mismatches |
|:--|:--|--:|
| NC-F1 | `k -> k+1`, factor 0 term 0 | 2182 |
| NC-F2 | `k -> k+4` there | 2182 |
| NC-F3 | delete last term of factor 0 | 2182 |
| NC-F4 | first non-zero exponent set to 0 | 2182 |
| NC-S1 | other stable kernel's `sigma` | 2174 |
| NC-S2 | `sigma` of a non-stable class | 2200 |
| NC-S3 | random permutation | 2128 |
| NC-U | `t -> t+1` in the odd model only | 2097 |
| NC-f | `f[0] -> f[0]+1` until irreducible | 2175 |
| NC-K | label with `kappa = +1` | 1089/1089 differ at p = 3 mod 4; 0/1083 at p = 1 mod 4 |

The lowest rate is 2097/2200 = 95.3%. The 18 unchanged kernels in NC-F1 to NC-F4 all have recorded `val = 0`. `[pcc:unverified]`

Extra observation (not requested): the label recomputed at `t+1` equals the recorded label on 2172/2172 non-zero kernels (28 zero kernels skipped), at every prime 53 to 97. This is the label-invariance-in-`t` test asked for by red-team R4 and R7, on 2172 kernels above p = 47. **Correction (ERRATA E4, 2026-12-05):** the invariance follows from an exact identity, `val(t') = val(t) * (f(t')/f(t))^(-27)` (`NC_U_ANALYSIS.md`), so it shows only that the evaluator is Moebius covariant. It is not independent evidence that the labels are correct or not noise, and it does not test `kappa_p` or the shared specification.

Open observation (explained, see `NC_U_ANALYSIS.md` and ERRATA E4): in NC-U, 75 non-zero values coincide against about 29 expected for independent uniform values; the null was wrong, NC-U is a deterministic function of the recorded value. Not analysed; the replay values themselves are close to uniform (collision-rate ratio 0.91 to 1.10).

## 4. Shared-specification caveat

A replay cannot detect an error in the formula file, the model `u_i = 1/(z^(p^i) - t)`, the `sigma` convention or the labelling rule: this crate uses the same ones. A match shows that an implementation written from the specification, sharing no code with the producer's Rust or with `chi18-replay`, computes the recorded `val` on 2200 census kernels and on 1680 recorded Python evaluations. It does not validate the derivation, the `kappa_p` calibration (applied as given; NC-K shows the label depends on it at p = 3 mod 4), the criterion that the square class of `chi_18` decides Jacobian versus twist, or that the census labels are correct. There is no explicit-quartic ground truth above p = 47 in this work. `[pcc:unverified]`

## 5. Ambiguities resolved (declared before running)

The named `PLAN*` file does not exist in the earlier study directory (`PLAN_NATIVE_CHI18.md` of this study was used). The kernel index `L = 0, 1` follows `run.py` (confirmed by 2200 census matches, NC-S1, and 1680 recorded `L_subsets`). The `sigma_table` docstring was set aside in favour of the code. `fpeval.py` silently ignores exponents other than 1 or 2; the replay asserts all exponents are in 0..2 (true). The sign convention (+1 = jac) comes from the census protocol, not the authorised specification; the primary comparison is on `val`.

## 6. Not checked

The recorded `aa` flags beyond being `true`; the second frozen formula `f_110111`; `N1..N3`, `nJ`, Weil bounds (done by the previous validator); the Smith pair-type control; `kappa_p` at any prime; the explicit quartic model; anything above p = 97 or other factorisation types of `f`; the claim that a usable kernel exists (the replay supports only that the label function returns +1). No resume checkpoint or bench record was made: a 1.5 minute deterministic replay, not a benchmark.
