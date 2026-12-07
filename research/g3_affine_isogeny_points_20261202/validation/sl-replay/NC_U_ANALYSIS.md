# NC-U coincidence excess: explained by an exact weight identity of S_L (75 versus about 29)

Study `research/g3_affine_isogeny_points_20261202`, draft PR #6952, branch `claude/g3-nc-u-quartic-1796498611250`. Role: validator.
Date: 2026-12-05. Standing of every number below: `[pcc:unverified]` (one validator session, no pcc claim filed, no second reader).
Public toy data only (p = 53..97, the 2200 census kernels). No isogeny on points, no quartic model, no exponent or speed statement.
Plan frozen before any analysis: `NC_U_PREREG.md`, commit `eb99ffaabe` (pushed before the crate existed).

## 0. Disposition

Explained, and not a defect of the replay. `[pcc:unverified]`

- The excess is real against the null the report used (independent uniform values): 75 against a mean of 31.87 (not "about 29"), sd 5.60,
  exact Poisson-binomial `P(X >= 75) = 3.621041e-11`; 0 of 1,000,000 simulated replicates reach 75 (largest 63).
- The cause is structural. `S_L` obeys the exact identity `val(t') = val(t) * (f(t')/f(t))^(-27)` for every `t'` in `F_p`
  (155,654 kernel/`t'` pairs, 153,482 of them with `t' != t`, 0 violations, all 10 primes, the exponent read independently at each prime is `-27 mod (p-1)`). NC-U
  therefore returns `val(t+1) = val(t) * s^(-27)` with `s = f(t+1)/f(t)`, and the value coincides with the recorded one exactly when
  `s^27 = 1`: when `f(t+1) = f(t)` (any prime), or when `s` has order 3 or 9 (only where `3 | p-1`, order 9 only at p = 73).
- The weight 27 is derived from the formula, not fitted: each of the 72 terms of `f_001000.json` has degree exactly 6 at every one of the
  8 branch labels, 18 factors give 108 per label, and the fourth roots divide it by 4 (section 5).
- Consequences: the label invariance in `t` (2172/2172 in `REPORT.md` section 3) is implied by the odd weight 27 and is not independent
  evidence on the label or on `kappa_p` (section 6); the 28 zero kernels stay zero at every `t'` (section 4, H6); NC-U is a weaker
  control than designed at the five primes with `3 | p-1` (60 of its 75 coincidences) and unchanged at the other five.

## 1. Frozen inputs and tools

| item | value |
|:--|:--|
| `out/R1_P_MAIN.jsonl` | `7586cd08ff27dbd7f7cd5f9a29c4bece7b58e309440975a43d81d93e71ff357e` (equals `out/HASHES.txt`) |
| `out/R1_P_AA.jsonl` | `a4db71ce6a1be725c5b933e2c6d4f02664d95371be406419112c608c4f925d92` |
| `out/NC-U_CENSUS.jsonl` | `c777cd79c21f03f07e1ce4329191c6f474ef7367ed58ee42a2b19f7dceb69fc8` |
| `data/census_main.jsonl`, `data/census_aa.jsonl`, `formulas/f_001000.json` | pinned in the binary, all `pin OK` (`out_ncu/analyze.stdout`) |
| new crate `validation/sl-replay-ncu/` | binary `c0fab12e066e3576e8863b4a08a5359402067321507b62fdc5734575b3791661` (`out_ncu/binary.sha256`); rustc/cargo 1.97.0; sources pinned in `SOURCES.sha256` |
| sl-replay sources | not edited; included through `#[path]`; `sl-replay/SOURCES.sha256` still checks `OK` |
| scan seeds 20261272 and 20261273 | both files `14c427ec9b766c16e8972d6e1063fbb8a2e0d18cdaba5f66b8481cd312831ebd` (identical bytes, 577,580 bytes, not committed) |
| null seed 20261271 | 1,000,000 replicates; histogram sha256 A `8220aa8ff6f094a6c38b5302c2643d695c1dcb56e67b6026043dae6ab8cb4aea`, B `7ec79674b62cca9c52e61852ba53fb342287228f00780b0186e70399e52ea446` (`out_ncu/NULL.txt`) |
| `out_ncu/ncu_pairs.tsv` | `92bbe336f6362e4b58d5ed01f58e1e96c699ae4611189795cb9f78f2835ea158`, 65,828 bytes, over 64 KiB, gitignored |

Commands: `sh validation/sl-replay-ncu/run.sh` (scan A, scan B, analyze, null, Python cross-check). Replays: scan A equals scan B byte for byte; a
fresh-process rerun of `null` and of `analyze` is byte-identical to the stored outputs (checked with `cmp`). The independent Python cross-check
(`ncu_crosscheck.py`, exact `Fraction` and integer arithmetic, `[]` indexing, shares no code with the crate) reproduces every count, expectation and
tail of the crate (`out_ncu/crosscheck.out`). No resume checkpoint or bench record: a deterministic offline analysis of existing outputs.

## 2. Verbatim counts (A1)

```
kernels 2200; recorded zero 28; NC-U zero 28; both zero 28; v=0,w!=0 0; v!=0,w=0 0; eligible (both non-zero) 2172
X (eligible, w = v) = 75; X' (all kernels, w = v, zero-zero included) = 103
expected X under H0 (uniform on F_p^*, sum 1/(p-1) over eligible) = 31.8747, sd 5.6027
  same with rate 1/p over eligible = 31.3977; sum 1/p over all 2200 kernels = 31.8158; sum 1/(p-1) over all = 32.2994; n/mean(p) = 30.7107
exact Poisson-binomial P(X >= 75) = 3.621041e-11; z = 7.70
```

The "about 29" of `REPORT.md` is a rough figure; every exact version is 30.7 to 32.3. The excess is 75 against 31.9, a ratio of 2.35.

Per prime (`out_ncu/analyze.stdout`; exact binomial upper tail at rate `1/(p-1)`, Holm over 10 primes):

| p | kernels | eligible | X_p | expected H0 | P(X_p >= obs) | Holm | X'_p | zero kernels |
|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 53 | 300 | 294 | 7 | 5.654 | 3.377e-01 | 1.000 | 13 | 6 |
| 59 | 300 | 297 | 4 | 5.121 | 7.540e-01 | 1.000 | 7 | 3 |
| 61 | 200 | 197 | 12 | 3.283 | 1.360e-04 | 1.088e-03 | 15 | 3 |
| 67 | 200 | 198 | 8 | 3.000 | 1.125e-02 | 6.752e-02 | 10 | 2 |
| 71 | 200 | 197 | 0 | 2.814 | 1.000 | 1.000 | 3 | 3 |
| 73 | 200 | 197 | 14 | 2.736 | 8.774e-07 | 7.897e-06 | 17 | 3 |
| 79 | 200 | 198 | 18 | 2.538 | 1.506e-10 | 1.506e-09 | 20 | 2 |
| 83 | 200 | 199 | 4 | 2.427 | 2.262e-01 | 1.000 | 5 | 1 |
| 89 | 200 | 197 | 0 | 2.239 | 1.000 | 1.000 | 3 | 3 |
| 97 | 200 | 198 | 8 | 2.062 | 1.228e-03 | 8.596e-03 | 10 | 2 |

The excess sits at p = 61, 67, 73, 79, 97 (X = 60 against 13.62 expected under H0) and not at p = 53, 59, 71, 83, 89 (X = 15 against 18.25).
Those two groups are exactly the primes with `3 | p-1` and without. By kernel index: L = 0 has X = 37 (16.01 expected), L = 1 has X = 38 (15.86).

## 3. Null by simulation (preregistered; SplitMix64 seed 20261271)

`out_ncu/NULL.txt`. Replicate `r` uses `state0 = 20261271 ^ ((r+1) * 0x9E3779B97F4A7C15)`, one draw per eligible kernel in file order.

```
null A: uniform on F_p^* : mean 31.8741 sd 5.6090 max 63 ; replicates with X_r >= 75: 0/1000000 (rule of three upper bound 3.00e-6)
null B: uniform on F_p   : mean 31.4030 sd 5.5653 max 60 ; replicates with X_r >= 75: 0/1000000 (rule of three upper bound 3.00e-6)
```

Agreement with the exact computation (Monte Carlo against exact): `P(X >= 40)` 9.050e-02 against 9.0097e-02; `P(X >= 50)` 1.680e-03 against 1.6515e-03; `P(X >= 60)`
2.0e-06 against 4.716e-06 (2 events, consistent). Post-hoc, not preregistered: the two kernels of a row share `f` and `t`, and the data show that they coincide
together (section 4, H5), so the independence null is generous. A row-clustered null (one uniform ratio per row, both kernels coincide together) has mean 31.875, sd 7.897 and exact
`P(X >= 75) = 1.699e-06`. Either null rejects chance at the preset level 0.001. `[pcc:unverified]`

## 4. Preregistered hypotheses against the outcome

| id | prediction (NC_U_PREREG.md) | outcome | verdict |
|:--|:--|:--|:--|
| H0 | chance, `P(X >= 75) < 0.001` | exact 3.621e-11; simulated 0/1e6; row-clustered 1.699e-06 | chance rejected |
| H1 (a) | one `(e, eps_p)`, `abs(e) <= 60`, `q = eps_p s^e` on every eligible kernel | only `e = -27`, `eps = +1`, on 2172/2172 eligible kernels at every prime; the per-prime solutions are `-27 mod (p-1)` (53: -27,25; 59: -27,31; 61: -27,33; 67: -27,39; 71: -27,43; 73: -27,45; 79: -27,51; 83: -27,55; 89: -27; 97: -27) | pass |
| H1 (b) | `q` equal for L = 0 and 1 | 1072/1072 rows with both kernels eligible | pass |
| H1 (c) | recorded-zero kernels have `w = 0`, no eligible one has | 28/28 and 0/2172 | pass |
| H1 (d) | `X = #{eps s^e = 1}` | `#{s^27 = 1}` = 75 = X; expected under uniform `s`: 75.53 | pass |
| H1 (e) | `e` odd | -27 | pass |
| H1 (f) | full t-scan: `val(t') = val(t) (f(t')/f(t))^e` | 0 violations in 155,654 pairs (153,482 with `t' != t` in the crate's own count: 15288, 17226, 11820, 13068, 13790, 14184, 15444, 16318, 17336, 19008 per prime); integers `e` in -2000..2000 consistent at all 10 primes: [-27] | pass |
| H2 | `w = +-v` | `q` in {1, -1} on 151/2172 (chance 63.7); 75 with `q = 1` and 76 with `q = -1`, both follow from `q = s^-27` | refuted as a general identity |
| H3 | `chi_p(q) = chi_p(s)`; expected X at most about 2 times H0 | 2172/2172 (follows from the odd exponent); expected X under H3 alone 31.54, sd 5.53, plus 3 sd = 48.1 | holds, cannot explain 75 |
| H4 | rate `gcd(m,p-1)/(p-1)`, best `m` equals `abs(e)` up to units | best `m` = 3 (tied with 51, 57), logL -310.425; `m` = 9 and 27: -311.692; H0 (m = 1): -350.015 | partly: subgroup effect confirmed, the literal "best m = 27" is not met (gcd pattern of 3 and 27 differs only at p = 73, section 5) |
| H5 | `X` per `L`; concordance | L=0 37, L=1 38; both coincide in 37 rows, exactly one in 0 rows (independence expectation 0.239) | pass |
| H6 | `w = 0` exactly on the recorded zeros | 28/28; in the scan, zero at every `t'` for all 28, and no non-zero kernel is zero at any `t'` | pass |
| H7 | scan reproduces `v` at `delta = 0` and `w` at `delta = 1`; two seeds agree | 2200/2200 and 2200/2200; scan A = scan B on 2200/2200 kernels (same sha256); 0 of 157,600 evaluations outside `F_p` | pass |

Deviations from the preregistration, stated plainly: (i) the order-of-`q` table is reported per prime for all eligible kernels, not split into coinciding and
non-coinciding (a coinciding kernel has `q = 1`, order 1, by definition); the order of `s` is tabulated beside it. (ii) the hand-calculation hint in
`NC_U_PREREG.md` section 0 gave `e = 9`; the data give `e = -27`; the two share the same `gcd(e, p-1)` at all ten primes. (iii) the sign `eps_p` is
vacuous in the scan (it cancels in `q`); in the one-shot search `eps = -1` never reached a full match. (iv) post-hoc analyses, flagged as such and not
used to reach the verdict: the structural-null goodness of fit, the row-clustered null, the row-level structural null and the per-term degree check of section 5.

## 5. Mechanism: weight -27

Verbatim from the scan check (`out_ncu/analyze.stdout`, `out_ncu/crosscheck.out`):

```
scan delta = 0 equals recorded v on 2200/2200; scan delta = 1 equals NC-U w on 2200/2200; evaluations not in F_p: 0
integers e in -2000..2000 consistent with the scan at every prime (val(t') = val(t) (f(t')/f(t))^e on every pair): [-27]
scan: (kernel, t') pairs with recorded non-zero kernels 155654 ; violations of val(t') = val(t) (f(t')/f(t))^-27: 0 ; ... recorded-zero kernels zero at every t': 28
```

Why the exponent is -27 (post-hoc check of the formula file, `f_001000.json`, 72 terms in 18 factors of 4): for every term the exponent vector `v` over the 28
pairs has `d_i = sum_j v_ij = 6` at each of the 8 branch labels `i`, so each factor has per-label degree 6 and the 18 factors give `D_i = 108` at every label (`validation/sl-replay-ncu/formula_degrees.py`, output `out_ncu/formula_degrees.out`: "sum over factors of per-label degree d_i: [108, 108, 108, 108, 108, 108, 108, 108]"). Changing `t` to `t' = t + delta` sends the
branch values `u_i = 1/(r_i - t)` to `u_i / (1 - delta u_i)` (a Mobius map of determinant 1 that fixes `u_7 = 0`), so each difference `u_j - u_i` is divided by
`(1 - delta u_i)(1 - delta u_j)`, each `rho_ij` (a fourth root) by the fourth root of that product, and `S_L` is multiplied by
`prod_i (1 - delta u_i)^(-D_i/4) = (f(t')/f(t))^(-27)`, because `prod over the 7 finite roots of (1 - delta u_i) = prod (r_i - t')/(r_i - t) = f(t')/f(t)`. The
phases (fourth roots of unity, `zeta8`) cancel in `F_p`, which the scan confirms numerically on all 155,654 pairs; this is a numerical confirmation on the
census data plus the degree count, not a symbolic proof.

Effect on NC-U: `val(t+1) = val(t) s^(-27)`. So `w = v` iff `s^27 = 1`, `s = f(t+1)/f(t)`:

| group | primes | `gcd(27, p-1)` | coinciding kernels by order of `s` | X | expected under H0 |
|:--|:--|:--|:--|--:|--:|
| `3` does not divide `p-1` | 53, 59, 71, 83, 89 | 1 | order 1 only (`f(t+1) = f(t)`): 7, 4, 0, 4, 0 | 15 | 18.254 |
| `3 | p-1` | 61, 67, 79, 97 | 3 | order 1 or 3: (8, 4), (4, 4), (4, 14), (4, 4) | 12 + 8 + 18 + 8 = 46 | 10.883 |
| `9 | p-1` | 73 | 9 | order 1, 3, 9: 4, 4, 6 | 14 | 2.736 |

Totals by order of `s`: order 1: 39, order 3: 30, order 9: 6 (sum 75). If `s` were uniform, the expectation is `sum gcd(27,p-1)/(p-1)` = 75.53; the
observed 75 is inside the structural null (mean 75.532, sd 8.413, `P(X >= 75) = 0.5420`, `P(X <= 75) = 0.5054`). Per prime, the structural null at kernel level gives
two small tails (p = 79: 18 against 7.615, `P(>=) = 0.001`; p = 73: 14 against 24.625, `P(<=) = 0.010`); counted by rows, the independent units, they are
9 against 3.846 (`P(>=) = 0.0151`) and 7 against 12.5 (`P(<=) = 0.0576`), none significant after 10 primes and two sides. These concern which `(f, t)` pairs the
census drew, not the function. `[pcc:unverified]`

## 6. What this changes, and what it does not

- NC-U was not an independent-uniform control, so the 29-versus-75 comparison was the wrong null. The negative control still behaves: 2097 of 2200 kernels
  change; the 103 unchanged are the 28 zero kernels plus the 75 with `s^27 = 1`. Nothing in the replay's disposition (`REPORT.md` section 0) changes.
- `label = kappa_p chi_p(c) chi_p(val)` with `val = h f(t)^(-27)` and an odd exponent gives `label = kappa_p chi_p(h)` where `h(f, L) = val f(t)^27` does not depend on `t`.
  The label invariance in `t` (2172/2172, `out/extra_t_invariance.out`) is therefore a consequence of the weight being odd. It checks that the implementation of the
  odd model `u_i = 1/(z^(p^i) - t)` is Mobius covariant, but any Mobius-covariant formula of odd weight passes it: it does not test the formula's correctness, `kappa_p`, or the
  criterion that the square class decides Jacobian versus twist. The `REPORT.md` section 3 wording "tests mutual consistency of formula, odd model and class" should read
  "tests Mobius covariance of the evaluator".
- The census `t` carries no information beyond `(f, L)`: any `t` gives the same label. A tighter negative control of the `t` handling would use a `t'` with `(f(t')/f(t))^27 != 1`
  (or both `t'` and `f` perturbed), so that no coincidence is possible by structure.

## 7. Not checked

The second frozen formula `f_110111` (its weight was not computed); other factorisation types or primes above 97; a symbolic proof of the identity; that the producer's
native census instrument obeys the same identity away from the recorded `t` (it matches the replay at the 2200 recorded points only); the derivation of the formula, the
`kappa_p` calibration, and the census labels (shared-specification caveat of `REPORT.md` section 4 stands); any explicit-quartic ground truth. No claim is made about exponent or
speed.
