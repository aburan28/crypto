# F1: additive-hash z-test on the mu_6 orbit labels X = x^3, Y = y^2 (j = 0)

Follow-up F1 of the goal-engine search (Q1 section 6, falsifier 1), mirroring `leads/d_engine/P2-approx-homomorphism-test.py`. Every number below is `[pcc:unverified]`. Development check on a shared host, not an admitted run. Script `f1_hash_test.py` (raw `f1_raw.json`, log `f1_output.txt`), tables by `make_results.py`.

## Setup

| p | b | N = #E(F_p) (prime) | distinct X = distinct Y | direct-addition mismatches vs index arithmetic | CPU s (whole script) |
|--|--|--|--|--|--|
| 131113 (2^17+) | 5 | 131797 | 21966 (= N/6 = 21966.2) | 0/3000 | 33.4 |
| 1048609 (2^20+) | 29 | 1047379 | 174563 (= N/6 = 174563.2) | 0/3000 | 33.4 |

Curves y^2 = x^3 + b, p = 1 mod 3. p = 131101 (first candidate above 2^17) has no prime-order twist (b < 200 all composite), so p = 131113 was used. Order by baby-step giant-step on random points in the Hasse interval (unique candidate), then confirmed by full enumeration of the group (N additions return the identity). Pairs (P, Q) = (sG, tG) with s, t uniform in [1, N-1], s + t != 0 mod N, 300,000 drawn per seed (about 300,000 kept). P + Q is read as the point with index (s + t) mod N of the enumerated table; this was checked against the affine addition formula on 3000 random pairs per prime (0 mismatches). The enumeration is the only place the dlog is used (and by the positive control).

Seeds: first 64 bits of SHA-256(`fp_ic_p25:F1:<k>:<cell>`), k in {0, 1}, cell `p17` / `p20` for the pair draw, `p<bits>:negctlM:<j>` (j = 0..19) and `p<bits>:negctl` for controls, `p<bits>:curve` for the curve search. The same pairs are used for the true labels and every control within one (p, k) (paired design). Exact values are in `f1_raw.json` under `summary`.

## Statistic

Same as the earlier test: for a hash h into Z_M, the difference h(P+Q) - h(P) - h(Q) mod M is histogrammed; chi2 against uniform over M cells; z = (chi2 - (M-1)) / sqrt(2(M-1)). Two hash families: `mod` (X mod M, Y mod M) and `top` (floor(M*X/p), floor(M*Y/p), the earlier test's form). Label kinds: `X`, `Y`, and the pair `XY` (difference vector in Z_M^2, M^2 cells). Extra column `cont`: chi2 of independence of h(P+Q) from the pair (h(P), h(Q)) (a general contingency test, any predictor, not only additive; M <= 16), z standardized with dof (M^2-1)(M-1).

**XY artifact and its calibration.** Y = X + b (mod p), so the pair (X mod M, Y mod M) is a function of X mod M plus a rare wrap term. The XY difference vector therefore concentrates on a line and the plain chi2-vs-uniform z is huge for any labelling with that relation (true and controls alike). The XY cell is therefore judged by `XYemp`: z of the cell's chi2 against the mean and sd of the same chi2 over 20 matched controls (leave-one-out for the controls themselves).

**Controls.** Negative (matched, 20 per (p, k)): the multiset of true X labels is randomly permuted over the N/6 orbit classes (so label marginals and orbit-constancy are exact), Y = X + b. Negative (independent): X and Y labels permuted over orbits independently. Positive: (a) additive hash of the dlog, h = floor(M*idx/N) and h = idx mod M, same statistic; (b) labels linear in the dlog with Y = X + b through the full XY and contingency pipeline. Per-point iid random labels were tried first and rejected: the true labels are constant on orbits, so their quenched variance is larger and the iid control miscalibrates XYemp (a first pass gave a spurious XYemp of 9.3 at p = 1048609).

## z-table of the true labels (columns: seed k = 0 | k = 1)

### p = 131113

| label | hash | M | additive z (k0 \| k1) | contingency z (k0 \| k1) | XYemp z (k0 \| k1) |
|--|--|--|--|--|--|
| X | mod | 2 | 0.84 \| -0.27 | -0.12 \| 0.42 | - |
| X | mod | 4 | 0.47 \| -0.29 | -1.23 \| -1.51 | - |
| X | mod | 16 | -1.09 \| 0.75 | -0.61 \| -0.61 | - |
| X | mod | 64 | -0.44 \| 1.13 | - | - |
| X | top | 2 | -0.71 \| -0.16 | -0.17 \| -0.82 | - |
| X | top | 4 | 2.14 \| -0.48 | 0.33 \| -1.39 | - |
| X | top | 16 | -0.84 \| 1.38 | -0.10 \| 0.14 | - |
| X | top | 64 | -0.91 \| 0.83 | - | - |
| Y | mod | 2 | 0.85 \| -0.25 | -0.11 \| 0.45 | - |
| Y | mod | 4 | 0.48 \| -0.30 | -1.21 \| -1.48 | - |
| Y | mod | 16 | -1.11 \| 0.76 | -0.61 \| -0.63 | - |
| Y | mod | 64 | -0.43 \| 1.12 | - | - |
| Y | top | 2 | -0.71 \| -0.12 | -0.22 \| -0.80 | - |
| Y | top | 4 | 2.11 \| -0.51 | 0.31 \| -1.39 | - |
| Y | top | 16 | -0.81 \| 1.37 | -0.05 \| 0.40 | - |
| Y | top | 64 | -0.74 \| 0.97 | - | - |
| XY | mod | 2 | artifact (see above) | - | -0.59 \| 0.50 |
| XY | mod | 4 | artifact (see above) | - | -0.54 \| 0.43 |
| XY | mod | 16 | artifact (see above) | - | -0.93 \| 0.67 |
| XY | mod | 64 | artifact (see above) | - | -0.62 \| 1.27 |
| XY | top | 2 | artifact (see above) | - | -0.92 \| 0.48 |
| XY | top | 4 | artifact (see above) | - | -1.10 \| 2.72 |
| XY | top | 16 | artifact (see above) | - | -0.71 \| 1.04 |
| XY | top | 64 | artifact (see above) | - | -1.81 \| 0.62 |

### p = 1048609

| label | hash | M | additive z (k0 \| k1) | contingency z (k0 \| k1) | XYemp z (k0 \| k1) |
|--|--|--|--|--|--|
| X | mod | 2 | 1.15 \| -0.46 | 1.98 \| -0.42 | - |
| X | mod | 4 | 0.63 \| -0.66 | 0.54 \| -1.16 | - |
| X | mod | 16 | 0.66 \| 0.94 | -0.13 \| 0.68 | - |
| X | mod | 64 | 1.11 \| 1.38 | - | - |
| X | top | 2 | -0.30 \| -0.21 | 0.28 \| -0.63 | - |
| X | top | 4 | -0.55 \| -0.23 | 0.34 \| -1.50 | - |
| X | top | 16 | 0.12 \| 0.42 | -0.74 \| -0.98 | - |
| X | top | 64 | 0.44 \| -0.64 | - | - |
| Y | mod | 2 | 1.22 \| -0.48 | 2.04 \| -0.43 | - |
| Y | mod | 4 | 0.67 \| -0.69 | 0.56 \| -1.17 | - |
| Y | mod | 16 | 0.60 \| 0.93 | -0.15 \| 0.73 | - |
| Y | mod | 64 | 1.11 \| 1.40 | - | - |
| Y | top | 2 | -0.20 \| -0.26 | 0.41 \| -0.63 | - |
| Y | top | 4 | -0.57 \| -0.25 | 0.28 \| -1.50 | - |
| Y | top | 16 | 0.05 \| 0.47 | -0.61 \| -0.96 | - |
| Y | top | 64 | 0.58 \| -0.77 | - | - |
| XY | mod | 2 | artifact (see above) | - | -0.24 \| -0.50 |
| XY | mod | 4 | artifact (see above) | - | -0.23 \| -0.51 |
| XY | mod | 16 | artifact (see above) | - | -0.04 \| -0.20 |
| XY | mod | 64 | artifact (see above) | - | 0.25 \| 0.55 |
| XY | top | 2 | artifact (see above) | - | -0.84 \| -0.21 |
| XY | top | 4 | artifact (see above) | - | -1.17 \| -1.79 |
| XY | top | 16 | artifact (see above) | - | 0.44 \| -0.73 |
| XY | top | 64 | artifact (see above) | - | 1.26 \| -0.52 |

## Controls

Positive control, dlog-based additive hash (z, seed k = 0; k = 1 within 1 of it):

| p | h | M = 2 | M = 4 | M = 16 | M = 64 |
|--|--|--|--|--|--|
| 131113 | floor(M*dlog/N) | 0.7677 | 1.225e+05 | 3.834e+05 | 8.285e+05 |
| 131113 | dlog mod M | -0.5538 | 1.225e+05 | 3.834e+05 | 8.285e+05 |
| 131113 | XY-form, X=Y=floor(M*dlog/N) | 1.225e+05 | 3.834e+05 | 1.687e+06 | 6.786e+06 |
| 1048609 | floor(M*dlog/N) | -0.5327 | 1.225e+05 | 3.834e+05 | 8.285e+05 |
| 1048609 | dlog mod M | -0.7012 | 1.225e+05 | 3.834e+05 | 8.285e+05 |
| 1048609 | XY-form, X=Y=floor(M*dlog/N) | 1.225e+05 | 3.834e+05 | 1.687e+06 | 6.786e+06 |

M = 2 is blind for the dlog hash by construction (the carry bit is uniform; the earlier test shows the same 0.03). N is prime, so no M divides it and the wrap-around keeps the mod hash from being exactly additive; z is huge for M >= 4 in every row, so the detector sees an additive structure when one exists.

Positive control through the full label pipeline (labels linear in dlog, Y = X + b), min over the 2 seeds of the largest-cell z per statistic:

| p | additive z (X,Y cells, min over cells of \|z\|, M >= 4) | contingency z (min over M >= 4... all M <= 16 cells) | XYemp (min over cells, M >= 4) |
|--|--|--|--|
| 131113 | 1.225e+05 | 11.17 (min over M = 2 too) | 1.84e+04 |
| 1048609 | 1.225e+05 | 0.4039 (min over M = 2 too) | 9730 |

Negative controls (max |z| over the cells of that kind; 2 seeds x 20 matched or 1 independent):

| p | control | statistic | cells | max abs z | cells with abs z > 4 |
|--|--|--|--|--|--|
| 131113 | matched permuted (Y = X + b) | add | 640 | 4.70 | 2 |
| 131113 | matched permuted (Y = X + b) | cont | 480 | 3.96 | 0 |
| 131113 | matched permuted (Y = X + b) | XYemp | 320 | 3.76 | 0 |
| 131113 | independent permuted X, Y | add | 32 | 4.29 | 1 |
| 131113 | independent permuted X, Y | cont | 24 | 2.80 | 0 |
| 1048609 | matched permuted (Y = X + b) | add | 640 | 3.58 | 0 |
| 1048609 | matched permuted (Y = X + b) | cont | 480 | 3.83 | 0 |
| 1048609 | matched permuted (Y = X + b) | XYemp | 320 | 3.63 | 0 |
| 1048609 | independent permuted X, Y | add | 32 | 2.76 | 0 |
| 1048609 | independent permuted X, Y | cont | 24 | 3.03 | 0 |

The permuted controls reach |z| about 4 to 5 in a few of the 1,000+ M = 2 and M = 4 cells (quenched label noise on a finite group; the pair draws reuse the same N points), so the |z| <= 4 cut has a small false-positive rate on null labels; the true labels sit well inside it.

## Decision

Cells judged: 144 (X and Y additive, X and Y contingency, XY via XYemp; both primes, both seeds, both hash families, M in {2, 4, 16, 64}); largest |z| = 2.72 (XYemp, label XY, top, M = 4, true/k1). The pair label (X mod M, Y mod M) is determined by X (Y = X + b), so it adds no information beyond the X cells.

**no additive structure beyond chance (|z| <= 4 in every cell)**

## Limits

- Labels tested: x^3 and y^2 only, with the two hash families; a non-additive or higher-order dependence (for example on the degree-3 map f_alpha of Q1 section 1) is outside this statistic, though the contingency column covers any dependence of h(P+Q) on (h(P), h(Q)) for M <= 16.
- Two primes (about 2^17 and 2^20) and two seeds; the test cannot see structure with effect below the sampling noise of 300,000 pairs (cell frequencies about 1/M^2).
- Multiplier variants c*X mod p of the earlier test were not run.
- Quenched noise: pair draws reuse N points, so repeated seeds are not fully independent replicates of the label function; controls calibrate this.
- Everything `[pcc:unverified]`; no replay certificate, no validator report, no gate evidence, no isolab execution (development check on a shared host, about 40 s wall, under the 5 CPU-minute budget).

Storage note (2026-12-05): `f1_raw.json` (330,541 bytes, SHA-256 in `f1_raw.json.sha256`) exceeds the repository's 64 KiB data threshold even gzip-compressed, and this container has no artifact-store credentials, so it is committed as xz-compressed parts `f1_raw.part*of*.json.xz`; each part carries the shared top-level fields plus a slice of the split list key named in `_split_key`. Reassemble by decompressing each part, concatenating the slices in part order, and restoring the shared fields.
