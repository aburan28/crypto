# Where the binary k-sum incumbent's cost goes, and `split=1` + `targets=stride-renew` against it (2026-12-01)

Every number is `[pcc:unverified]`. Counted cost (L0), single thread, one shared local host, not an admitted measurement: no leaderboard/benchmarks row, no `VALIDATION.json`. Scope: generic random-binary curves
(n = 21, 24, 27, the parent lane's three curves), ONE target charged cold, no multi-target method, no weak family. No `src/` edit and no Rust build (the parent's `ecbench`, sha256 `3cadd212...`, `BINARY.sha256`).
Frozen design: [`PROTOCOL.md`](PROTOCOL.md) (`PROTOCOL.sha256`, registered 2026-12-01T17:37:56Z, before any session of this lane; one wording fix to a quoted prior-art number was made before the gate ran).

![k-sum psr vs incumbent](figure.svg)

## What this is, and is not

No new mechanism. After the breakdown I found no cost-honest candidate-selection mechanism that is new and implementable without editing files reserved to others (the sibling-pair walk has no binary-group
implementation; it lives in `ic_boundary.rs`). The arm tested is two **existing** library options the parent's arms did not use: `split=1` (build term) and `targets=stride-renew` (walk-overhead term).
`research/ic_ksum_split_20261118` measured the same levers on the same three curves with an older harness (best psr/p 0.779, 0.821, 0.867 at w = 0), so this is a **re-measurement at the current HEAD of an existing
lever, on the parent's cells, with the incumbent identity-gated**, and the predictions were informed by that study. The measured reduction of the generic binary k-sum cost is a constant factor; no exponent changes,
rho stays ahead everywhere.

## 1. Breakdown of the incumbent's counted cost (`breakdown.py`, `breakdown.json`; the parent's raw records, 432 runs per arm per curve)

Share of S0 (w = 0, GAE / sqrt r):

| arm | S0 | table build (oracle_setup adds) | one addition per trial (walk step) | walk overhead (jump table, restarts, scalar mults) | FB + LA + verify |
|:--|--:|--:|--:|--:|--:|
| B21 `k5-p-p0` | 6.385 | 42.0 % | 39.0 % | 18.4 % | 0.5 % |
| B24 `k5-p-p0` | 6.511 | 29.1 % | 54.5 % | 15.7 % | 0.6 % |
| B27 `k5-p-p0` | 6.096 | 55.0 % | 39.3 % | 5.5 % | 0.2 % |
| B21 `k4-p-p0` | 6.549 | 30.9 % | 48.9 % | 19.6 % | 0.5 % |
| B24 `k4-p-p0` | 6.500 | 50.0 % | 36.1 % | 13.1 % | 0.7 % |
| B27 `k4-p-p0` | 6.592 | 53.1 % | 41.3 % | 5.3 % | 0.3 % |

Priced native work U (S(w) = S0 + w U) is 7.3-8.7 per sqrt r, as large as S0: per trial one lookup and one guard probe (both priced), plus the table's insert attempts (1.4-3.1 per sqrt r). The dominant terms are the table
build (29-55 %) and the one-addition-per-candidate (36-55 %); candidate verification (linear algebra, final check) is under 0.5 %. The hit rate is about 1e-3 to 2e-3 a candidate (B27 `k5`: 11.3k trials for 13 relations),
so the cost is (build) + (relations needed) / (hit rate) x (one addition + two priced probes). `split=1` removes build additions; `stride-renew` removes the jump-table walk's overhead.

## 2. Result (432 runs per arm per curve, 24 arms, 9 sessions of 3 curves x 3 replicates; paired by (replicate, target, round), `ecbench compare`, pooled over the 3 sessions, cluster-bootstrap 95 % intervals, 4000 resamples)

Same-configuration ratio `k5-psr-p0 / k5-p-p0` (N0 = 9, 9, 12; `psr` below 1 is cheaper):

| curve | w = 0 | w = 0.1 | w = 1 |
|:--|--:|--:|--:|
| B21 | 0.767 [0.747, 0.788] | 0.790 [0.768, 0.813] | 0.887 [0.857, 0.916] |
| B24 | 0.825 [0.794, 0.855] | 0.847 [0.814, 0.879] | 0.932 [0.892, 0.972] |
| B27 | 0.876 [0.858, 0.894] | 0.891 [0.872, 0.910] | 0.950 [0.925, 0.975] |

`k4-psr-p0 / k4-p-p0`: B21 0.815 / 0.839 / 0.932, B24 0.830 / 0.847 / 0.917, B27 0.902 / 0.912 / 0.951 at w = 0 / 0.1 / 1 (all upper ends below 1; largest 0.974).
Single levers at k = 5, w = 0 / 1: `ps/p` 0.918, 0.943, 0.910 / 0.962, 0.976, 0.960 (B21, B24, B27); `pr/p` 0.849, 0.881, 0.966 / 0.925, 0.956, 0.990 [0.965, 1.015] (B27 at w = 1 is not below 1: stride-renew alone gains nothing there).

Best against best (minimum pooled S over the 8 arms of each family, N0 + {-1, 0, 1, 2}); strictest arms: B21 `k5-p-p0` vs `k5-psr-p0`, B24 `k4-p-m1` (w = 0, a 1.4 % near-tie with `k5-p-p0`) then `k5-p-p1` vs `k5-psr-p1`, B27 `k5-p-p0` vs `k5-psr-p0`:

| curve | w = 0 | w = 0.1 | w = 1 |
|:--|--:|--:|--:|
| B21 | 0.767 [0.747, 0.788] | 0.790 [0.768, 0.813] | 0.887 [0.857, 0.916] |
| B24 | 0.811 [0.790, 0.831] | 0.819 [0.803, 0.835] | 0.903 [0.882, 0.925] |
| B27 | 0.876 [0.858, 0.894] | 0.891 [0.872, 0.910] | 0.950 [0.925, 0.975] |

The order psr < incumbent holds at all three weights on every curve (§5a ranking satisfied). **Where the gain comes from (counted operations removed, not relabelled):** at `k5-p-p0` -> `k5-psr-p0`, B27: build additions 3.354 -> 2.811 per sqrt r
(`split`), walk overhead 0.332 -> 0.091 (relations-phase doublings 0.190 -> 0.029, scalar mults 0.008 -> 0.001), one addition per trial 2.394 -> 2.427 (about unchanged), and the priced U 7.578 -> 7.644 (unchanged within noise: lookups, guard probes and table
inserts are the same per trial). The per-curve table is in `results.json` (`curves.<n>.components`). The band prices neither arm's `walk_modr_adds`; the incumbent's walk hashes (`walk_mix_hashes`, about 2 per sqrt r, unpriced by the band) are absent
from `psr`, so charging them (the parent's reading (c)) would only widen the gap; no claim rests on it and it was not recomputed.

### Distance remaining to the matched `rho-neg` (S(arm) / S(rho-neg); never a pass/fail gate)

| curve | w | incumbent, band as printed (a) | psr, (a) | incumbent, rho priced as lane B (b) | psr, (b) |
|:--|--:|--:|--:|--:|--:|
| B21 | 0 | 4.86 | **3.73** | 4.86 | 3.73 |
|  | 0.1 | 4.33 | 3.42 | 4.98 | 3.94 |
|  | 1 | 2.97 | 2.63 | 5.56 | 4.93 |
| B24 | 0 | 5.55 | **4.50** | 5.55 | 4.50 |
|  | 0.1 | 4.96 | 4.06 | 5.72 | 4.68 |
|  | 1 | 3.27 | 2.95 | 6.17 | 5.57 |
| B27 | 0 | 5.69 | **4.99** | 5.69 | 4.99 |
|  | 0.1 | 5.03 | 4.48 | 5.86 | 5.22 |
|  | 1 | 3.44 | 3.27 | 6.65 | 6.31 |

Reading (a) is what the current `ecbench band` prints (it prices the rho records' `jump_selections`, which lane B's rho lacked: the parent's finding); reading (b) prices rho as lane B did and is the like-for-like one. The decrease from the incumbent
to `psr` within one column is measured; the decrease between columns (a) and (b) at w > 0 is the parent's accounting difference and is not an improvement. Rho is still ahead at every cell and weight (the closest, B21 w = 1 reading (a), is 2.63 times rho).

## 3. Predictions (frozen in PROTOCOL.md section 4)

| id | prediction | outcome |
|:--|:--|:--|
| P1 | all verified; every verify receipt ok | **held**: 31,104 records (9 sessions x 24 arms x 144) all `verified` (10,368 per curve); 9 verify receipts ok, 150 replayed runs each, all reproduced |
| P2 | identity gate: every incumbent and rho record equals the parent's | **held**: 14,256 records (arms `k{4,5}-p-*`, `k5-p-p0-aa`, both rho arms) compared on total GAE, algorithm seed and every phase add/double/scalar mult/GAE: 0 differences; gate session `gate-B21-r1` (k5-p-p0 alone): 144 / 144 identical before the new arms ran |
| P3 | `k5-psr-p0/k5-p-p0` <= 0.92 at w = 0 and <= 0.97 with upper end < 1 at w = 1 on every curve; `k4`: <= 0.95 at w = 0, upper < 1 | **held**: k5 0.767, 0.825, 0.876 at w = 0; at w = 1 0.887, 0.932, 0.950 (upper 0.916, 0.972, 0.975); k4 0.815, 0.830, 0.902, all uppers < 1 |
| P4 | best psr / best incumbent <= 0.93 at w = 0, upper < 1 at all w, order psr < incumbent at all w | **held**: 0.767, 0.811, 0.876 at w = 0; uppers at w = 1 0.916, 0.925, 0.975; order holds on every curve |
| P5 | best psr distance (a) at w = 0: B21 <= 4.1, B24 <= 4.8, B27 <= 5.2; rho ahead everywhere | **held**: 3.73, 4.50, 4.99; rho ahead at all 18 cells (min 2.63) |
| P6 | A/A and same-method duplicates exactly 1 | **held**: `rho-neg-aa/rho-neg`, `k5-p-p0-aa/k5-p-p0`, `k5-psr-p0-aa/k5-psr-p0` = 1.000 at every curve and weight |
| P7 | `ps/p` < 1 everywhere; `pr/p` < 1 at w = 0 | **held**: `ps/p` 0.910-0.982 (all intervals narrow, below 1); `pr/p` at w = 0 0.849-0.966. Not predicted and not holding: `pr/p` at k5, B27, w = 1 is 0.990 [0.965, 1.015] |

## 4. Deviations and disclosures

1. The mechanism is existing options, not new code (section "What this is"); the prior art measured it; the predictions are informed, not blind. A 2-target, 1-round smoke on B21-r1 (scratchpad) preceded the protocol and set no threshold.
2. Seeds: the measurement seeds are the parent's, so the incumbent arms reproduce the parent's records run for run (the identity gate); the incumbent is therefore not an independent re-measurement here. The psr arms have their own method ids and so their own algorithm seeds.
3. The strictest arm of each family is picked on the same pooled data it is measured on (winner's curse, about 1 % of arm noise); the `psr` family has the same 4-point N grid as the incumbent, so both are treated alike. B24's strictest incumbent at w = 0 is a near-tie (`k4-p-m1`, `k5-p-p0` 1.4 % behind).
4. Component means in `breakdown.json` / `results.json` are per-run means of GAE / sqrt r; the band means used for the ratios differ from them by up to about 1 % (parent, deviation 5).
5. Route: local L0 `--cpus none --allow-busy` on a shared host, not isolab-eks (no AWS here); counts are deterministic so contention cannot change them (A/A is exactly 1). No S3 upload of raw data, no `bench.record`, no leaderboard row: not an admitted benchmark.
6. `ecbench compare` intervals shown are the cluster bootstrap (`ci95_bootstrap`); the linearised-t intervals are in `results.json` (upper ends agree with the bootstrap within 0.009).
7. Raw sessions (263 MB) are gitignored under `sessions/`; `RAW.sha256` pins every record file, band and verify receipt.

## Reproduce

```
cd research/ic_binary_ksum_selection_20261201
python3 make_specs.py            # specs/B<n>-r<rep>.json (24 arms) and specs/gate-B21-r1.json; sha256 in SPECS.sha256
../ic_binary_ksum_ecbench_20261201/bin/ecbench run --allow-busy --lock ./.sel.lock --spec specs/gate-B21-r1.json --out sessions/gate-B21-r1 --cpus none   # identity gate
./run_all.sh                     # 9 sessions (about 6 min), verify --replay 150, band --weights 0,0.1,1
python3 breakdown.py             # step 1 (needs the parent's sessions/)
python3 analyze.py               # results.json, figure.svg (about 3 min: 63 `ecbench compare` calls)
```

Files: `PROTOCOL.md`, `make_specs.py`, `run_all.sh`, `breakdown.py`, `analyze.py`, `breakdown.json`, `results.json`, `figure.svg`, `*.sha256`, `registered-at.txt`.
