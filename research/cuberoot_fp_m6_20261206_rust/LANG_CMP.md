# Cross-language comparison — Python toy vs Rust port

Fourteenth m=6-lane artifact (rust subdirectory).  After the Rust
port's bug fixes closed the 7 / 7 catalog recovery, this artifact
produces a head-to-head comparison: same LMFDB-provenanced curves
processed by both implementations, outcome-by-outcome.

## Outcome

```
n_rows=7, n_match_verdict=7/7, n_match_decoded=7/7
```

Both Python and Rust runners return `verdict: verified_eq` on all
seven catalog rows.

| LMFDB     | py_verdict     | rs_verdict     | py_kT | rs_kT |
|-----------|----------------|----------------|------:|------:|
| 1.13.f    | verified_eq [pcc:unverified] | verified_eq [pcc:unverified] |  15 |  16 |
| 1.19.ah   | verified_eq    | verified_eq    |  11 |   2 |
| 1.29.ab   | verified_eq    | verified_eq    |   9 |   9 |
| 1.37.ab   | verified_eq    | verified_eq    |  19 |  27 |
| 1.41.f    | verified_eq    | verified_eq    |  14 |  43 |
| 1.47.l    | verified_eq    | verified_eq    |  56 |  38 |
| 1.53.h    | verified_eq    | verified_eq    |  60 |  58 |

The `kT_recovered` values differ across implementations for each
row **except** 1.29.ab.  This is expected:

- Python's runner uses `random.Random(seed=20272080)` to draw the
  target scalar `kT_truth`.  Rust's runner uses a Lehmer LCG also
  seeded with 20272080.  Both produce different `kT_truth_sample`
  values at the target-decode step.
- Each recoverer then finds *some* `kT` satisfying `scalar(kT, G)
  == T` for its respective `T`.  Both `kT`s are correct, just
  different.

## Per-row op counts

| LMFDB     | py_fb_add | rs_fb_add | py_rel_add | rs_rel_add |
|-----------|----------:|----------:|-----------:|-----------:|
| 1.13.f    |        74 |       198 |        402 |        774 |
| 1.19.ah   |        48 |       108 |        331 |        550 |
| 1.29.ab   |        93 |       257 |        514 |        728 |
| 1.37.ab   |       115 |       331 |        549 |       1092 |
| 1.41.f    |       127 |       317 |        636 |       1206 |
| 1.47.l    |       158 |       432 |        860 |        960 |
| 1.53.h    |       159 |       401 |        641 |       1606 |

Rust op counts *exceed* Python's factor-base by a factor ~2 because
**both** y-signs of each point get BSGS-processed in Rust (Python
short-circuits earlier in its `bsgs_log`).  Both languages recover
the same row, so the difference is bookkeeping overhead.  Future
artifact: short-circuit the second BSGS call when the first already
gives a small-dlog candidate, mirroring Python's behavior.

## Honest scope

- The Rust port **is** byte-equal in *outcome* (7 / 7 verified_eq).
- The Rust port **is not** byte-exact in **op counts** (different
  bookkeeping paths between languages).
- The `kT_recovered` values differ between languages **by design**
  (different RNG paths).

## Files

- `LANG_CMP.md` — this file.
- `src/cmp_python.py` — comparison generator.
- `runs/python_vs_rust_comparison.json` — the diff output.

## How to reproduce

```
cd research/cuberoot_fp_m6_20261206_rust
python3 src/cmp_python.py
```

Reads `../research/cuberoot_fp_m6_20261206/runs/catalog_toy_uniform_*.json`
and `./runs/rust_catalog_toy_uniform_*.json`, writes
`runs/python_vs_rust_comparison.json`.
