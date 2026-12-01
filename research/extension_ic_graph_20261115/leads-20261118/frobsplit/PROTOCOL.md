# frobsplit: Frobenius-matrix arithmetic in relation collection (frozen protocol)

Lane `frobsplit`, 2026-12-01. This protocol is frozen by the commit that adds
`SOURCES.sha256`, before any measured data. Every result will be [pcc:unverified].

## 1. Lead and evidence before the freeze

The relroots run (`../relroots/runs/`) cut relation collection to 0.779 of the
frozen pipeline [pcc:unverified]. A finer profile of target t0000 in the
relroots configuration splits the remaining 1.543e12 relations cost as follows. It
used a scratch copy with snapshot hooks; the hooks do not change any count, and
the outputs matched the frozen `dexact.jsonl` [pcc:unverified].

| Step | Share |
|---|---|
| Line sieve | 34% |
| Per-candidate processing | 34% |
| Of which: quartic split | 17% |
| Of which: relation check | 10% |
| Line enumeration per B | 30% |
| Of which: factoring G = Im(B²h) | 25% |
| Of which: x^p mod G and the Frobenius columns | 18% |

Two steps spend most of their work on generic exponentiation modulo a small polynomial:

- **Quartic split** (`split_with_draws`). For the residual quartic T, it computes
  `x^(p²) mod T` as `(x^p)^p` by square-and-multiply. Each split attempt then
  computes `r^((p²−1)/2) mod T` the same way, an exponent of about 2^19.
- **Frobenius columns of G** (`FpRing::frobenius`, used by the distinct-degree
  factorisation). The columns `x^(ip) mod z` are built by `n` successive
  products with `x^p`.

## 2. The change (`build/patch_frobsplit.py`, active only with `FROBSPLIT=1`)

1. **Quartic split.** After `x^p mod T` (unchanged), build the Frobenius columns
   `C_i = x^(ip) mod T` for i < 4: C_0 = 1, C_1 = x^p, C_2 = C_1² mod T,
   C_3 = C_2·C_1 mod T. Then:
   - `x^(p²) = Σ_i (x^p)_i C_i`. This is one matrix-vector product, equal to `(x^p)^p mod T`.
   - For each draw r: `r^((p²−1)/2) = (r^p · r)^((p−1)/2) mod T`, with `r^p = Σ_i r_i C_i`.
     This holds because (p²−1)/2 = (p+1)(p−1)/2.
2. **Frobenius columns of G.** Even columns are computed by squaring
   (`C_2j = C_j² mod z`), odd ones by a product with `x^p` as before.

**Why the outputs should be identical.** Both sides compute the same element of
`F_p[x]/(T)` (or `/(z)`), and every result is returned in the same reduced,
trimmed form. So the split report (x^p, x^(p²), draws, gcds, factors), the
factor lists, the RNG streams and every downstream value are unchanged. Only
the counted operations change. Every operation runs through the existing
counted `mm` and `am`. Without `FROBSPLIT=1` the patched binary runs the old
code path exactly.

## 3. Design

- **Targets:** the 128 measured targets of l1c1-cost run 1, as in relroots,
  with the same public inputs and collect seeds. The inputs are checked against
  run 1's `RAW.sha256`. t0000 was the development target, as it was for relroots.
- **Arm A:** the relroots binary `relroots_prepare` with `RELROOTS=1`. Its hash
  is checked against `../relroots/runs/build.out`.
- **Arm B:** `frobsplit_prepare` with `RELROOTS=1 FROBSPLIT=1`. It is built by
  `build/build.sh`, which is relroots' build plus `patch_frobsplit.py`.
- **Order:** A then B at even positions, and B then A at odd positions. One
  process runs at a time on the local shared host.

## 4. Gates (any failure means STOP; no verdict)

- **IDENTITY (KILL-CORRECTNESS):** on every target, every output file of B
  except `pipeline.summary.json` is byte-identical to A's. B's summary equals
  A's once `phases`, `rank_checks` and the wall field are removed.
- **PC1:** two checks on arm A.
  - A's summary equals run 1's committed-hash summary once `phases`,
    `rank_checks` and every key ending in `wall_ns` are removed.
  - A's relations, front and descent costs equal the relroots run's committed
    arm B values in `../relroots/runs/results.tsv`.
- **PC0:** on the first 2 targets, the patched binary with `RELROOTS=1` and
  without `FROBSPLIT` gives outputs and phase costs identical to A's.

## 5. Endpoints and decision rule (`analyze.py`)

Ratios are ratios of sums over targets, with a paired cluster bootstrap 95%
interval (20,000 resamples, seed 20261202).

- **Primary: `R_relations`** = Σ relations(B) / Σ relations(A), in counted bitop/v1.
  - MATERIAL-REDUCTION if U < 0.8;
  - else REDUCES if U < 1.0;
  - else INCREASES if L > 1.0;
  - else INCONCLUSIVE.
- **Secondary:**
  - `R_front`: all phases except descent, B over A;
  - `E2E_with_l1c1_descent`: (front + run 1's counted `C_l1c1`), B over A;
  - `R_relations_vs_frozen_pipeline`: relations of B over the relroots run's arm A (the frozen pipeline);
  - `E2E_vs_original_baseline`: (front_B + `C_l1c1`) over (frozen front + `C_base`);
  - `CPU_prepare_indicative`: user+sys time, B over A. This is indicative only, on a non-isolated host.
- **Prediction made before the data**, from t0000 alone (n = 1): `R_relations`
  of about 0.91. The quartic split alone gives about 0.93 and the column build
  about 0.98. The verdict comes from the rule, not from this prediction.

## 6. Pre-freeze smoke test

Before the freeze, the runner was exercised on t0000 only, from a scratch copy
with the SOURCES check and the 128-target count disabled. It covered the build,
the gates and the extraction. Its data is discarded, and t0000 is remeasured in
the frozen run.

## 7. Commands

```
S1=<l1c1-cost run-1 scratch> SR=<relroots run scratch> S=<empty dir> bash run.sh
```

`run.sh` checks `SOURCES.sha256`, the arm A binary hash, the generator and the
run-1 input hashes. It then builds arm B, runs the arms, checks the gates and
runs `analyze.py`.
