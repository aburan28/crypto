# fdsq: advance A₁′ instead of ωA₁′² in the line sieve (frozen protocol)

Lane `fdsq`, 2026-12-02. This protocol is frozen by the commit that adds
`SOURCES.sha256`, before any measured data. Every result will be [pcc:unverified].

## 1. Lead and evidence before the freeze

The invtab run (`../invtab/runs/`) cut relation collection to 0.876 of the
frobsplit configuration [pcc:unverified]. In the t0000 development profile the
line sieve's F_p additions, which advance its forward-difference tables at
every `x ∈ F_p`, were about 30% of the sieve's counted bitops [pcc:unverified].

A development count on t0000 (76,000 of its 77,027 sieved lines, an
instrumented copy of the invtab build, discarded) gave per line [pcc:unverified]:

| Table | Polynomial | Degree (adds per `x`) | Lines |
|---|---|---:|---|
| `t2` | `P₂ = ωA₁′²` | 8 | all |
| `t3` | `P₃ = Re(B²h)` | 9 | the 52% without shared arrays |
| `t4` | `P₄ = N(B)` | 2 | the 52% without shared arrays |

`A₁′` itself has degree 4 on every line. So `t2` is about 58% of the sieve's
per-line additions, and half of it is avoidable.

The research-kb tool was not reachable from this container (`scripts/research-kb`
found no executable), so no knowledge-base receipt is recorded. This protocol
makes no novelty claim; tabulating a function of a square over a small prime
field is standard.

## 2. The change (`build/patch_fdsq.py`, active only with `FDSQ=1`)

1. **Advance `A₁′`, not `P₂`.** The sieve's first difference table is built
   from `A₁′` (degree `d`) instead of `P₂ = ωA₁′²` (degree `2d`). Its value at
   `x` is `u = A₁′(x)`, and `a = ωu²`. Each `x` step costs `d` additions
   instead of `2d`, all through the counted `am`.
2. **Inverse table indexed by `u`.** `1/(2a) = 1/(2ωu²)` is read from a table
   `T[u] = (2ωu²)^{-1}` (with `T[0] = 0`) instead of invtab's `t[a] = (2a)^{-1}`.
   - The table is built once per run (per thread, `p` and `ω`) by one batch
     inversion. It is charged at build: every product through the counted `mm`
     (`2(p − 1)` for the denominators, `3(p − 1)` for the batch), one counted
     inversion, and 2 words per stored entry.
   - Each read is charged 2 words (index and load), as in invtab.
   - `a = 0` exactly when `u = 0` (`ω ≠ 0`), so the rare linear case is taken
     on the same `x` and is unchanged.

**Why the outputs should be identical.** `T[u]` is the same field element as
`t[ωu²]`, so every `s`, every counter bump and every recorded root pair are
the same, in the same order. The release build compiles out the
discriminant `debug_assert`; it is patched to rebuild `a = ωu²` under
`FDSQ=1`, so debug builds still check it. Without `FDSQ=1` the patched binary
runs the invtab code exactly. Other users of `P₂` (relation extraction) are
unchanged.

**Scaling note.** The table has `p` entries, like invtab's, which it replaces.
The saving is `d` field additions per `x` per line, which does not depend on
the price of a product against a word read.

## 3. Design

- **Targets:** the 128 measured targets of l1c1-cost run 1, with the same
  public inputs and collect seeds, checked against run 1's `RAW.sha256`. t0000
  was the development target, as in the earlier rounds.
- **Arm A:** the invtab binary `invtab_prepare` with
  `RELROOTS=1 FROBSPLIT=1 INVTAB=1`. Its hash is checked against
  `../invtab/runs/build.out`.
- **Arm B:** `fdsq_prepare` with `RELROOTS=1 FROBSPLIT=1 INVTAB=1 FDSQ=1`. It
  is built by `build/build.sh`: invtab's build plus `patch_fdsq.py`.
- **Order:** A then B at even positions, and B then A at odd positions. One
  process runs at a time on the local shared host.

## 4. Gates (any failure means STOP; no verdict)

- **IDENTITY (KILL-CORRECTNESS):** on every target, every output file of B
  except `pipeline.summary.json` is byte-identical to A's. B's summary equals
  A's once `phases`, `rank_checks` and the wall field are removed.
- **PC1:** two checks on arm A.
  - A's summary equals run 1's committed-hash summary once `phases`,
    `rank_checks` and every key ending in `wall_ns` are removed.
  - A's relations, front and descent costs equal the invtab run's committed
    arm B values in `../invtab/runs/results.tsv`.
- **PC0:** on the first 2 targets, the patched binary with
  `RELROOTS=1 FROBSPLIT=1 INVTAB=1` and without `FDSQ` gives outputs and phase
  costs identical to A's.

## 5. Endpoints and decision rule (`analyze.py`)

Ratios are ratios of sums over targets, with a paired cluster bootstrap 95%
interval (20,000 resamples, seed 20261204).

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
  - `CPU_prepare_indicative`: user+sys time, B over A. Indicative only, on a non-isolated host.
- **Prediction made before the data**, from t0000 alone (n = 1): `R_relations`
  of about 0.962. The verdict comes from the rule, not from this prediction.

## 6. Pre-freeze smoke test

Before the freeze, the runner was exercised on t0000 only, from a scratch copy
with the SOURCES check disabled and the target count set to 1. It covered the
build, the gates and the extraction. Its data is discarded, and t0000 is
remeasured in the frozen run. All three gates passed on t0000. The analysis
step stopped at its 128-target assertion, as expected for a one-target smoke
test. Nothing in the lane changed after the smoke test except this section.

## 7. Commands

```
S1=<l1c1-cost run-1 scratch> SI=<invtab run scratch> S=<empty dir> bash run.sh
```

`run.sh` checks `SOURCES.sha256`, the arm A binary hash, the generator and the
run-1 input hashes. It then builds arm B, runs the arms, checks the gates and
runs `analyze.py`.
