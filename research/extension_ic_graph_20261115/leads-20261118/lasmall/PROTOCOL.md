# lasmall: the Lanczos rank check without folded column weights (frozen protocol)

Lane `lasmall`, 2026-12-02. This protocol is frozen by the commit that adds
`SOURCES.sha256`, before any measured data. Every result will be [pcc:unverified].

## 1. Lead and evidence before the freeze

After fdsq (`../fdsq/runs/`), linear algebra is about 20% of the post hoc
end-to-end counted cost [pcc:unverified]. On t0000 (fdsq configuration), the
linear-algebra phase costs 441.59e9 counted bitops, and the one rank check
(`randomized_lanczos` in `jv_sparse_kernel.rs`, at budget end) carries
441.59e9 of it [pcc:unverified]:

| Primitive (mod ℓ, 58 bits) | Count |
|---|---:|
| products | 10,633,320 |
| additions | 10,360,722 |
| inversions | 506 |
| word operations | 41,259,396 |

The matrix has 516 rows, 506 unknown columns and 8,433 nonzeros. Each of the
506 Lanczos iterations costs about 21,000 products. About 17,000 of them are
the normal operator `B = C Aᵀ D A C`, because the random column weights `C`
are folded into the matrix entries, so every nonzero costs a full product on
each side.

A development histogram (instrumented copy, discarded) found the entries are
small integers [pcc:unverified]:

| Target | ±1 | ±2 | ±3 | larger |
|---|---:|---:|---:|---:|
| t0000 | 8,358 | 73 | 2 | 0 |
| t0001 | 8,079 | 44 | 0 | 0 |

The research-kb tool was not reachable from this container (`scripts/research-kb`
found no executable), so no knowledge-base receipt is recorded. This protocol
makes no novelty claim. Keeping diagonal preconditioners apart from a sparse
small-integer matrix, and the three-term Lanczos identity, are standard.

## 2. The change (`build/patch_lasmall.py`, active only with `LASMALL=1`)

1. **Column weights on the vector.** The operator is applied as
   `C (Aᵀ (D (A (C v))))`. `C` scales the vector, costing `n` products on each
   side. A matrix entry `k` with `|k| ≤ 3` acts by `|k|` modular additions or
   subtractions, all charged through the counted adds. A larger entry would
   still cost one product and one addition; none occurred in development.
   - The per-nonzero setup products (`a·c_j`) are no longer made.
   - Each entry's class costs 2 words at setup.
   - Per nonzero, the same 4 words are charged as before, plus 4 words per
     column for each scaling pass.
2. **The β numerator.** In Lanczos on a symmetric `B` the identity
   `(B wᵢ)·(B wᵢ₋₁) = wᵢ·B wᵢ` holds, because `wᵢ` is B-orthogonal to `wᵢ₋₁`
   and `wᵢ₋₂`. The right side is the diagonal `d` already computed, so that dot
   product (`n` products and `n` additions per iteration) is not recomputed.

**Why the outputs should be identical.** Both changes are exact over F_ℓ, so
every field value is the same: each operator image, every `d`, `α`, `β`,
projection, `x` and the kernel. The Lanczos record (steps and weights) is
therefore equal too. A new gate checks this, beyond the byte-identity of the
output files. Without `LASMALL=1` the patched binary runs the fdsq code
exactly.

**Native cost.** The rank check's native wall time on t0000 is about 60 ms
of a roughly 30 s prepare. So the CPU ratio cannot show this change, and it
is reported only as a check that nothing else slowed down. The counted
saving replaces 58-bit modular products by modular additions. That is a real
operation reduction, not a price-ratio artefact, but at this size it is small
in native time.

## 3. Design

- **Targets:** the 128 measured targets of l1c1-cost run 1, with the same
  public inputs and collect seeds, checked against run 1's `RAW.sha256`. t0000
  and t0001 were development targets.
- **Arm A:** the fdsq binary `fdsq_prepare` with
  `RELROOTS=1 FROBSPLIT=1 INVTAB=1 FDSQ=1`. Its hash is checked against
  `../fdsq/runs/build.out`.
- **Arm B:** `lasmall_prepare` with
  `RELROOTS=1 FROBSPLIT=1 INVTAB=1 FDSQ=1 LASMALL=1`. It is built by
  `build/build.sh`: fdsq's build plus `patch_lasmall.py`.
- **Order:** A then B at even positions, and B then A at odd positions. One
  process runs at a time on the local shared host.

## 4. Gates (any failure means STOP; no verdict)

- **IDENTITY (KILL-CORRECTNESS):** on every target, every output file of B
  except `pipeline.summary.json` is byte-identical to A's. B's summary equals
  A's once `phases`, `rank_checks` and the wall field are removed.
- **STEPS (KILL-STEPS):** on every target, every rank-check result equals A's
  once its `counts` and `legacy_products` are removed. That covers the kernel,
  the certificate, and each attempt's iterations, refusal, steps and weights.
  The relations phase cost is also equal.
- **PC1:** two checks on arm A.
  - A's summary equals run 1's committed-hash summary once `phases`,
    `rank_checks` and every key ending in `wall_ns` are removed.
  - A's relations, front and descent costs equal the fdsq run's committed
    arm B values in `../fdsq/runs/results.tsv`.
- **PC0:** on the first 2 targets, the patched binary without `LASMALL` gives
  outputs and phase costs identical to A's.

## 5. Endpoints and decision rule (`analyze.py`)

Ratios are ratios of sums over targets, with a paired cluster bootstrap 95%
interval (20,000 resamples, seed 20261205).

- **Primary: `R_linear_algebra`** = Σ linear_algebra(B) / Σ linear_algebra(A),
  in counted bitop/v1.
  - MATERIAL-REDUCTION if U < 0.8;
  - else REDUCES if U < 1.0;
  - else INCREASES if L > 1.0;
  - else INCONCLUSIVE.
- **Secondary:**
  - `R_relations`: expected exactly 1;
  - `R_front`: all phases except descent, B over A;
  - `E2E_with_l1c1_descent`: (front + run 1's counted `C_l1c1`), B over A;
  - `R_relations_vs_frozen_pipeline`: relations of B over the relroots run's arm A;
  - `E2E_vs_original_baseline`: (front_B + `C_l1c1`) over (frozen front + `C_base`);
  - `CPU_prepare_indicative`: user+sys time, B over A. Indicative only.
- **Prediction made before the data**, from t0000 and t0001 (n = 2):
  `R_linear_algebra` of about 0.24 and `R_front` of about 0.78. The verdict
  comes from the rule, not from this prediction.

## 6. Pre-freeze checks

- **Development runs.** t0000 and t0001 were run with the dev build. Their
  outputs and Lanczos steps were equal, with `R_linear_algebra` 0.237 and
  0.250.
- **Smoke test.** The runner was exercised on t0000 only, from a scratch copy
  with the SOURCES check disabled and the target count set to 1. IDENTITY,
  STEPS, PC1 and PC0 passed. The analysis step stopped at its 128-target
  assertion, as expected.
- **Analyzer check.** `analyze.py` was run on synthetic input: the fdsq
  results with constant linear-algebra columns appended. This only checks
  that it runs.

All of this data is discarded, and t0000 and t0001 are remeasured in the
frozen run. Nothing in the lane changed after the smoke test except this
section.

## 7. Commands

```
S1=<l1c1-cost run-1 scratch> SF=<fdsq run scratch> S=<empty dir> bash run.sh
```
