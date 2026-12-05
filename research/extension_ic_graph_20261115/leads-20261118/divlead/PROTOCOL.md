# divlead: polynomial division without the cancelled leading product (frozen protocol)

Lane `divlead`, 2026-12-02. This protocol is frozen by the commit that adds
`SOURCES.sha256`, before any measured data. Every result will be [pcc:unverified].

## 1. Lead and evidence before the freeze

After lasmall (`../lasmall/runs/`), relation collection is about 67% of the
post hoc end-to-end counted cost [pcc:unverified]. A development profile of
t0000 in the lasmall configuration (an instrumented copy, discarded) split
its 1182.88e9 relations bitops by stage [pcc:unverified]:

| Stage | Bitops |
|---|---:|
| candidate checks (287,467 candidates: root divisions, quartic screen and split, `check_equation`) | 419.5e9 |
| line enumeration per B (`lines_for_b_hint`, 153,600 Bs; its Frobenius step alone 239.6e9) | 403.7e9 |
| line sieve | 307.5e9 |
| B scramble and incidence hints | 29.5e9 |
| shared arrays | 22.2e9 |

No single stage is a clean target on its own, but one routine runs through
all of them. Counting `FpRing` calls in the same profile, `FpRing::divrem`
made 47,013,549 reduction steps that cost 220.3e6 F_p products of the 713.6e6
in relations [pcc:unverified]. Each step computes `coef = lc(r)·lc(b)⁻¹` and
subtracts `coef·b` from `r`, including the product `coef·lc(b)` for the top
coefficient, whose result `lc(r) − coef·lc(b)` is zero by construction.

The research-kb tool was not reachable from this container (`scripts/research-kb`
found no executable), so no knowledge-base receipt is recorded. This protocol
makes no novelty claim: skipping the cancelled leading term in polynomial
long division is standard.

## 2. The change (`build/patch_divlead.py`, active only with `DIVLEAD=1`)

In `FpRing::divrem` (`src/cryptanalysis/jv_sieve.rs`), each reduction step
computes only the `deg(b)` lower products and subtractions and writes the zero
top coefficient directly. The step's `FpRing` product count is charged
`deg(b)` instead of `deg(b) + 1`. The flag is read once per process.

**Why the outputs should be identical.** `lc(b)·lc(b)⁻¹ = 1` in F_p, so the
top coefficient is zero either way, and every quotient and remainder is the
same value. Everything downstream (lines, sieve hits, candidates,
certificates, the graph, rank checks and descent) is therefore unchanged.
Without `DIVLEAD=1` the patched binary runs the lasmall code exactly.

**What it saves.** One counted product and one subtraction per division step,
in every phase that uses `FpRing::divrem`. The relations phase is where it
matters; descent and linear algebra do not use this routine in the
development profile (their costs were unchanged on t0000 and t0001).

## 3. Design

- **Targets:** the 128 measured targets of l1c1-cost run 1, with the same
  public inputs and collect seeds, checked against run 1's `RAW.sha256`. t0000
  and t0001 were development targets.
- **Arm A:** the lasmall binary `lasmall_prepare` with
  `RELROOTS=1 FROBSPLIT=1 INVTAB=1 FDSQ=1 LASMALL=1`. Its hash is checked
  against `../lasmall/runs/build.out`.
- **Arm B:** `divlead_prepare` with
  `RELROOTS=1 FROBSPLIT=1 INVTAB=1 FDSQ=1 LASMALL=1 DIVLEAD=1`. It is built by
  `build/build.sh`: lasmall's build plus `patch_divlead.py`.
- **Order:** A then B at even positions, and B then A at odd positions. One
  process runs at a time on the local shared host.

## 4. Gates (any failure means STOP; no verdict)

- **IDENTITY (KILL-CORRECTNESS):** on every target, every output file of B
  except `pipeline.summary.json` is byte-identical to A's. B's summary equals
  A's once `phases`, `rank_checks` and the wall field are removed.
- **RANK (KILL-RANK):** on every target, B's `rank_checks` equal A's in full
  once every key ending in `wall_ns` is removed (operation counts included).
- **PC1:** two checks on arm A.
  - A's summary equals run 1's committed-hash summary once `phases`,
    `rank_checks` and every key ending in `wall_ns` are removed.
  - A's relations, front and descent costs equal the lasmall run's committed
    arm B values in `../lasmall/runs/results.tsv`.
- **PC0:** on the first 2 targets, the patched binary without `DIVLEAD` gives
  outputs and phase costs identical to A's.

## 5. Endpoints and decision rule (`analyze.py`)

Ratios are ratios of sums over targets, with a paired cluster bootstrap 95%
interval (20,000 resamples, seed 20261206).

- **Primary: `R_relations`** = Σ relations(B) / Σ relations(A), in counted
  bitop/v1.
  - MATERIAL-REDUCTION if U < 0.8;
  - else REDUCES if U < 1.0;
  - else INCREASES if L > 1.0;
  - else INCONCLUSIVE.
- **Secondary:**
  - `R_linear_algebra`: expected exactly 1;
  - `R_front`: all phases except descent, B over A;
  - `E2E_with_l1c1_descent`: (front + run 1's counted `C_l1c1`), B over A;
  - `R_relations_vs_frozen_pipeline`: relations of B over the relroots run's arm A;
  - `E2E_vs_original_baseline`: (front_B + `C_l1c1`) over (frozen front + `C_base`);
  - `CPU_prepare_indicative`: user+sys time, B over A. Indicative only.
- **Prediction made before the data**, from t0000 and t0001 (n = 2):
  `R_relations` of about 0.946 and `R_front` of about 0.950. The verdict
  comes from the rule, not from this prediction.

## 6. Pre-freeze checks

- **Development runs.** t0000 and t0001 were run with the dev build. Their
  outputs, summaries outside the cost fields and rank checks outside the wall
  fields were equal to the lasmall run's arm B, with `R_relations` 0.9459 and
  0.9454 [pcc:unverified].
- **Smoke test.** The runner was exercised on t0000 only, from a scratch copy
  with the SOURCES check disabled and the target count set to 1. IDENTITY,
  RANK, PC1 and PC0 passed. The analysis step stopped at its 128-target
  assertion, as expected.

All of this data is discarded, and t0000 and t0001 are remeasured in the
frozen run. Nothing in the lane changed after the smoke test except this
section.

## 7. Commands

```
S1=<l1c1-cost run-1 scratch> SL=<lasmall run scratch> S=<empty dir> bash run.sh
```
