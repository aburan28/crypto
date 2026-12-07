# fqkara: Karatsuba products in F_{p²} and F_{p⁶} (frozen protocol)

Lane `fqkara`, 2026-12-03. The commit that adds `SOURCES.sha256` freezes this
protocol, before any measured data. Every result will be [pcc:unverified].

## 1. Lead and evidence before the freeze

`Fq::mul` (F_{p²} = F_p[s]/(s² − ω)) uses the schoolbook formula: five F_p
products (four, plus the scaling by ω) and two additions, 6,410 bitops in
bitop/v1. A square is computed as a general product. `Fq3::mul`
(F_{p⁶} = F_{p²}[θ]/(θ³ − s)) uses nine F_{p²} products.

The registered rho reference is priced with the same schoolbook tower. The
lane already reports a second rho reference priced with a Karatsuba tower
(213,699 bitops per step against 338,229). Pricing the index calculus with
the same tower makes that comparison like for like.

A development profile of t0000 in the quadtab configuration (an instrumented
copy, discarded) split relations (1040.69e9 bitops, equal to the quadtab
run's arm B) as follows [pcc:unverified]:

| Stage | Bitops |
|---|---:|
| candidate checks | 388.5e9 |
| → `check_equation` | 151.8e9 |
| → quartic split | 136.5e9 |
| → root loop (root divisions 13.9e9) | 66.6e9 |
| line sieve | 307.5e9 |
| line enumeration | 292.5e9 |

Most of the F_{p²} arithmetic is in `check_equation`, the root loop and line
enumeration.

The research-kb tool was not reachable from this container, so no
knowledge-base receipt is recorded. This protocol makes no novelty claim:
Karatsuba multiplication in quadratic and cubic extensions is textbook.

## 2. The change (`build/patch_fqkara.py`, active only with `FQKARA=1`)

- `Fq::mul`: `a0·b1 + a1·b0 = (a0 + a1)(b0 + b1) − a0·b0 − a1·b1`. That is
  four F_p products (including ω) and five additions or subtractions.
- `Fq::sq`: `(a0 + a1 s)² = a0² + ω·a1² + 2·a0·a1·s`. That is four products
  and two additions.
- `Fq3::mul`: three-term Karatsuba over F_{p²}, six F_{p²} products instead
  of nine, plus the two scalings by s.

Each returns the same field element as before, so every output is unchanged.
Only the F_p calls (`mm`, `am`, `sm`) that the bitop tally counts change. The
legacy model counter (`Fq::count`) is left as it was, so the report fields
that read it (`transfer_muls`, `weil_muls`, `lin_muls`) do not change.
Without `FQKARA=1` the patched binary runs the quadtab code exactly.

## 3. Design

- **Targets:** the 128 measured targets of l1c1-cost run 1, with the same
  public inputs and collect seeds, checked against run 1's `RAW.sha256`.
  t0000 and t0001 were development targets.
- **Arm A:** the quadtab run's `quadtab_prepare` with
  `RELROOTS=1 FROBSPLIT=1 INVTAB=1 FDSQ=1 LASMALL=1 DIVLEAD=1 QUADTAB=1`. Its
  hash is checked against `../quadtab/runs/build.out`.
- **Arm B:** `fqkara_prepare` with the same flags plus `FQKARA=1`. It is built
  by `build/build.sh`: quadtab's build plus `patch_fqkara.py`.
- **Order:** A then B at even positions, B then A at odd positions. One
  process at a time.

## 4. Gates (any failure means STOP; no verdict)

- **IDENTITY:** on every target, every output file of B except
  `pipeline.summary.json` is byte-identical to A's. B's summary equals A's
  once `phases`, `rank_checks` and the wall field are removed.
- **RANK:** on every target, B's `rank_checks` equal A's in full once every
  key ending in `wall_ns` is removed.
- **PC1:** A's summary equals run 1's summary (costs and timings removed), and
  A's relations, front and descent equal the quadtab run's committed arm B
  values.
- **PC0:** on the first 2 targets, the patched binary without `FQKARA` gives
  outputs and phase costs identical to A's.

## 5. Endpoints and decision rule (`analyze.py`)

Ratios are ratios of sums over targets, with a paired cluster bootstrap 95%
interval (20,000 resamples, seed 20261209).

- **Primary: `R_relations`** = Σ relations(B) / Σ relations(A).
  MATERIAL-REDUCTION if U < 0.8; else REDUCES if U < 1.0; else INCREASES if
  L > 1.0; else INCONCLUSIVE.
- **Secondary:**
  - `R_front`;
  - `R_descent_prepare` (the base descent the prepare driver emits);
  - `R_prepare_total`;
  - `R_linear_algebra` (expected exactly 1);
  - `E2E_with_l1c1_descent`: run 1's counted `C_l1c1` for both arms, so
    any saving inside the L1+C1 descent is not credited;
  - `R_relations_vs_frozen_pipeline`, `E2E_vs_original_baseline`;
  - `CPU_prepare_indicative`.
- **Prediction made before the data** (t0000, t0001; dev p1511 target):
  - `R_relations` about 0.979 (0.9799, 0.9782; 0.979 at p1511);
  - `R_front` about 0.981;
  - `R_descent_prepare` about 0.999.

  The verdict comes from the rule, not from this prediction.

## 6. Pre-freeze checks

On t0000, t0001 and one dev target at p = 1511, the dev build (the patch
applied to an instrumented copy) gave byte-identical outputs and equal
summaries outside the cost fields. The rank checks were equal in full outside
the wall fields [pcc:unverified].

The runner was smoke-tested on t0000 from a scratch copy, with the SOURCES
check off and one target. IDENTITY, RANK, PC1 and PC0 passed, and it stopped
at its 128-target count check, as expected. All of this data is discarded,
and t0000 and t0001 are remeasured in the frozen run.

## 7. Commands

```
S1=<l1c1-cost run-1 scratch> SQ=<quadtab run scratch> S=<empty dir> bash run.sh
```
