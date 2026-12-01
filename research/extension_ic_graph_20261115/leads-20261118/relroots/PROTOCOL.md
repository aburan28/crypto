# relroots: reuse the sieve's roots in relation collection (frozen protocol)

Lane `relroots`, 2026-12-01. This protocol is frozen by the commit that adds
`SOURCES.sha256`, before any measured data. Every result will be [pcc:unverified].

## 1. Lead and evidence before the freeze

`../e2e-l1c1/` found that relation collection is 69% of the end-to-end lower
bound with the L1+C1 descent [pcc:unverified].

A profile of target t0000 split the relations phase into the following parts.
It used a scratch copy of the pipeline with snapshot hooks around each step.
The profiled run reproduced the frozen `dexact.jsonl`, and the hooks did not
change any count. The parts sum to 100% of the recorded 1.993e12
[pcc:unverified].

| Step | Share |
|---|---|
| Line enumeration per B | 23.1% |
| Line sieve | 25.7% |
| Per-candidate processing | 49.7% |
| Of which: `line_poly` and `roots_by_table` | 20.7% |
| Of which: factor-base membership loop | 7.4% |
| Of which: quartic split | 12.9% |
| Of which: check | 7.7% |

The sieve already computes the roots of `F(x, s) = 0` for s at every factor-base abscissa x,
and it counts the hits per s. A hit means at least 5 base abscissae are roots
of `F(·, s)`. The candidate step then re-finds every F_p root of the degree-9
norm by table evaluation, about 9,250 additions per candidate, and tests every
base abscissa for membership.

## 2. The change (`build/patch_relroots.py`, active only with `RELROOTS=1`)

1. The sieve records each `(s, x)` bump. It also records every base `x` that is
   a root for every s: `a = Re = 0` and `A₀(x) = 0`. The sieve skips that case,
   so it must be recorded separately. Each record is charged one word.
2. For each hit s, the base indices of its bumps are gathered and sorted, and
   duplicates are removed. The always-roots are added. This is charged as words:
   two per bump scanned, three per kept bump, `k²` for the sort, and one per hit.
3. The candidate step processes exactly those base indices, in base order.
   - It skips `roots_by_table` and the membership loop.
   - The division by `(X − x)` and the ordinate and sign computation are
     unchanged. A non-root still fails its exact division check.

**Why the outputs should be identical.** The sieve visits every base abscissa.
So the set of base roots of `F(·, s)` equals the set of bumped abscissae plus
the always-roots, and the original loop visits those indices in the same order.
Without `RELROOTS=1` the patched binary behaves exactly like the frozen one. The
only extra work is an unused `Option` argument.

## 3. Design

- **Targets:** the 128 measured targets of l1c1-cost run 1, with the same
  public inputs and collect seeds. The inputs are checked against run 1's
  `RAW.sha256`. This change is identity-preserving, so the measured quantity is
  arm B's cost, which no run has produced yet. No fresh draw is needed.
- **Arm A:** run 1's frozen `l1c1_cost_frozen prepare`, hash-checked against
  `../l1c1-cost/runs/build.log`.
- **Arm B:** `relroots_prepare prepare` with `RELROOTS=1`, built by
  `build/build.sh`.
- **Order:** A then B at even positions, and B then A at odd positions. One
  process runs at a time on the local shared host.

## 4. Gates (any failure means STOP; no verdict)

- **IDENTITY (KILL-CORRECTNESS):** on every target, every output file of B
  except `pipeline.summary.json` is byte-identical to A's. B's summary must
  equal A's once `phases`, `rank_checks` and the wall field are removed.
- **PC1:** A's summary equals run 1's committed-hash summary for that target,
  except for the wall field.
- **PC0:** on the first 2 targets, the patched binary without `RELROOTS` gives
  outputs and phase costs identical to A's.

## 5. Endpoints and decision rule (`analyze.py`)

Ratios are ratios of sums over targets, with a paired cluster bootstrap 95%
interval (20,000 resamples, seed 20261201).

- **Primary: `R_relations`** = Σ relations(B) / Σ relations(A), in counted
  bitop/v1.
  - MATERIAL-REDUCTION if U < 0.8;
  - else REDUCES if U < 1.0;
  - else INCREASES if L > 1.0;
  - else INCONCLUSIVE.
- **Secondary:**
  - `R_front`, all phases except descent;
  - `E2E_with_l1c1_descent`: (front + run 1's counted `C_l1c1`), B over A;
  - `E2E_vs_original_baseline`: (front_B + `C_l1c1`) over (front_A + `C_base`);
  - `CPU_prepare_indicative`: user+sys time of prepare, B over A. This is
    indicative only, on a non-isolated host.
- **Prediction made before the data**, from t0000 alone (n = 1): `R_relations`
  of about 0.77, and the whole prepare at about 0.90 including the pipeline's
  own descent. The verdict comes from the rule, not from this prediction.

## 6. Commands

```
S1=<l1c1-cost run-1 scratch> S=<empty dir> bash run.sh
```

`run.sh` checks `SOURCES.sha256`, the frozen binary's hashes and the run-1
input hashes, then builds arm B, runs the arms, checks the gates and runs
`analyze.py`.
