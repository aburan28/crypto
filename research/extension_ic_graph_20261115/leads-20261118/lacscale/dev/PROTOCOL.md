# lacscale: Lanczos in the column-scaled basis (DRAFT protocol, not frozen)

Lane `lacscale`, drafted 2026-12-03 from the dev record in `README.md`. This
draft is not frozen: freezing means moving it to `lacscale/PROTOCOL.md` with
`build/`, `run.sh`, `analyze.py` and a `SOURCES.sha256`, committed before any
measured data. Every result will be [pcc:unverified].

## 1. Lead and evidence before the freeze

After lasmall (round 13) and rankskip (round 9), linear algebra is about 6% of
the end-to-end p1009 cost (mean 0.104e12 of 1.68e12 bitops) and grows as
l^0.369 on the ladder. In the lasmall Lanczos loop each iteration scales the
vector by the column weights twice (before A and after Aᵀ). Tracking u = C w
needs one scaling (s = C² t) per iteration, so products per iteration drop
from about R + 8n to R + 7n.

Dev evidence [pcc:unverified, discarded]: on p1009 t0000, p1511 t0000 and
p1511 t0022, outputs and rank-check results were identical and LA bitops fell
to 0.898–0.901 of the unpatched arm.

The research-kb tool was not consulted for this draft; before freezing, query
it and record receipts. No novelty claim: diagonal preconditioners folded
into the Krylov basis are standard.

## 2. The change (`build/patch_lacscale.py`, active only with `LACSCALE=1` and `LASMALL=1`)

See `README.md` ("The change", "Review of the counting"). Every scalar of the
Lanczos transcript, every refusal and the kernel are equal by exact algebra
mod l; the per-attempt setup (C b, C², C⁻¹ b by one batched inversion) is
charged in every attempt. Without `LACSCALE=1` the patched binary is the
rankskip binary.

## 3. Design

- **Targets:** the 96 ladder rows (p = 383, 661, 1009, 1511 × 24), same public
  inputs (checked against the ladder's committed `public_sha256`) and collect
  seeds (ladder nonce, role `ladder-collect`), in the ladder's row order.
- **Arm A:** the committed rankskip run (`../rankskip/runs/`): its raw list
  `RAW.sha256.part*` must hash to `RAW.sha256.sha256`, and every arm-A output
  used must check against it. Arm A is not re-run.
- **Arm B:** `lacscale_prepare` = the rankskip build plus
  `patch_lacscale.py`, flags `RELROOTS=1 FROBSPLIT=1 INVTAB=1 FDSQ=1 LASMALL=1
  DIVLEAD=1 QUADTAB=1 RANKSKIP=1 LACSCALE=1`, one process at a time, build at
  `-j 1`.
- p1511 t0000 and t0022 were development targets; they are kept (paired
  analysis, ladder rows).

## 4. Gates (any failure means STOP; no verdict)

- **PC0:** on the first two ladder rows, the lacscale binary without
  `LACSCALE` equals arm A in `dexact.jsonl`, `quotient.json` and the full
  summary apart from wall-clock fields.
- **IDENTITY:** on every row, B's `dexact.jsonl` and `quotient.json` are
  identical to A's; B's summary equals A's once `phases`, `rank_checks` and
  wall-clock fields are removed.
- **STEPS:** on every row, the checkpoint schedule (`b_count`, `rows`) is
  equal, and every rank-check `result` is equal to A's apart from `counts`
  and wall-clock fields (method, kernel, certificate, refusal, legacy
  products, every attempt's weights, iterations, refusal and every Lanczos
  step).
- **PHASES:** every phase other than `linear_algebra` has equal
  `diagnostic_priced_bitops`.
- Every B row exits 0.

## 5. Endpoints and decision rule (`analyze.py`, adapted from rankskip)

Paired by (p, index); stratified paired bootstrap within each size, same
draw for both arms, 20,000 resamples, a fresh registered seed.

- **Primary: `R_linear_algebra`** = Σ LA(B) / Σ LA(A) over all 96 rows.
  MATERIAL-REDUCTION if U < 0.8; else REDUCES if U < 1.0; else INCREASES if
  L > 1.0; else INCONCLUSIVE.
- **Secondary:** `R_linear_algebra` per size; `R_front` and `R_total` per size
  and pooled; `alpha_linear_algebra_B` with its `~norm` form against 1/3 and
  1/2, and `delta_alpha` = α_A − α_B; rank-check products ratio; per-size
  distance of B's total to the rho model priced at bits(p) as in ladder
  amendment 1 (registered and Karatsuba), reported as distance remaining,
  not a ranking (§5a); indicative CPU ratio (not a verdict).
- **Prediction made before the data:** `R_linear_algebra` about 0.90 (REDUCES,
  not MATERIAL) at every size; products ratio about 0.89; R_total about
  0.98–0.995; delta_alpha about 0 (a constant factor). The verdict comes from
  the rule, not from this prediction.

## 6. Pre-freeze checks (to do)

- Re-run the dev pair checks from a scratch copy of the frozen build (not the
  profiling dev tree).
- Smoke test of `run.sh` on four rows (first two ladder rows, p1511 t0018 and
  t0022) with the SOURCES check off; analysis exercised on synthetic arm-B
  rows.

## 7. Commands

```
S1=<l1c1-cost run-1 scratch> SR=<rankskip run scratch> S=<empty dir> bash run.sh
```

Local only, build at `-j 1`, under the shared heavy-process lock; no paid
compute and no network use. Expected wall time about 96 × 50 s ≈ 1.5 h
[pcc:unverified].
