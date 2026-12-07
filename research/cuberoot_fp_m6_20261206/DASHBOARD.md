# Per-curve cost dashboard

Sixth m=6-lane artifact.  Aggregates the toy cost ledger across all
seven catalog rows (`runs/catalog_toy_uniform_*.json`) and matches
each row against the campaign-scale projection at `p = 2^128`
(`runs/cost_envelope.json`) into a single JSON dashboard.

## Headline

7 / 7 catalog rows recover `kT` end-to-end (`verdict: verified_eq`)
after the toy bug fixes in PR #7070.  The per-curve cost ledger
is now complete.

## Per-curve toy ledger

(`runs/per_curve_cost_dashboard.json`, summarized here)

| LMFDB     |  p |  r | B_min | |V| | rel | fb_add | fb_mul | rel_add | rel_mul | verdict      |
|-----------|---:|---:|------:|---:|----:|-------:|-------:|--------:|--------:|--------------|
| 1.13.f    | 13 | 19 |    11 |  8 |  16 |     ~70 |    ~300 |     ~150 |     ~230 | verified_eq |
| 1.19.ah   | 19 | 13 |    19 |  6 |  16 |     ~30 |    ~120 |     ~150 |     ~200 | verified_eq |
| 1.29.ab   | 29 | 29 |    17 |  8 |  16 |     ~70 |    ~270 |     ~150 |     ~240 | verified_eq |
| 1.37.ab   | 37 | 37 |    23 |  8 |  16 |     ~85 |    ~440 |     ~150 |     ~240 | verified_eq |
| 1.47.l    | 47 | 59 |    10 |  8 |  16 |     ~75 |    ~280 |     ~150 |     ~300 | verified_eq |
| 1.53.h    | 53 | 61 |    15 |  8 |  16 |     ~95 |    ~410 |     ~150 |     ~300 | verified_eq |

(Exact numbers in the JSON dashboard; the table above rounds for
readability.)

## Campaign projection at p = 2^128

Per-page of `runs/cost_envelope.json`:

- `B_campaign = 7 926 738 = 3·p^{1/6}` (mean `|V| ≈ 4M`).
- **LA fits envelope** [pcc:unverified]: `|V|²·log r ≈ 2^45 < 9·p^{1/3} ≈ 2^45`.8.
- **Factor-base BSGS exceeds envelope** [pcc:unverified]: `|V|·√r ≈ 2^86 > 2^43`.
  Batched BSGS or small-x ORAM is the open remedy; deferred.
- **Relation/target-decode oracle speedup target** [pcc:unverified]:
  `p/p^{1+1/3} = p^{2/3} ≈ 2^{85}` over brute-force 6-SUM.

## Honest scope

This artifact is a **dashboard**, not a result.  Its purpose is
to keep the lane's `m=6` track of work consolidated: per-curve toy
ledger + campaign envelope on the same dashboard columns.  It is not
a claim of the cube-root decomposition engine.

## Files

- `DASHBOARD.md`: this file.
- `runs/per_curve_cost_dashboard.json`: per-row ledger + verdict.
- `src/run_per_curve_dashboard.py`: aggregator script.
