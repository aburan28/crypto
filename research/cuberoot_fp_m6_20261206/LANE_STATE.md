# Lane state — m=6 prime-field index calculus (cube-root ECDLP)

Seventh m=6-lane artifact (passive).  After six artifacts in main, this
file consolidates the lane's state into a single record: what each
artifact shows, what stays open, what the next lane step should be.

## Artifact stack in main

| PR | commit(s) | artifact | key result |
|---|---|---|---|
| #7061 | `6ec6057e73` | toy end-to-end solver | toy recovers `kT` end-to-end on E/F_29 (Honest negative first decode) |
| #7063 | `bf5092e5f4` | LMFDB catalog (av_fq) + anchored LA | 73 ordinary cyclic genus-1 classes; pinned `x[0] = log G = 1` |
| #7067 | `e5956d4834` | factor-base scaling note | Toy `B = 10` failures from QR-density noise; campaign Chernoff exp(-B/16) |
| #7070 | `e171125cdb` / `2615276a23` | uniform-B catalog + 2 toy bug fixes | 7 / 7 catalog rows recover `kT` end-to-end |
| #7074 | `1f8f52543a` | campaign cost envelope | `B² ≈ 9·p^{1/3}` envelope; oracle speedup target `2^85` over brute force |
| #7077 | `a27b872e21` / `6d0a254a4b` | per-curve cost dashboard | every LMFDB-provenanced row on the same columns |

## Rust port stack (12th–17th artifacts, in `research/cuberoot_fp_m6_20261206_rust/`)

| PR | commit(s) | artifact | key result |
|---|---|---|---|
| #7087 | `96a727890b` | Rust port v0 (partial, 4 / 7) | cargo build clean, runner stalls on `1.41.f` |
| #7088 | `cc93acb1d4` | Rust port v3 (finalized 7 / 7) | 3 bug fixes: BSGS ceiling, qr_sqrt TS shift clamp, build_factor_base mirroring Python |
| #7089 | `6709d8f900` | Rust-vs-Python comparison (LANG_CMP) | n_match_verdict 7 / 7, n_match_decoded 7 / 7, op counts ~2× Python's |
| #7091 | `76a007dcd1` | Rust port v5 (short-circuit 2nd sign) | Most FB rows in 0.7-0.9× Python's factor-base adds |
| #7092 | `4b96409c53` | Lane runbook v16 (dual-language, 8 steps) | runbook.py extended for Rust runner + cross-language comparison |
| #7095 | `6cf3671b3f` | Rust port v17 (5 ECC tests + v6 honest negative) | 11 unit tests + 1 doc-test pass; v6 single-BSGS revert logged |

## Standings (toy end-to-end)

- **7 / 7 verified_eq** [pcc:unverified] (catalog runner with uniform `B ≤ p`).
- Aggregated op totals at toy scale: factor-base 521 add / 1 742 mul;
  relations 1 948 add / 3 089 mul; LA 0 (over `F_r` via `pow`); target-decode 302 mul.
- Toy end-to-end cost at `p ≤ 53` is dominated by relation collection (~ 3 k mul).

## Standings (campaign scale at p = 2^128)

- `B = 3·p^{1/6} = 7 926 738` (mean |V| ≈ 4M).
- Cube-root envelope: `B² = 9·p^{1/3} ≈ 6.3·10^13 ≈ 2^45`.
- Brute-force 6-SUM cost: `r ≈ 2^128`. **Oracle speedup factor target** [pcc:unverified]: `p^{2/3} ≈ 2^85`.
- Factor-base BSGS exceeds the cube-root envelope at campaign scale
  (`|V|·√r ≈ 2^86 vs 2^43`).  Remedies (batched BSGS, ORAM) deferred.
- LA fits envelope (`|V|²·log r ≈ 2^45`).

## Open target

**Decomposition oracle at `B² ≈ p^{1/3}` cost**.

Currently: random 6-tuple search across V (`rng.choices(range(|V|), k=6)`)
with budget per residual `~ 1 / (|V|/r) = r/|V|` trials.  At toy `r ≤
61, |V| ≈ 8`, this is `~ 8` trials per residual and the toy recovers
within the budget.

At campaign scale (`r ≈ 2^128, |V| ≈ 4M`), the random sampler is `r/|V|
≈ 2^106` trials per residual — **way over the cube-root budget `B² ≈
2^45`**.  Replacement is the lane's open research target.

## Honest negatives (recorded in artifacts)

- 1st artifact (#7061): target decode returned `None` for the toy on
  `y² = x³ + x + 11` over `F_29` — the random 6-tuple search hit an
  empty set.
- 3rd artifact (#7067): toy `B = 10` inflation killed four of seven
  catalog rows at `|V| < 6` — small-q QR-density noise, not a
  structural failure.
- Original toy bugs (resolved in #7070):
  - `build_factor_base(B=128)` on `p = 19` produced duplicate affine
    points (rank-degenerate LA).  Fix: cap `B ≤ p`.
  - `try_target` used `rng.sample(range(6), 6)` which returned the
    single tuple `[0..5]` every iteration.  Fix: `rng.choices(range,
    k=6)` with replacement.

## Branch / commit history

The `opencode/cuberoot-fp-20261206` branch is the canonical artifact-
assembly branch.  All six artifacts landed under it.  `git log` walks
the linear commit history of the lane.

## What stays open after these six artifacts

1. Decomposition oracle at `B² ≈ p^{1/3}` (lane open target).
2. Factor-base BSGS exceeds campaign envelope (remedies deferred).
3. Campaign-scale `p = 2^128` toy run is **not** done — toy scale is
   `p ≤ 53` and is a proof-of-concept, not a scale simulation.

These are **campaign-lane** open items, separate from the per-artifact
honest negatives recorded in the artifacts themselves.

## Files in research/cuberoot_fp_m6_20261206/

- `README.md` — scope, plan, kill criteria, honest open-oracle note.
- `LMFDB_NOTES.md` — provenance + query used; toy verification table.
- `TOY_SCALING.md` — per-row sweep + Chernoff campaign analysis.
- `UNIFORM_RUN.md` — uniform-B catalog runner report (toy bug fixes).
- `COST_ENVELOPE.md` — toy → campaign cost projection.
- `DASHBOARD.md` — per-curve dashboard description.

## Files in research/cuberoot_fp_m6_20261206/runs/

- `toy_p29.json` — first toy run, single curve, honest negative.
- `lmfdb_toy_catalog.json` — 73 ordinary cyclic species over `F_q`.
- `lmfdb_verified_toy_curves.json` — 7 toy-provenanced curves.
- `catalog_toy_p{13,19,29,37,41,47,53}_*.json` — small-B catalog.
- `catalog_toy_aggregate.json` — small-B aggregate.
- `catalog_toy_uniform_p{13,19,29,37,41,47,53}_*.json` — uniform-B per-curve.
- `catalog_toy_uniform_aggregate.json` — uniform-B aggregate.
- `toy_factor_base_scaling.json` — per-row B↔|V| sweep + Chernoff.
- `cost_envelope.json` — campaign projection at `p = 2^128`.
- `per_curve_cost_dashboard.json` — aggregator dashboard.

## Files in research/cuberoot_fp_m6_20261206/src/

- `curve.py`, `solver.py` — toy EC arithmetic + index-calculus.
- `verify_catalog.py` — toy-verification of LMFDB av_fq rows.
- `run_scaling.py` — B↔|V| sweep generator.
- `run_toy_catalog.py`, `run_toy_catalog_uniform.py` — runners.
- `run_cost_envelope.py` — campaign projector.
- `run_per_curve_dashboard.py` — dashboard aggregator.
- `run_toy.py` — first toy (single curve at p=29).

## Conductor summary

T-13967 covers the lane [pcc:unverified].  No additional claim files needed
unless the open decomposition engine outcome generates new tasks.

## Lane summary in one sentence

Toy m=6 prime-field index calculus is **correct end-to-end on
LMFDB-provenanced curves at toy scale**, with a campaign-cost
envelope that names the open engine as the missing `2^85` factor.
A **Rust port** matches Python's 7 / 7 verified_eq outcomes under
`build_factor_base` v5, with a documented v6 attempt (single BSGS
via `dlog(-P) = r - dlog(P)`) that regressed `1.47.l` and was
reverted.
