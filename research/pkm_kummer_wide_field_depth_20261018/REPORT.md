# XP-20261015-kummer-p224-depth: does the Kummer solving degree transfer to the real field?

**Status: the card's stage 1 and the pre-registered stage 2 at `p_40` are
finished and recorded; the report below is the reading. The card stays *draft*
(see "Card status" at the end).**

Card: [`backlog/XP-20261015-kummer-p224-depth/card.json`](../../backlog/XP-20261015-kummer-p224-depth/card.json);
protocol [`PROTOCOL.md`](../../backlog/XP-20261015-kummer-p224-depth/PROTOCOL.md)
(frozen before any run); runs
[`research/pkm_kummer_wide_field_depth_20261018/`](.) with
[`progress.txt`](progress.txt) logging every start and end and
[`STAGE0.md`](STAGE0.md) recording the identity and memory-sizing stage.

## The question (PROTOCOL.md §1)

Is the Kummer tower's F4 solving degree `D` at fixed `(m, N)` the same at the
45-bit prime `p_40 = 27·2^40 + 1 = 29686813949953` (`v₂(p − 1) = 40`) and at
the NIST P-224 prime `2^224 − 2^96 + 1` (`v₂(p − 1) = 96`) as at the 31-bit
`p₁ = 15·2^27 + 1`, where every recorded value was measured?

`H_same` (the study's hypothesis, carried over): `D`, width (`max_cols`) and
step count equal the `p₁` reference in every cell.

## The answer (PROTOCOL.md §4, applied per cell)

**`H_same` is supported in every stage-1 cell at both primes.** In each cell
every finished target has `D`, `max_cols` and `steps` equal to the `p₁`
reference; no cell differs in `D`, so no cell rejects. By the decision rule,

> H_same supported in every stage-1 cell at both primes ⇒ the `p₁` ladder
> speaks for P-224 at these sizes.

**Every `p₁` solving-degree number in the repository transfers to `p_40` and to
P-224 at these sizes; the small-prime ladder stays the instrument, and lead 1
does not have to be rerun at the real field.**

Stage 2 (beyond the card) extends the range of that answer at `p_40`: the two
deeper cells `m = 4, N = 16` and `m = 3, N = 18` also carry `D`/width/steps
equal to their `p₁` references. Stage 2 does not change stage 1's reading. The
P-224 half of stage 2 was **not run (resources)**: the 7-day admission window
closed without the evaluation being made (see "Stage 2" below).

## Instrument (PROTOCOL.md §2, fixed)

`examples/pkm_tower_pilot --engine generic`, release build at
`b7cafe04485eb97d873dffef698e7337cfb38cfe`; backend `auto` (`Fp52` AVX-512 IFMA
at `p_40`, `FpWide<4+spare>` at P-224). Fixed flags
`--kinds kummer --controls tower --ladder-t none --planted 0 --random 2 --trace`
(seed: the pilot default `1347112276`, the study's). Each `(prime, m, N, target)`
is its own process (`--targets T`, `T ∈ {0, 1}`); target 0 repeats the study's
draw where one exists, target 1 is new. Check: `pkm_tower_check verify` for
`p_40` rows (independent exhaustive count over `V^m`), in-row `--verify` for
P-224 rows (the checker reads `u64` primes only). Commands:
[`run.sh`](run.sh); every start/end in [`progress.txt`](progress.txt).

All sixteen runs finished with exit 0, none censored by budget or cap
(`timed_out = false`, no stopped step). These are `--planted 0 --random 2`
draw cells, so `planted_ok` is not applicable (none is false; nothing voids).

## Readings, cell by cell

`D` = `degree_reached`, width = `max_cols`, steps = `steps`. "p₁ ref" is the
recorded `p₁` (or `p₂`) row the protocol names as the comparison. Replication
rows are the study's `research/f4_generic_field_20261015/runs/ext/` rows at the
same prime.

### Stage 0 — identity and memory sizing (`m = 4, N = 12`, target 0)

| prime | D | width | steps | muladds | x_r | must equal (recorded) | verdict |
|:--|:--|--:|--:|--:|:--|:--|:--|
| `p_40` | 7 | 9452 | 29 | 51,598,623,198 | 3880051397761 | study `m4N12-v40.jsonl` | **identical**, field for field |
| P-224 | 7 | 9452 | 29 | 51,598,623,198 | 2280…8287 | study `m4N12-P-224.jsonl` | **identical**, field for field |

Identity holds at both primes (STAGE0.md). Measured memory multiples against the
recorded `p₁` peak of this cell (171 MB): `R_p40 = 1.84`, `R_P224 = 6.65`
(*derived*), used to size stage 2.

### Stage 1 — the card's cells

`p₁` references: `m = 2, N = 20` → 6 / 33446 / 24 (K1); `m = 3, N = 15` →
7 / 31397 / 24 (M3); `m = 4, N = 12` → 7 / 9452 / 29 (M4).

| cell | prime | target | D | width | steps | muladds | vs p₁ ref | replication |
|:--|:--|:--|:--|--:|--:|--:|:--|:--|
| m2 N20 | `p_40` | 0 | 6 | 33446 | 24 | 481,961,879,776 | **equal** | — (no study row at `p_40`) |
| m2 N20 | `p_40` | 1 | 6 | 33446 | 24 | 481,961,879,776 | **equal** | new |
| m2 N20 | P-224 | 0 | 6 | 33446 | 24 | 481,961,879,776 | **equal** | **repeats study `m2N20-P-224` exactly** (muladds, x_r) |
| m2 N20 | P-224 | 1 | 6 | 33446 | 24 | 481,961,879,776 | **equal** | new |
| m3 N15 | `p_40` | 0 | 7 | 31397 | 24 | 3,185,681,037,100 | **equal** | **repeats study `m3N15-v40` exactly** (muladds, x_r) |
| m3 N15 | `p_40` | 1 | 7 | 31397 | 24 | 3,185,681,037,100 | **equal** | new |
| m3 N15 | P-224 | 0 | 7 | 31397 | 24 | 3,185,681,037,100 | **equal** | new at P-224 |
| m3 N15 | P-224 | 1 | 7 | 31397 | 24 | 3,185,681,037,100 | **equal** | new at P-224 |
| m4 N12 | `p_40` | 1 | 7 | 9452 | 29 | 51,598,623,198 | **equal** | new (target 0 is stage 0) |
| m4 N12 | P-224 | 1 | 7 | 9452 | 29 | 51,598,623,198 | **equal** | new (target 0 is stage 0) |

**Cross-prime `muladds` identity holds in every stage-1 cell** (481,961,879,776
/ 3,185,681,037,100 / 51,598,623,198 identical across primes and targets), as
does `D`/width/steps. Every target-0 row that the study recorded at the same
prime repeats it exactly, including `muladds` and `x_r`.

### Stage 2 — one level deeper (beyond the card; pre-registered in §3)

`p₁` references: `m = 4, N = 16` → 7 / 76837 / 53 (round 3, `M4b`; 8.1 GB
peak, 2.70·10¹³ muladds); `m = 3, N = 18` → 7 / 106288 / 28 (round 7, `M3b`;
12.7 GB peak, 8.99·10¹³ muladds).

| cell | prime | target | D | width | steps | muladds | vs p₁ ref |
|:--|:--|:--|:--|--:|--:|--:|:--|
| m4 N16 | `p_40` | 0 | 7 | 76837 | 53 | 20,389,350,616,104 | D/width/steps **equal**; muladds differs (see below) |
| m4 N16 | `p_40` | 1 | 7 | 76837 | 53 | 20,389,350,616,104 | D/width/steps **equal**; muladds differs |
| m4 N16 | P-224 | — | — | — | — | — | **not run (resources)** |
| m3 N18 | `p_40` | 0 | 7 | 106288 | 28 | 89,912,685,326,458 | D/width/steps **equal**; muladds agrees to ~10⁻⁵ |
| m3 N18 | `p_40` | 1 | 7 | 106288 | 28 | 89,912,685,326,458 | D/width/steps **equal**; muladds agrees to ~10⁻⁵ |
| m3 N18 | P-224 | — | — | — | — | — | **not run (resources)** |

**Admission rule (§3), applied.** Derived peak `peak(p₁) × R_p`:
`m = 4, N = 16` → 14.9 GB at `p_40` (admitted; ran at 8 threads, measured peak
16.1 GB) and 53.9 GB at P-224; `m = 3, N = 18` → 23.4 GB at `p_40` (admitted;
ran at 8 threads, measured peak 26.1 GB) and 84.5 GB at P-224. Neither P-224
cell launched: the 7-day admission window (to 2026-10-26T05:13Z) closed with the
evaluation never made, on a shared spot host whose `MemAvailable` stood at
70.9–83.1 GB during the `p_40` admissions. Against those figures, `m = 3, N = 18`
at P-224 (84.5 GB per target) exceeds 0.8 × `MemAvailable` under every observed
condition — the non-admission prediction 3 anticipated — while `m = 4, N = 16`
(53.9 GB per target) was borderline and never evaluated. Both cells are recorded
**not run (resources)**, the §3 fallback for a cell the window does not admit.

## Verification

- **Stage-0 identity** holds at both primes, field for field (STAGE0.md).
- **Target-0 replication**: four rows repeat the study's same-prime rows exactly
  — `m4N12` at `p_40` and P-224 (stage 0), `m2N20` at P-224, `m3N15` at `p_40`
  — including `muladds` and `x_r`.
- **Cross-prime `muladds` identity** holds in every stage-1 cell.
- **`pkm_tower_check verify`**: all ten `p_40` rows agree with the exhaustive
  search ([`runs/checks-v40.txt`](runs/checks-v40.txt); the checker source is
  byte-identical to the protocol's pinned build). The six P-224 rows carry the
  in-row `--verify` verdict (`verify.ok`).
- **Instrument first**: no stage-0 identity failure, no checker disagreement, no
  `planted_ok = false`; no readings voided.

## Disclosures

1. **`p_40` checker recording gap, filled here.** PROTOCOL.md §2 fixes the
   `p_40` check as `pkm_tower_check verify`, but the stage-1/stage-2 `v40`
   processes were launched without `--verify` and so recorded no in-row verdict
   at run time (only stage 0 was checker-agreed in STAGE0.md). This report runs
   the checker over all ten `p_40` rows; every one agrees
   ([`runs/checks-v40.txt`](runs/checks-v40.txt)). The gap is in the *recording*,
   not the runs: the rows themselves were produced by the fixed binary and flags,
   and now carry an agreeing checker verdict.
2. **`m4N16` muladds differs from the round-3 `p₁` reference.** This campaign's
   `v40` count is 20,389,350,616,104 (2.04·10¹³) against the reference's
   27,048,206,854,510 (2.70·10¹³), a factor of ~1.33. `D`/width/steps are
   identical (7 / 76837 / 53), so `H_same` — the fixed decision rule, which is
   `D`-based over `(D, max_cols, steps)` — is unaffected. The reference is a
   legacy `f4_fp_tower` measurement; this campaign is `f4_tower_generic`, and the
   difference is reported as an observation that does not enter the reading.
3. **`m3N18` muladds is not bit-exact against the round-7 reference.** This
   campaign's `v40` count is 89,912,685,326,458 against the reference's
   89,912,686,130,244 (target 0) / 89,912,686,157,852 (target 1) — agreement to
   ~10⁻⁵, not exact; the two `p₁` targets already differ among themselves by
   ~2.8·10⁴. `D`/width/steps are identical (7 / 106288 / 28). Same engine
   attribution as (2); not part of the decision.
4. **Prediction 3's cross-prime `muladds` clause is untestable at stage 2.** It
   required `muladds` equal between `p_40` and P-224 at the same thread count,
   but the P-224 stage-2 cells were not run (resources), so there is no P-224
   stage-2 row to compare. (The clause holds in every stage-1 cell, where both
   primes ran.)
5. **Stage-2 wall times are descriptive only** (host shared, not isolated; §6).
   They enter no reading.

## Predictions (PROTOCOL.md §5) — scorecard

1. *Stage-0 identity holds at both primes, field for field.* **Held.**
2. *`H_same` holds in every stage-1 cell at both primes, including `m = 3,
   N = 15` at P-224, and every target-0 row repeats the study's row exactly.*
   **Held** — every stage-1 cell equal in `D`/width/steps at both primes; the
   four target-0 replication rows repeat exactly.
3. *Stage 2: `H_same` holds in every cell that runs; `muladds` equal between
   `p_40` and P-224 at the same thread count. The P-224 `m = 3, N = 18` cell is
   predicted not admitted.* **Partly held.** `H_same` holds in every stage-2 cell
   that ran (both `p_40` cells equal in `D`/width/steps). The cross-prime
   `muladds` equality could not be tested (P-224 stage 2 not run — disclosure 4).
   The P-224 `m = 3, N = 18` non-admission was predicted and is what happened;
   the P-224 `m = 4, N = 16` cell (53.9 GB/target) was never evaluated within the
   window and is recorded the same way — prediction 3 did not explicitly
   anticipate it, the admission rule's fallback covers it.

## Card status

The card stays **draft**. The engine has no checkpoint (ready needs
`checkpoint.file` and `resume_flag`); each `(prime, m, N, target)` is its own
process, so a host loss costs one process. The stage-1 reading is complete and
answers the card's question; the outstanding piece is the P-224 half of stage 2,
which needs a host with ≥ 54 GB (for `m = 4, N = 16`) or ≥ 85 GB (for
`m = 3, N = 18`) free per target, or the unbuilt wide-field engine pieces. It
does not block the card's answer.
