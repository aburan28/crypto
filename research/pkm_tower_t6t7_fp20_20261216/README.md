# PKM `m = 3` `fp20` Kummer ladder at `t = 6` and `t = 7`, sparse engine

**Status:** §1–5 pre-registered; running.
**Owner request, verbatim:** "run t=6 and t=7 on the sparse engine".
**Tracking:** `docs/ACTIVE.md` (Active items, bottom) · PR #8443.
**Predecessor:** `research/pkm_f4_profile_fp20_20261215/` (PR #8423, merged
2026-12-16T00:23:13Z as `12308af0dc`). Read its **§7** as well as its §6: §7
withdraws §6.4's verdict after an owner review.

Every figure in this directory is `[pcc:unverified]` unless it carries a pcc
claim id. Nothing here is a claim against Pollard rho, a pipeline cost, or a
leaderboard row: it is a stage diagnostic of the solver axis alone.

## 1. Question

Does the F4 solving degree of the PKM Kummer-tower decomposition system keep
climbing with tower height `t`, or does it stop?

The merged predecessor measured the Kummer arm at `p = 786433 = 3·2^18+1`,
`m = 3`, seed 1347112276, one height at a time `[pcc:unverified]`:

| `t` | `N` | `D_obs` |
|---|---|---|
| 2 | 6 | 5 |
| 3 | 9 | 6 |
| 4 | 12 | 6 |
| 5 | 15 | 7 |

Those four cells are the whole observed ladder for this arm. The syzygy first
fall degree is flat at 4 across all of them and is **not** an upper bound on
the terminating solving degree (predecessor §7.1, with a counterexample
checked in an independent CAS [pcc:unverified]), so it forecasts nothing
here. `t = 6` and `t = 7` are the
next two rungs and have never been run on this arm.

## 2. Pre-registered prediction

`D_obs = 4 + ceil(t/2)` reproduces all four merged cells exactly. It predicts

- **`D_obs = 7` at `t = 6`**, and
- **`D_obs = 8` at `t = 7`**.

A cell landing on any other value falsifies the fit. Four points do not make
a law and this fit is a curve through them, not a mechanism; it is recorded
here only so that the comparison is fixed before the data, not chosen after.

**Freeze times, checkable in Git and on GitHub.** The prediction was
committed in `docs/ACTIVE.md` at `5d03de0e1e`, **2026-12-16T04:23:51Z**, and
written into the PR #8443 body at **2026-12-16T04:24:40Z**. The `t = 6`
process started at **2026-12-16T04:25:05Z**. The margin is 74 seconds, which
is short but real and independently timestamped; it is stated plainly rather
than dressed up.

Both outcomes are reportable results. A cell that exhausts its memory cap is
also a result and is **retained and reported as a bound, never re-rolled or
replaced by a luckier draw**.

## 3. Instrument and engine

`examples/pkm_tower_pilot`, built release at 2026-12-15T23:24:55Z from source
last changed at `8553dfd7d7` (2026-12-13) — the same binary that produced the
merged ladder, so the two studies are directly comparable.

`--engine tower` is `src/cryptanalysis/f4_fp_tower.rs`, the sparse rewriting
engine, and it is the only engine that reaches these heights. The dense
`f4_fp` engine already cannot allocate at `t = 5` inside 13.5 GB, where the
tower engine finishes in about 270 s. The owner's request names it directly.

Rust-first: this is the repository's existing Rust suite, driven unchanged. No
new experiment logic was written in Python or Sage.

## 4. Cells

Per height `T` in {6, 7}, one invocation:

```
ulimit -v 13500000
target/release/examples/pkm_tower_pilot \
  --p 786433 --kinds kummer --m 3 --controls tower \
  --t-min T --max-t-m3 T --planted 0 --random 1 --ladder-t none \
  --verify --budget 10800 --engine tower --trace --max-nnz 2000000000 \
  --out tower-m3-fp20-t<T>.jsonl
```

- `--verify` on every invocation, as in the predecessor; a row with
  `planted_violations` other than 0 is discarded as instrument failure, not
  reported as a measurement.
- `--trace` is **on**, which the merged `t = 5` cell lacked: it records
  per-step degree, column count, nnz, muladds and peak memory, so the
  memory profile of the sparse engine at these heights is captured rather
  than inferred.
- One draw per cell (`--random 1`) because of cost. The merged `t = 5` cell
  carries two draws, one consistent and one refutation, both `D = 7`, which
  is what closed the satisfiability confound there; a second draw here only
  if time allows, and a single draw is reported as a single draw.
- `ulimit -v 13500000` on every cell so a blow-up fails cleanly instead of
  OOM-killing the container. The cap is not the measurement: the predecessor
  established by control that the same cap leaves `t = 4` finishing in 2.8 s.
- The two heights run **sequentially**, not concurrently: 4 cores and 15 GB,
  and contention would corrupt both the timings and the memory trace.
- Also, for the record and because it is cheap (3 s at `t = 5`):
  `--engine dreg --hky-cmax 14 --dreg-syz-max 8` at both heights, for the
  Hilbert function and the syzygy first fall degree there.

Seeds: the instrument's own discipline, `0x504B4D54` XORed per cell with
kind, `m`, `t` and `g` into one `StdRng`. The predecessor's §7.7 records that
this is weaker than `docs/experiment-seeds.md` asks for; that gap is
unchanged here and is not re-described as compliance.

## 5. Capacity expectation, stated before the run

`t = 7` is `N = 21`. The Dec-14 symmetric-arm study
(`research/prime_field_pkm_tower_m3_n21_20261214/`, PR #8313) had its `N = 21`
cell die on allocation at 13,488,704 KiB after 2,353 s. So `t = 7` may well
not fit this host. If it does not, the cell is recorded as censored with its
step trace and peak memory, and the ladder is reported as reaching `t = 6`.
That is the pre-registered handling, fixed here before the outcome.

## 6. Arm-specificity, carried forward

The ladder is **arm-specific** and any reading of it must say so. At the same
`p`, `m = 3`, `t = 5`, `N = 15`, the Dec-14 *symmetric* arm recorded
`D = 6` where this Kummer arm records `D = 7` `[pcc:unverified]`. They are
different polynomial systems, so both can hold at once, and neither height
ladder is "the" PKM solving degree.

## 7. Results

Pending.
