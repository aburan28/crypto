# PKM `m = 3` `fp20` Kummer ladder at `t = 6` and `t = 7`, sparse engine

**Status:** complete. §1–6 were committed before either outcome; §7 reports what the runs returned.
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

### 7.1 Headline: neither cell terminated, so the ladder is not extended

Both cells were **stopped by the `--max-nnz` guard** and carry
`timed_out: true`. Each therefore yields a **lower bound**, `D >= 7`, and not
a terminating solving degree `[pcc:unverified]`:

| `t` | `N` | `D` | terminated? | steps | `max_cols` | wall | peak trace mem |
|---|---|---|---|---|---|---|---|
| 6 | 18 | `>= 7` | no | 24 | 104600 | 2577.8 s | 9498 MB |
| 7 | 21 | `>= 7` | no | 21 | 99276 | 203.6 s | 2332 MB |

`--verify` passed on every invocation (`planted_violations: 0`), so the
instrument was healthy; the cells are censored, not faulty.

### 7.2 The pre-registered prediction is neither confirmed nor falsified

§2 predicted **7 at `t = 6`** and **8 at `t = 7`**.

- At `t = 6` the result `>= 7` is **consistent with** the predicted 7 and does
  not establish it: the terminating degree could be 8.
- At `t = 7` the result `>= 7` **does not discriminate** between the predicted
  8 and a 7, so the prediction there is untested.

So the fit survives, in the weak sense that nothing contradicted it, and gains
no support. Reading `solving_degree_max: 7` off a stopped run as "the
prediction was right" would repeat exactly the error that made the predecessor
misread `t <= 4` as a plateau at 6. It is not claimed here.

The question this study set out to answer - does the Kummer ladder keep
climbing past `t = 5`? - is **still open**.

### 7.3 What did get measured: the bound arm at both new heights

The `--engine dreg` cells terminated and are real measurements
`[pcc:unverified]`:

| `t` | `D_reg` | `ffd_syz^K` | `ffd_syz^K+` | Hilbert function |
|---|---|---|---|---|
| 6 | `> 14` | 4 | 4 | still falling at the cutoff (136863 > 120978 > 108659) |
| 7 | `> 9` | 4 | 4 | censored at `d = 10` |

The syzygy first fall degree is now measured **flat at 4 across `t = 2..7`**,
extending the predecessor's flat line by two heights. Per §7.1 of the
predecessor this is **not** an upper bound on the terminating degree, so it
constrains nothing about where the ladder goes; it is reported because it is
what the arm measures, not because it settles anything.

No `D_reg` exists to compare against at either height: at `t = 6` the Hilbert
function is still falling at the `--hky-cmax 14` cutoff, which under
Amendment 36's reading rule yields a bound and not a value, and at `t = 7` the
computation itself was censored at `d = 10`.

### 7.4 The taller tower bought less progress, not more

`t = 7` stopped at **21 steps in 203.6 s**, against `t = 6` at **24 steps in
2577.8 s**. The larger system reaches the nonzero guard sooner, so height 7
got less far through its own computation than height 6 did. Its basis at the
stop was 4046 against 11666, and `zero_dim` was false against true.

This is a statement about where the guard bites, not about the mathematics.
It does mean a terminating `t = 7` cell is further out of reach than a
terminating `t = 6` cell, which bears on what it would take to close §7.2.

### 7.5 Why raising the guard is not the fix

`--max-nnz 2000000000` is the **same guard the merged ladder used**, so these
cells were censored by the frozen protocol and not by a parameter picked for
this run. Per §2 and §5 a censored cell is retained as a bound and never
re-rolled, and that is what was done.

Raising it would not have helped on this host. `t = 6` was already holding
987,620,989 nonzeros at 9.2 GB of address space against a 12.87 GB cap on a
15 GB machine; roughly twice the nonzeros needs roughly twice the memory, so
the run would have hit the address-space cap instead of the nonzero guard and
been censored either way, a few steps later and hours more expensive.

Closing this needs a larger machine, not a larger flag. That is a capacity
blocker, recorded as one.

### 7.6 Trace memory is a fair proxy for footprint

Checked at the same instant, because an earlier check across different moments
suggested a much larger gap and was wrong: at the end of `t = 6` step 22 the
trace counter read **7170 MB** while process RSS was **~9021 MB**, a ratio of
**1.26**. That is ordinary allocator overhead. The predecessor quoted trace
memory as the sparse engine's memory figure, and this measurement supports
that usage rather than correcting it.

### 7.7 What would settle the open question

A terminating `t = 6` cell is the single most informative next measurement: it
would turn `>= 7` into a value and say whether the ladder reached 7 or 8. On
the evidence in §7.4 it needs roughly 2-4x this host's memory, which is an
owner spend decision and is not taken here.

### 7.8 Carried forward unchanged

The ladder remains **arm-specific** (§6): the Dec-14 symmetric arm reads
`D = 6` at the same `p`, `m = 3`, `t = 5`, `N = 15` where this Kummer arm
reads `D = 7`. The seed-discipline gap recorded in the predecessor's §7.7 is
unchanged here. Nothing in this study is a claim against matched Pollard rho,
a pipeline cost, or a leaderboard row.
