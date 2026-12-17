# The consistent draw at t = 6: the ladder does not depend on the kind of draw

PKM Kummer tower, `m = 3`, `p = 786433 = 3·2^18+1`, sparse `f4_fp_tower`
engine. Owner request: *"run the consistent draw at t=6"*. Branch
`aburan28/laughing-carson-2blaef`, PR #8508, run hash `rh1-6057df903b09c044`.

Everything below is `[pcc:unverified]`: a stage diagnostic of the solver axis
on public toy parameters. No `S`, no pipeline price, no comparison against
matched Pollard rho, no leaderboard row.

## 1. Result

The cell terminated. `timed_out: false`, `solving_degree_max: 7`,
`inconsistent: false`, `basis_len: 21`, `zero_dim: true`, `planted_ok: true`,
35 steps, 8317.8 s (2.31 h), peak traced memory 12932 MB of a 14648 MB cap.

The pre-registered prediction, fixed in PR #8508's body and in
`docs/ACTIVE.md` before the run, was `D = 7` with `inconsistent: false`,
`basis_len > 1` and `planted_ok: true`. All four held `[pcc:unverified]`.

The satisfiability confound that PR #8490 left open at this height is closed:
`D(m = 3, t = 6) = 7` on a refutation draw **and** on a draw that has a
solution, so 7 is a property of the height and not of the kind of draw
`[pcc:unverified]`.

## 2. What makes the two draws comparable

The two cells share a seed (`1347112276`), a binary (release build of
2026-12-15T23:24:55Z, 19984672 bytes, unchanged since PR #8423) and therefore
a tower and a curve. Read from the source rather than assumed: at `t = 6` the
factor base has `|V| = 2^6 = 64`, so `need = cell.m.max(2) = 3` on both the
planted and the random branch (`examples/pkm_tower_pilot.rs:3724-3745`),
`target_curve` draws identically from the same cell seed, and
`--planted-max-t` defaults to `usize::MAX`. **Only the target differs.**

The trace bears that out. At the steps both runs reached, the nonzero counts
differ by between 2 and 119 parts in ~10^9 (TABLES.md §D) — step 18:
9274251 against 9274253; step 26: 2344240146 against 2344240049. These are
the same computation carrying a different right-hand side.

## 3. Correction: nothing in this ladder had been checked until now

PR #8490's report, and this task's own pre-registration, described the `t = 5`
cell as "a consistent solve" run alongside a refutation. That is right about
satisfiability and wrong about provenance, and the distinction matters:

- Every cell at `t = 2, 3, 4, 5` and both `t = 6` cells before this one were
  run with `--planted 0` and carry `target: "random"`.
- A random target is decomposable or not by luck of the draw. The `t = 5`
  cell with `inconsistent: false` is a genuine solvable instance, but it was
  not constructed to be one.
- All of them carry `planted_ok: None`. The check never ran. The
  `planted_violations: 0` line in their summaries was vacuous: with no planted
  instance there is nothing to violate.

This run is the first cell anywhere in the ladder with `target: "planted"` and
`planted_ok: true` — that is, the first where the engine checked that every
element of the returned basis vanishes at a known solution
(`examples/pkm_tower_pilot.rs:2730`) `[pcc:unverified]`. The vacuous-`--verify`
defect recorded against PRs #8443 and #8490 is repaired for this cell only;
the earlier cells remain unchecked, and re-running them with `--planted 1`
would be the way to fix that, not a re-reading of their existing rows.

## 4. The structural coincidence, now at two heights

Three quantities agree exactly between the refutation and the solvable draw,
at `t = 5` and again at `t = 6`:

| | t = 5 | t = 6 |
|---|---|---|
| `solving_degree_max` | 7 = 7 | 7 = 7 |
| `steps_to_solution` | 24 = 24 | 28 = 28 |
| `max_cols_to_solution` | 31397 = 31397 | 106288 = 106288 |

At both heights the refutation draw's `max_cols` equals the solvable draw's
`max_cols_to_solution`. The reading this supports: up to the last productive
step the two runs are doing the same work at the same width, and they part
company only in what happens at that step — basis `{1}` on one, a
21-element zero-dimensional basis on the other `[pcc:unverified]`. Two heights
is two data points; it is a pattern, not a theorem.

## 5. The widest matrix is confirmation, not solving

On a solvable draw F4 does not stop when the basis is complete: it still has
queued pairs and must reduce them to zero. At `t = 6` that sweep is steps
29–35, and it holds the largest matrix of the whole run — 172401 columns and
2786632365 nonzeros, against 106288 columns and 2344240146 nonzeros up to the
last productive step. It also processes degree 8, productively at no degree,
which is why `degree_reached` is 8 while `D` stays 7.

It is wide and cheap: 285.0 s of 8317.7 s, 3.4% (TABLES.md §C). Width and
wall time do not track each other here, so a memory budget sized from the
solving phase alone would be 62% short at this height, while a time budget
sized the same way would be within 4%. That is an operational note for the
next cell, not a result about the method.

## 6. What this does not establish

- **Nothing about `t = 7`.** The fit `D = 4 + ⌈t/2⌉` now reproduces every
  terminating cell (`5, 6, 6, 7, 7` at `t = 2..6`) and calls **8** at
  `t = 7`. That call is untested. The only `t = 7` cell on record was stopped
  at the `--max-nnz` guard with `D ≥ 7`, having got *less* far than the `t = 6`
  cell did, so it needs materially more memory than this host's 16 GB.
- **Nothing about `t = 2, 3, 4`.** Those heights have refutation draws only.
  The agreement between kinds is measured at `t = 5` and `t = 6`.
- **One draw per kind per height.** These are single draws, not samples. A
  different target at the same height could in principle give a different
  degree; the evidence against that is two heights where it did not.
- **Nothing about the pipeline.** A terminating solving degree is one stage of
  one arm. It does not price relation generation, the linear algebra, or the
  decomposition probability, and it says nothing about matched rho.
- **The fit is a fit.** Five points, one free shape. It predicts; it is not
  derived from anything.

## 7. What evidences it

- `tower-m3-fp20-t6-consistent.jsonl` — the written rows: 1 tower cell, 8
  `m = 2` ladder controls, 1 summary.
- `TABLES.md` — every number in this report, with the per-step trace split.
- `ladder.svg`, `ladder.pdf`, `figure.py` — the figure, regenerable with
  `python3 research/pkm_tower_t6_consistent_20261216/figure.py`. It reads the
  four evidence directories and draws stopped cells hollow, with an upward
  arrow and a `≥` label, never as measurements.
- `.resume/RESUME.md` — the checkpoint, with the verbatim launch command.

Reproduce with:

```
ulimit -v 15000000
./target/release/examples/pkm_tower_pilot \
  --engine tower --kinds kummer --m 3 --controls tower --p 786433 \
  --t-min 6 --max-t-m3 6 --planted 1 --random 0 --verify --trace \
  --max-nnz 6000000000 --budget 36000 --out <path>.jsonl
```

## 8. Pre-registration record

Written before the run, left here as written:

> **Prediction:** `D = 7` again, with `inconsistent: false`, `basis_len > 1`
> and `planted_ok: true`. A different degree would mean the ladder is
> draw-type-dependent at this height.
>
> **Capacity risk:** the refutation peaked at 12699 MB of a 14164 MB cap
> (90%), and at `t = 5` the consistent draw was about 13% wider in columns
> (`max_cols` 35617 vs 31397) and reached degree 8 rather than 7. This cell
> may therefore not fit even at the raised cap.

The prediction held on all four counts. The capacity risk was real and did not
bite: the cell peaked at 12932 MB of 14648 MB (88%). The `t = 5` pattern it
was reasoned from — consistent draw wider, one degree further processed —
repeated exactly, and at `t = 6` the widening was 62% rather than 13%, so the
risk was understated in magnitude while correct in direction.

## 9. Next measurement

`t = 7`, where the fit calls 8 and can be falsified. The `t = 6` refutation
needed 12699 MB and the solvable draw 12932 MB; the one `t = 7` attempt was
stopped having reached 99276 columns. A terminating `t = 7` cell needs a host
with materially more memory than 16 GB — owner-gated, and the natural place
for it is the EKS Spot route rather than this container.

Cheaper and available here: `--planted 1` re-runs at `t = 2, 3, 4`, which
would put a checked solve under every rung of the ladder instead of only the
top two. Each is seconds to minutes.
