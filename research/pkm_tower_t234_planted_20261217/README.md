# Planted draws at t = 2, 3, 4: a checked solve under every rung

PKM Kummer tower, `m = 3`, `p = 786433 = 3·2^18+1`, both engines. Owner
request: *"run the planted draws at t=2, 3 and 4"*, and the next step named in
`research/pkm_tower_t6_consistent_20261216/README.md` §9 (merged PR #8508).
Branch `aburan28/laughing-carson-2blaef`, PR #8520, run hash
`rh1-6057df903b09c044`.

Everything below is `[pcc:unverified]`: a stage diagnostic of the solver axis
on public toy parameters. No `S`, no pipeline price, no comparison against
matched Pollard rho, no leaderboard row.

## 1. Result

Six cells, all terminating (`timed_out: false`), in 2.63 s and 4.43 s of wall
time for the two invocations:

| engine | `t = 2` | `t = 3` | `t = 4` |
|---|---:|---:|---:|
| `f4_fp` (dense) | **5** | **6** | **6** |
| `f4_fp_tower` (sparse) | **5** | **6** | **6** |

`planted_ok: true`, `inconsistent: false`, `zero_dim: true` and
`basis_len > 1` in every cell. The pre-registered prediction — `D = 5, 6, 6`
with those four flags, and `degree_reached` equal to `D` or `D + 1` — held on
every count `[pcc:unverified]`.

Every rung of the ladder that terminates now carries a solve whose basis was
checked against a known solution, and at every such height the two kinds of
draw give the same `D`:

| t | refutation | random, solvable | planted, checked | fit `4 + ⌈t/2⌉` |
|---:|---:|---:|---:|---:|
| 2 | 5 | — | **5** | 5 |
| 3 | 6 | — | **6** | 6 |
| 4 | 6 | — | **6** | 6 |
| 5 | 7 | 7 | — | 7 |
| 6 | 7 | — | **7** | 7 |
| 7 | *≥7, stopped* | — | — | 8 |

## 2. Comparability was checked, not argued

Before launching, the source said these cells should draw the same curve as
the merged refutation cells: `target_curve` loops until `on.len() >= need`,
and `need = 3` both with `--planted 1` (`cell.m.max(2)`) and with
`--planted 0` (`cell.m.max(2).min(|V|)`, since `2^t ≥ 4 > 3` at all three
heights). The rows confirm it — the curve `(a, b)` and tower `(g, zeta)` are
identical at every height where a merged row exists (TABLES.md §D). So each
pair differs in the target alone.

That same reading also ruled out a hazard worth naming: `plant` loops
`while pick.len() < m` over distinct on-curve abscissae, so it would spin
forever if fewer than `m` existed. `target_curve` guarantees at least `need`
of them, and `need = m = 3` here, so it cannot.

## 3. What the dense arm adds: the extra degree is the engine's

PR #8508 reported that on a solvable draw F4 keeps going after the basis is
complete, processing one degree beyond `D` and building the widest matrix of
the run while doing it. That was measured on the sparse engine only, and it
is **not** a property of solvable draws:

| | dense `f4_fp` | sparse `f4_fp_tower` |
|---|---|---|
| `degree_reached` | `D` in all 3 cells | `D + 1` in all 5 cells |
| `max_cols / c2sol` | 1.000, 1.000, 1.000 | 1.244, 1.096, 1.502, 1.134, 1.622 |
| confirmation steps | 4, 5, 5 | 5, 6, 6 |

The dense engine confirms too — four or five steps past the last productive
one — but never processes above `D` and never widens the matrix doing so. So
the extra degree and the 62% widening recorded at `t = 6` belong to the sparse
tower engine, not to the fact that the draw had a solution. PR #8508's §5 is
right about what it measured and wrong in the cause it implied; this is the
correction.

## 4. The coincidence now holds at six pairs

`max_cols_to_solution` of the solvable draw equals `max_cols` of the
refutation draw, and `steps_to_solution` equals its `steps`, at every
(height, engine) pair where both exist — now six, across both engines
(TABLES.md §E): `t = 2, 3, 4` dense, `t = 4, 5, 6` sparse.

On the dense engine the agreement is wider still: same degree, same width,
same **row count**, same step index. The two runs are the same computation up
to the last productive step and part company only in what that step yields —
basis `{1}` on one, a zero-dimensional basis of 12 to 18 elements on the
other.

Six pairs is a pattern across two engines and five heights. It is not a
theorem, and nothing here derives it.

## 5. What this does not establish

- **Nothing about `t = 7`**, where the fit calls **8**. The only `t = 7` cell
  was stopped at the `--max-nnz` guard with `D ≥ 7`, having got *less* far
  than `t = 6` did. It needs materially more memory than this host's 16 GB.
- **Nothing about `t = 5` being checked.** That height still has only a random
  target that turned out decomposable, with `planted_ok: None`. A planted draw
  there was not run: it is the one remaining gap below `t = 7`, and it would
  cost minutes, not hours.
- **One draw per kind per height.** These are single draws, not samples.
- **The dense and sparse arms are not independent.** They share the cell seed,
  so they solve the same system; agreement between them is an engine check,
  not a second measurement of `D`.
- **The fit is a fit.** Five points, one free shape. It predicts; nothing
  derives it.
- **Nothing about the pipeline.** A terminating solving degree is one stage of
  one arm, and says nothing about relation generation, the linear algebra, the
  decomposition probability, or matched rho.

## 6. What evidences it

- `tower-m3-fp20-t234-planted.jsonl`, `dense-m3-fp20-t234-planted.jsonl` —
  11 rows each: 3 tower cells, 8 `m = 2` ladder controls, 1 summary. Both
  summaries carry `planted_per_cell: 1` and `planted_violations: 0`, which is
  a real statement here because a planted instance exists in every cell.
- `TABLES.md` — every number in this report.
- `ladder.svg`, `ladder.pdf`, `figure.py` — regenerable with
  `python3 research/pkm_tower_t234_planted_20261217/figure.py`. It reads the
  five evidence directories, draws stopped cells hollow with an upward arrow
  and a `≥` label, and classifies a stopped run as *unresolved* rather than by
  satisfiability.
- `.resume/RESUME.md` — the checkpoint, with both verbatim launch commands.

Reproduce with:

```
./target/release/examples/pkm_tower_pilot \
  --engine {tower,f4} --kinds kummer --m 3 --controls tower --p 786433 \
  --t-min 2 --max-t-m3 4 --planted 1 --random 0 --verify --trace \
  --out <path>.jsonl
```

No cap changes were needed or made.

## 7. Pre-registration record

Written before the run, left here as written:

> `D = 5, 6, 6` at `t = 2, 3, 4`, matching both the merged refutation draws
> and the fit `D = 4 + ⌈t/2⌉`, with `inconsistent: false`, `basis_len > 1` and
> `planted_ok: true` in every cell, and `degree_reached` equal to `D` or
> `D + 1` — the confirmation sweep that the `t = 5` and `t = 6` planted draws
> both showed.
>
> A different degree at any height would mean the ladder **is**
> draw-type-dependent at low heights, which would undercut the `t = 5`/`t = 6`
> agreement rather than extend it.

It held on every count. The `degree_reached` clause was written loosely enough
to cover both engines, and that looseness turned out to be load-bearing: the
dense cells gave `D` and the sparse cells `D + 1`, which is §3 above. Had the
prediction named one of the two, it would have been wrong for the other arm.

## 8. Next measurement

In order of cost:

1. **A planted draw at `t = 5`**, the one remaining unchecked rung below
   `t = 7`. Minutes on this host. It would close the last gap in the "checked
   at every height" claim, which currently has a hole at exactly the height
   where the first solvable draw appeared.
2. **`t = 7`**, where the fit calls 8 and can be falsified. Needs materially
   more memory than 16 GB — owner-gated, and the EKS Spot route rather than
   this container.
