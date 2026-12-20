# Tables — planted draws at t = 2, 3, 4, m = 3, fp20 Kummer

`p = 786433 = 3·2^18+1`, `m = 3`, seed `1347112276`, `--planted 1 --random 0
--verify --trace`. Every value here is `[pcc:unverified]`.

`D` = `solving_degree_max`, the highest degree at which a step produced a new
basis element (`src/cryptanalysis/f4_fp_tower_radix.rs:1878`). `reach` =
`degree_reached`, the highest degree *processed*, productive or not.
`c2sol` = `max_cols_to_solution`, the widest matrix up to and including the
last productive step. `s2sol` = `steps_to_solution`.

## A. The six new cells

| engine | t | D | reach | lpd | cols | c2sol | rows | steps | s2sol | basis | `inconsistent` | `planted_ok` | `zero_dim` | `timed_out` | ms |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---|---|---|---:|
| `f4_fp` | 2 | **5** | 5 | 2 | 368 | 368 | 329 | 15 | 11 | 12 | false | **true** | true | false | 7.8 |
| `f4_fp` | 3 | **6** | 6 | 3 | 3285 | 3285 | 4149 | 22 | 17 | 15 | false | **true** | true | false | 132.1 |
| `f4_fp` | 4 | **6** | 6 | 2 | 12314 | 12314 | 12896 | 24 | 19 | 18 | false | **true** | true | false | 2239.7 |
| `f4_fp_tower` | 2 | **5** | 6 | 2 | 204 | 164 | 261 | 15 | 10 | 9 | false | **true** | true | false | 49.6 |
| `f4_fp_tower` | 3 | **6** | 7 | 3 | 1300 | 1186 | 2143 | 22 | 16 | 12 | false | **true** | true | false | 394.4 |
| `f4_fp_tower` | 4 | **6** | 7 | 2 | 7537 | 5019 | 10473 | 24 | 18 | 15 | false | **true** | true | false | 3131.0 |

All six terminated. `D = 5, 6, 6` at `t = 2, 3, 4` on both engines, matching
the pre-registered prediction and the merged refutation draws.

## B. The ladder, every height, by kind of draw

| t | refutation | random, solvable | planted, checked | fit `4 + ⌈t/2⌉` |
|---:|---:|---:|---:|---:|
| 2 | 5 | — | **5** | 5 |
| 3 | 6 | — | **6** | 6 |
| 4 | 6 | — | **6** | 6 |
| 5 | 7 | 7 | — | 7 |
| 6 | 7 | — | **7** | 7 |
| 7 | *≥7, stopped* | — | — | 8 |

Bold entries are checked by `planted_ok: true`. Every height that terminates
gives the same `D` whichever kind of draw is taken. `t = 7` has one cell, which
was stopped at the `--max-nnz` guard, so its 7 is a lower bound and the fit's
call of 8 there is untested.

## C. Planted against the merged refutation cell, same height and engine

The planted and refutation cells at a given height draw the **same curve and
tower** (§D), so these pairs differ in the target alone.

| engine | t | | refutation | planted |
|---|---:|---|---:|---:|
| `f4_fp` | 2 | `D` / `reach` | 5 / 5 | 5 / 5 |
| | | `max_cols` / `c2sol` | 368 / 368 | 368 / 368 |
| | | `max_rows` | 329 | 329 |
| | | `steps` / `s2sol` | 11 / 11 | 15 / **11** |
| | | `basis_len` | 1 | 12 |
| `f4_fp` | 3 | `D` / `reach` | 6 / 6 | 6 / 6 |
| | | `max_cols` / `c2sol` | 3285 / 3285 | 3285 / 3285 |
| | | `max_rows` | 4149 | 4149 |
| | | `steps` / `s2sol` | 17 / 17 | 22 / **17** |
| | | `basis_len` | 1 | 15 |
| `f4_fp` | 4 | `D` / `reach` | 6 / 6 | 6 / 6 |
| | | `max_cols` / `c2sol` | 12314 / 12314 | 12314 / 12314 |
| | | `max_rows` | 12896 | 12896 |
| | | `steps` / `s2sol` | 19 / 19 | 24 / **19** |
| | | `basis_len` | 1 | 18 |
| `f4_fp_tower` | 4 | `D` / `reach` | 6 / 6 | 6 / 7 |
| | | `max_cols` / `c2sol` | 5019 / 5019 | 7537 / **5019** |
| | | `max_rows` | 5601 | 10473 |
| | | `steps` / `s2sol` | 18 / 18 | 24 / **18** |
| | | `basis_len` | 1 | 15 |

On the dense engine the two runs are the same computation up to the last
productive step, in every measured quantity: same degree, same width, same
row count, same step index. On the sparse engine the width and row count part
company during the confirmation sweep, but `c2sol` and `s2sol` still match.

## D. Curve identity, checked rather than argued

`(a, b)` of the curve and `(g, zeta)` of the tower, merged refutation cell
against the new planted cell at the same height.

| t | engine | merged refutation | new planted | same |
|---:|---|---|---|---|
| 2 | `f4_fp` | (163783, 557432, 25211, 686408) | (163783, 557432, 25211, 686408) | yes |
| 3 | `f4_fp` | (766120, 151717, 285173, 544685) | (766120, 151717, 285173, 544685) | yes |
| 4 | `f4_fp` | (722776, 440667, 41214, 216230) | (722776, 440667, 41214, 216230) | yes |
| 4 | `f4_fp_tower` | (722776, 440667, 41214, 216230) | (722776, 440667, 41214, 216230) | yes |

`t = 2` and `t = 3` have no merged sparse refutation row, so there is nothing
to compare them against on that engine.

## E. The coincidence `c2sol(solvable) = max_cols(refutation)`

Now at six (height, engine) pairs, across both engines.

| t | engine | `c2sol` solvable | `max_cols` refutation | equal | `s2sol` | `steps` ref | equal |
|---:|---|---:|---:|---|---:|---:|---|
| 2 | `f4_fp` | 368 | 368 | yes | 11 | 11 | yes |
| 3 | `f4_fp` | 3285 | 3285 | yes | 17 | 17 | yes |
| 4 | `f4_fp` | 12314 | 12314 | yes | 19 | 19 | yes |
| 4 | `f4_fp_tower` | 5019 | 5019 | yes | 18 | 18 | yes |
| 5 | `f4_fp_tower` | 31397 | 31397 | yes | 24 | 24 | yes |
| 6 | `f4_fp_tower` | 106288 | 106288 | yes | 28 | 28 | yes |

The `t = 5` row uses the random target that turned out solvable; every other
row uses a planted, checked draw.

## F. Confirmation widening, `max_cols / c2sol`

| t | `f4_fp` | `f4_fp_tower` |
|---:|---:|---:|
| 2 | 1.000 | 1.244 |
| 3 | 1.000 | 1.096 |
| 4 | 1.000 | 1.502 |
| 5 | — | 1.134 |
| 6 | — | 1.622 |

The dense engine confirms too — 4 to 5 steps past the last productive one —
but never widens the matrix and never processes above `D`. `degree_reached`
is `D` in all three dense cells and `D + 1` in all five sparse ones. So the
extra degree reported for the `t = 5` and `t = 6` solvable draws is a property
of the sparse engine, not of solvable draws.

## G. Ladder controls in the same runs

`m = 2` ladder cells, written by the same invocations. A different system, not
part of the ladder above. `planted_ok: true` on all sixteen.

| engine | t | g | D | reach | cols | basis | ms |
|---|---:|---:|---:|---:|---:|---:|---:|
| `f4_fp` | 4 | 1 | 4 | 4 | 280 | 8 | 5.0 |
| `f4_fp` | 4 | 2 | 4 | 4 | 427 | 8 | 6.1 |
| `f4_fp` | 4 | 4 | 4 | 4 | 371 | 8 | 4.7 |
| `f4_fp` | 4 | 8 | 4 | 4 | 316 | 8 | 3.2 |
| `f4_fp` | 6 | 1 | 5 | 5 | 2451 | 12 | 67.7 |
| `f4_fp` | 6 | 2 | 4 | 4 | 1712 | 12 | 57.4 |
| `f4_fp` | 6 | 4 | 4 | 4 | 1616 | 12 | 58.0 |
| `f4_fp` | 6 | 8 | 4 | 4 | 1482 | 12 | 45.8 |
| `f4_fp_tower` | 4 | 1 | 4 | 5 | 152 | 7 | 10.8 |
| `f4_fp_tower` | 4 | 2 | 4 | 5 | 201 | 8 | 21.8 |
| `f4_fp_tower` | 4 | 4 | 4 | 5 | 157 | 8 | 18.9 |
| `f4_fp_tower` | 4 | 8 | 3 | 4 | 130 | 8 | 9.3 |
| `f4_fp_tower` | 6 | 1 | 5 | 5 | 1231 | 11 | 202.5 |
| `f4_fp_tower` | 6 | 2 | 4 | 5 | 1563 | 12 | 209.1 |
| `f4_fp_tower` | 6 | 4 | 4 | 5 | 1432 | 12 | 211.9 |
| `f4_fp_tower` | 6 | 8 | 4 | 5 | 1067 | 12 | 160.8 |

## H. Cost

| | `f4_fp` | `f4_fp_tower` |
|---|---:|---:|
| whole invocation, wall | 2.63 s | 4.43 s |
| `t = 4` cell alone | 2.24 s | 3.13 s |

The dense engine takes less wall time at every height measured here, and
at `t = 5` it could not allocate at all within 13.5 GB. The crossover is at
`t = 5`, not below it.
