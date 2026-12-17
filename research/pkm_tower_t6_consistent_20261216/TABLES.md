# Tables — consistent (planted) draw at t = 6, m = 3, fp20 Kummer

`p = 786433 = 3·2^18+1`, `m = 3`, seed `1347112276`, engine `f4_fp_tower`
unless the row says otherwise. Every value here is `[pcc:unverified]`.

`D` = `solving_degree_max`, the highest degree at which a step produced a new
basis element (`src/cryptanalysis/f4_fp_tower_radix.rs:1878`). `reach` =
`degree_reached`, the highest degree *processed*, productive or not.
`cols` = `max_cols`; `c2sol` = `max_cols_to_solution`, the widest matrix up to
and including the last productive step.

## A. The ladder, by kind of draw

| t | kind | engine | D | reach | cols | c2sol | steps | s2sol | basis | `planted_ok` | `timed_out` | wall s |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---|---|---:|
| 2 | refutation | `f4_fp` | 5 | 5 | 368 | 368 | 11 | 11 | 1 | — | false | 0.0 |
| 3 | refutation | `f4_fp` | 6 | 6 | 3285 | 3285 | 17 | 17 | 1 | — | false | 0.1 |
| 4 | refutation | `f4_fp` | 6 | 6 | 12314 | 12314 | 19 | 19 | 1 | — | false | 2.3 |
| 4 | refutation | `f4_fp_tower` | 6 | 6 | 5019 | 5019 | 18 | 18 | 1 | — | false | 2.6 |
| 5 | refutation | `f4_fp_tower` | 7 | 7 | 31397 | 31397 | 24 | 24 | 1 | — | false | 255.5 |
| 5 | consistent | `f4_fp_tower` | 7 | 8 | 35617 | 31397 | 31 | 24 | 18 | — | false | 268.8 |
| 6 | *unresolved* | `f4_fp_tower` | ≥7 | ≥7 | ≥104600 | — | 24 | — | — | — | **true** | 2577.9 |
| 6 | refutation | `f4_fp_tower` | 7 | 7 | 106288 | 106288 | 28 | 28 | 1 | — | false | 8751.1 |
| 6 | **planted** | `f4_fp_tower` | **7** | 8 | 172401 | 106288 | 35 | 28 | 21 | **true** | false | 8317.8 |
| 7 | *unresolved* | `f4_fp_tower` | ≥7 | ≥7 | ≥99276 | — | 21 | — | — | — | **true** | 203.7 |

The bold row is this study. The *unresolved* rows were stopped at the
`--max-nnz` guard: they certified nothing about satisfiability, and their
degrees are lower bounds, not measurements. `t = 2, 3, 4` have refutation
draws only, so the two kinds are compared at `t = 5` and `t = 6` alone.

## B. The two draws at the same height, side by side

Same tower, same curve, same seed, same binary; the target alone differs.

| | refutation (PR #8490) | planted (this study) |
|---|---:|---:|
| `inconsistent` | true | **false** |
| `basis_len` | 1 (the certificate `{1}`) | **21** |
| `planted_ok` | `None` — nothing checked | **true** |
| `zero_dim` | true | true |
| `timed_out` | false | false |
| `solving_degree_max` | 7 | **7** |
| `degree_reached` | 7 | 8 |
| `last_productive_degree` | 4 | 4 |
| `steps` | 28 | 35 |
| `steps_to_solution` | 28 | **28** |
| `max_cols` | 106288 | 172401 |
| `max_cols_to_solution` | 106288 | **106288** |
| `max_rows` | 141593 | 263183 |
| `max_nnz` | 2344240049 | 2786632365 |
| `muladds` | — | 89952874432107 |
| peak traced memory | 12699 MB | 12932 MB |
| wall | 8751.1 s | 8317.8 s |

Three quantities agree exactly across the two kinds: the degree (7), the step
at which the last productive reduction happened (28), and the width at that
step (106288). The same three agree at `t = 5`: 7, step 24, 31397 columns.

## C. Where the time and the width go, planted t = 6

35 steps, 8317.7 s traced.

| phase | steps | wall s | share | widest matrix | peak nnz |
|---|---:|---:|---:|---:|---:|
| through the last productive step | 1–28 | 8032.7 | 96.6% | 106288 | 2344240146 |
| confirmation (no new basis element) | 29–35 | 285.0 | 3.4% | **172401** | **2786632365** |

The widest matrix and the largest nonzero count of the entire run are both in
the confirmation sweep, after the basis was already complete — but that sweep
is 3.4% of the time. Width and cost do not track each other here.

The five costliest steps:

| step | degree | cols | nnz | wall s | traced memory |
|---:|---:|---:|---:|---:|---:|
| 26 | 7 | 106288 | 2344240146 | 3148.5 | 12699 MB |
| 25 | 7 | 105985 | 1151994807 | 1196.3 | 11892 MB |
| 24 | 7 | 104600 | 987620893 | 1043.6 | 10925 MB |
| 23 | 7 | 98183 | 853091800 | 1003.6 | 9281 MB |
| 27 | 6 | 48633 | 897039417 | 762.8 | 12699 MB |

## D. Step-by-step agreement with the refutation draw

Per-step nonzero counts, this run against the merged refutation run, at the
steps both reached. The two systems differ only in the target's contribution.

| step | refutation nnz | planted nnz | difference |
|---:|---:|---:|---:|
| 18 | 9274253 | 9274251 | −2 |
| 22 | 573812533 | 573812466 | −67 |
| 24 | 987620989 | 987620893 | −96 |
| 25 | 1151994926 | 1151994807 | −119 |
| 26 | 2344240049 | 2344240146 | +97 |

## E. Caps and headroom

| | PR #8443 (censored) | PR #8490 (refutation) | this study |
|---|---:|---:|---:|
| `ulimit -v` | 13500000 KB | 14500000 KB | **15000000 KB** |
| i.e. | 12.87 GiB | 13.83 GiB | **14.31 GiB** |
| `--max-nnz` | 2e9 | 4e9 | **6e9** |
| `--budget` | 10800 s | 18000 s | **36000 s** |
| peak traced memory | 9498 MB | 12699 MB | 12932 MB |
| peak nnz | 987620989 (at the guard) | 2344240049 | 2786632365 |
| outcome | stopped at `--max-nnz` | terminated | terminated |

The run used 12932 MB of a 14648 MB cap (88%) and 2.79e9 of a 6e9 nonzero
guard (46%). Neither cap bound. The `--max-nnz` raise to 6e9 turned out not to
be needed — 4e9 would have sufficed — but that was not knowable in advance, and
the pre-registered spec is reported as it was run.

## F. Ladder controls in the same run

`m = 2` ladder cells, written by the same invocation. They are a different
system and are not part of the ladder above; `planted_ok: true` on all eight.

| t | g | D | reach | cols | basis | wall s |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 1 | 4 | 5 | 152 | 7 | 0.026 |
| 4 | 2 | 4 | 5 | 201 | 8 | 0.027 |
| 4 | 4 | 4 | 5 | 157 | 8 | 0.027 |
| 4 | 8 | 3 | 4 | 130 | 8 | 0.010 |
| 6 | 1 | 5 | 5 | 1231 | 11 | 0.202 |
| 6 | 2 | 4 | 5 | 1563 | 12 | 0.229 |
| 6 | 4 | 4 | 5 | 1432 | 12 | 0.197 |
| 6 | 8 | 4 | 5 | 1067 | 12 | 0.152 |
