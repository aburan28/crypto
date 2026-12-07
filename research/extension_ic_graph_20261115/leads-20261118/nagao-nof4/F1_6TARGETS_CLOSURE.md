# REDTEAM F1 closure: the 6-of-236 non-canonical-mask targets

Cube-root goal 2a sub-item. Every quantitative statement is `[pcc:unverified]`,
cited from in-Git run data (`runs/analysis.json`, `runs/results.tsv`,
`runs/controls.kv`); the raw per-replay det files are in S3 by hash and the
manifest only is in Git (no AWS in this environment), so the aggregate gate
records below are the evidence.

## The flag

REDTEAM F1 flagged that 6 of the 236 nagao-nof4 targets "certified a live-row
set other than the dev mask" (`97 of 125 rows live, ranks [3,17,27,23,18,9]`).
The six, from `runs/analysis.json` `span_check.targets_mask_not_registered` and
the `mask_ok=0` rows of `runs/results.tsv`:

| target | mask_ok | span_redos | rank_redos | nagao_A | nagao_B | nagao_C |
|:--|:--:|:--:|:--:|--:|--:|--:|
| heldout-1009 t0021 | 0 | 0 | 1 | 248829929670 | 254575151446 | 234687903734 |
| ladder-383 t0013 | 0 | 0 | 5 | 202551553026 | 208190780068 | 191029842166 |
| ladder-1009 t0016 | 0 | 0 | 0 | 1497062654608 | 1497022036512 | 1497022018208 |
| ladder-661 t0018 | 0 | 0 | 0 | 492563815174 | 482226292118 | 482224206614 |
| ladder-1009 t0019 | 0 | 0 | 6 | 745715578262 | 760572621214 | 703956092326 |
| ladder-661 t0020 | 0 | 0 | 7 | 486679416324 | 501173576700 | 459160462612 |

## Why it is benign (not a soundness issue)

1. **The dev mask is a per-target performance hint, not a correctness
   assumption.** It predicts which trace rows arm B may skip. A wrong prediction
   costs a redo, never a wrong answer.
2. **`span_redos = 0` on all six (and on all 236; `controls.kv`
   `span_checks_counted=525339`, `analysis.json` `span_check.span_redos=0`).**
   Arm B's span check — the v4 safeguard that reduces random combinations of the
   skipped rows against the pruned reducers — never found a nonzero remainder.
   So arm B's pruned step produced the exact same new polynomials as the full
   step on every target, the six included.
3. **Where the mask under-predicted the rank, the rank-redo fallback fired**
   (`rank_redos` 1–7 on four of the six) and redid the step with every trace
   row, as the protocol requires; `analysis.json` records all 724 rank redos
   reached the recorded rank.
4. **`gates=pass` (`controls.kv`):** the IDENT and HASH gates — 27 det keys and
   per-replay basis hashes equal across arms A, B, C — passed globally, so the
   certified bases are identical across arms on all targets.
5. **Arm C, the adopted primary (the merged R_nagao result), uses no mask at
   all**, so it is untouched by the discrepancy; `nagao_C < nagao_A` on all six.

## Conclusion

F1 is a benign performance artifact of arm B's pre-registered dev mask, fully
guarded by the span check (0 violations) and the rank-redo fallback, and it does
not touch arm C or the landed R_nagao result. No change to the merged result
follows. For any future mask-based arm, the mask should be treated as a hint
and either widened or re-derived per target; arm C needs none. `[pcc:unverified]`

Residual (unchanged): a per-target inspection of the six certified live-row sets
against the dev mask needs the raw det files in S3 (no AWS here); the aggregate
gate records above settle the soundness question without them.
