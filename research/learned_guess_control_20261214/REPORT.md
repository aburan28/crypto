# Learned choice of the variable to guess: the learnability control

**Date:** 2026-12-16. Branch `opencode/learned-guess-control-20261214`, PR #8345.
Protocol: [`PROTOCOL.md`](PROTOCOL.md); seeds: [`seed-manifest.json`](seed-manifest.json),
both frozen before any run. Cell: the four-term closure system at `n = 11`,
`ell = 5` (42 unknowns, 33 equations). Every number is the author's own
`[pcc:unverified]`.

## Result

**The planted control fails, so by the protocol's own rule the question
"learnable at this scale" is not answered.** Two things were learned anyway:
in this cell a fixed variable is always the cheapest to guess, and guessing
at all costs more than not guessing. [pcc:unverified]

| Arm | Result on the 8 held-out draws |
|:--|:--|
| P: planted signal | **fails.** The pipeline must pick the planted variable on at least 7 of 8 draws; it picked it on 3 |
| N: shuffled-label null | passes. The refitted model beat the random arm on 3 of 8 draws (p = 0.61) |
| L: learned model against R: random | the learned model is cheaper on 8 of 8 (p = 0.0039) |
| L against the hand-made rule | the learned model is cheaper on 8 of 8 (p = 0.0039) |
| No guess | cheaper than every guessing arm on every draw |

Costs are the solver's charged cost for the draw, summed over the values of
the guessed variable.

## The held-out table

Cost per draw, in the solver's counted unit.

| held-out draw | none | learned | pick | hand S | raw v4 | random (mean) | oracle |
|---:|---:|---:|---|---:|---:|---:|---:|
| 584 | 7292448 | 9945163 | v31 | 13644449 | 13566420 | 13307044 | 9945163 |
| 588 | 7345339 | 9937918 | v31 | 13699837 | 13777676 | 13327424 | 9937918 |
| 633 | 7327602 | 9931935 | v31 | 13630897 | 13565466 | 13285102 | 9931935 |
| 788 | 7316048 | 9938422 | v31 | 13651325 | 13723970 | 13326667 | 9938422 |
| 1023 | 7361092 | 9959839 | v31 | 13676463 | 13692966 | 13348546 | 9959839 |
| 1056 | 8047351 | 14548661 | v31 | 14731904 | 14805628 | 14793602 | 13444180 |
| 1150 | 7429825 | 10003031 | v31 | 13606259 | 13712910 | 13389137 | 10003031 |
| 1295 | 7379736 | 9972116 | v31 | 13624590 | 13632158 | 13322604 | 9972116 |

- The learned model picks the same variable, `v31`, on all 8 held-out draws,
  and on 11 of 12 training draws. On 7 of the 8 held-out draws that pick is
  the oracle's pick. So the model has learned a fixed ranking of the
  variables, not a per-draw signal.
- The hand-made rule (guess a coordinate of a pair sum) costs about 1.9 times
  no guess; the learned pick about 1.35 times; the random mean about 1.8 times.

## Reading

- The protocol treats the planted control as the test of whether the
  pipeline can detect a signal at all. It cannot: the features it uses do not
  separate the planted variable. A positive result against random is
  therefore not evidence that the pipeline can learn from draws.
- The advantage over random is real against the shuffled-label null and has a
  simple explanation: one variable is systematically cheaper to guess in this
  cell. That is a property of the system, and a fixed rule "guess `v31`"
  would score the same without any training.
- In this cell, guessing raises the solver's cost. The earlier SAT-guided
  experiment (PR #8437) found that guessing lowers the prime-field engine's
  cost by 15 to 1,000 times; here, on a binary closure system with a
  different solver, it does not. The two results concern different solvers
  and systems and are not in conflict.

This is one cell at toy size with 8 held-out draws. It says nothing about
other cells or sizes.

## What changed during the run

- The example committed with the protocol did not compile (one line); fixed.
- The run script looked up the shuffle seed under a key that the seed
  manifest does not use (`shuffle_seed_u64_hex` against `seed_u64_hex`), so
  the scoring step failed silently in the chain. The script was corrected
  and the scoring step run on its own; the seed value it used is the one
  frozen in the manifest (`97bfda3ecf7865d7`).
- The replay check passed before anything was measured: draws 0 to 143 of the
  generator are identical to the committed file
  `research/dreg_closure_driver_20261016/draws/m4-11-5.jsonl`.

## Files

- `examples/dreg_guess_learn.rs`: features, linear fit, arms and scoring
  (SHA-256 `560927ba43fd641f`…).
- `rows.jsonl`: 780 rows, one per (draw, candidate variable).
- `draws/`: the replay record, the continuation of the generator's stream,
  and the train and held-out splits.
- `score-output.txt`: the scorer's output, including the standardised
  weights of the fitted model.

## Not done

- Other cells and sizes; a model with other features; a positive control
  the pipeline can pass.
- No benchmark record (this host has no cloud credentials); no comparison
  with Pollard rho (the protocol does not ask for one).
