# PKM `m = 3` `fp20` Kummer `t = 6`, re-run with more memory: **it terminates at `D = 7`**

**Status:** complete. The cell terminated; the merged censored bound resolves.
**Owner request, verbatim:** "run t=6 again with more memory".
**Tracking:** `docs/ACTIVE.md` (bottom of Active items) · PR #8490.
**Predecessor:** `research/pkm_tower_t6t7_fp20_20261216/` (PR #8443, merged),
where this cell was censored at `D >= 7`. **That cell is not replaced**; it
stands as recorded. This is a new, differently-specified cell.

Every figure `[pcc:unverified]`. Stage diagnostic of the solver axis only: no
`S`, no pipeline price, no claim against matched Pollard rho.

## 1. Result

| field | value |
|---|---|
| `timed_out` | **false** |
| `solving_degree_max` | **7** |
| `degree_reached` | 7 |
| `last_productive_degree` | 4 |
| `basis_len` | **1** |
| `inconsistent` | **true** |
| `zero_dim` | true |
| steps | 28 |
| `max_cols` / `max_rows` / `cols_to_solution` | 106288 / 141593 / 106288 |
| wall | 8750.96 s (2.43 h), budget 18000 s |
| peak trace memory | 12699 MB, cap 14164 MB |

The basis reduced to `{1}`: F4 proved this instance **inconsistent** and
halted of its own accord `[pcc:unverified]`. Nothing stopped it - not the nonzero guard, not the
address-space cap, not the budget. So `D(t = 6) = 7` is a **measured
terminating solving degree**, and the merged cell's `D >= 7` resolves to
exactly 7 for this instance.

## 2. Why memory alone would not have done it

The merged run stopped at **`--max-nnz`** holding only 9.19 GB of a 12.87 GB
cap. The cap was never reached, so raising it alone would have reproduced the
identical stop at the identical step. Both knobs moved:

| | merged run | this run |
|---|---|---|
| `ulimit -v` | 12.87 GiB | 13.83 GiB |
| `--max-nnz` | 2.0e9 | 4.0e9 |
| `--budget` | 10800 s | 18000 s |

**Step 26 alone held 2,344,240,049 nonzeros - 1.17x the merged run's guard.**
That step could not have run at all under the old setting, and it is the step
that carried the computation into its endgame. Lifting the guard, not the
memory, is what unblocked this.

## 3. The ladder, and the pre-registered prediction

The prediction fixed before the run (PR #8490 body, and §2 of the
predecessor) was `D_obs = 4 + ceil(t/2)`, which predicts **exactly 7 at
`t = 6`**. **Measured: 7. The prediction is confirmed at this height**
`[pcc:unverified]`.

| `t` | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|
| `D_obs` | 5 | 6 | 6 | 7 | **7** | `>= 7` (censored) |
| fit `4 + ceil(t/2)` | 5 | 6 | 6 | 7 | **7** | 8 |

The fit now reproduces **every terminating cell measured on this arm**. Its
next discriminating prediction is **8 at `t = 7`**, which remains untested:
that cell censored at `D >= 7`, and `>= 7` does not separate 7 from 8.

Note what the ladder does between `t = 5` and `t = 6`: it **does not rise**.
The degree is 7 at both. That is what the fit says should happen (it steps
every second height), and it is the first time that flat segment has been
observed rather than assumed.

## 4. What this cell does **not** establish

- **It is a refutation, not a solve.** `inconsistent: true` means this draw had
  no solution and F4 proved it `[pcc:unverified]`. At `t = 5` the
  predecessor ran both a
  consistent solve and a refutation and got `D = 7` from each, which closed
  the satisfiability confound at that height. **At `t = 6` only the refutation
  draw exists.** A consistent draw at `t = 6` is the measurement that would
  close it here, and it has not been run.
- **One draw.** `--random 1`. No spread is claimed.
- **It says nothing about `t = 7`**, which is where the fit next makes a
  falsifiable call.
- It is not a claim against matched Pollard rho, and the ladder stays
  **arm-specific**: the Dec-14 symmetric arm reads `D = 6` at the same
  `(p, m, t = 5)` where this Kummer arm reads 7.

## 5. Corrections to my own earlier reporting

Both of these are errors in merged PR #8443 and in the body of PR #8490, and
are corrected here rather than left standing.

1. **The `--verify` pass was vacuous.** I reported "`--verify` passed
   (`planted_violations: 0`)" as integrity evidence for these cells. With
   `--planted 0` **no planted instance exists**, so `planted_violations: 0` is
   trivially true and establishes nothing; the row's `planted_ok: None`
   confirms no planted check ran. The real integrity evidence for this cell is
   different and is stated in §6.
2. **The trace-to-RSS ratio was not measured "at the same instant".** The
   quoted 1.26 compared step 22's trace figure with an RSS sample taken during
   step 23. Peak to peak the clean reading is **trace 9498 MB against max
   observed RSS 9195 MB, a ratio of 0.97**: the counter does not undercount.
   The conclusion stands; the number did not.

A third item is a miss in this study's own pre-registration, recorded in §7.

## 6. What actually evidences this cell

- **Deterministic reproduction of the merged run.** Same seed, same binary
  (release build of 2026-12-15T23:24:55Z). Step 18 reported nnz 9,274,253 and
  step 22 nnz 573,812,533, **identical** to the merged run's, diverging only
  where the guards differ. The two runs are the same instance, which is what
  licenses saying this resolves that cell's bound.
- **An inconsistency certificate.** `basis_len: 1` is the Gröbner basis
  `{1}`, a self-contained witness that 1 lies in the ideal.
- **Termination under no binding constraint.** 8750.96 s against an 18000 s
  budget, 12699 MB against a 14164 MB cap, and nnz below the 4e9 guard.

## 7. The pre-registered sizing was wrong, and is recorded as wrong

§2 of the PR body predicted a ceiling near **1.2-1.5e9 nonzeros**, from a
measured 9.9-13.1 bytes per nonzero, and concluded termination was
**unlikely**. The run reached **2.34e9 nonzeros at 12699 MB**, about **5.4
bytes per nonzero**, and terminated.

The estimate was taken from peak memory at smaller matrices, where fixed
overhead dominates the per-nonzero cost, so it overstated the marginal cost by
roughly twofold and the ceiling by roughly the same. The pessimistic forecast
is left in the record exactly as written; it was wrong, and the run is the
measurement that says so.

## 8. Cost, and an operational finding

2.43 h of compute at about 3.6 cores. Two things are worth recording for
whoever runs the next cell here:

- **Step cost escalates steeply near the end**: step 25 took 21.8 min, step 26
  took 55 min, and step 27 then collapsed to degree 6 and step 28 to degree 4
  as the computation converged.
- **The container is suspended whenever the session is idle.** Measured: 30
  minutes of idle wall time advanced the run by 59 seconds, while 570 seconds
  of held foreground advanced it by 594 seconds. A long cell therefore needs
  the session held active, and an earlier idle gap caused this run to be
  reclaimed and restarted from scratch rather than resumed.

## 9. The measurement that should come next

A **consistent (solvable) draw at `t = 6`**, to close the satisfiability
confound that §4 leaves open, at a cost of roughly another 2.4 h. After that,
`t = 7`, where the fit predicts 8 and can be falsified - but on the merged
evidence that cell needs materially more memory than this host has.
