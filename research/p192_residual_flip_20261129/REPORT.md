# P-192 quartic residual-flip collector

The frozen residual-flip schedule completed and gave **zero fixed-base relations**. It forces two elliptic residual columns to cancel between a pair of quartic line sections, but each of its 1,823 distinct signed rows introduces two new private off-base columns. Exact rank is 1,823 on those rows and zero on the fixed base. No linear solve, target descent or target-log verification was reached.

## Construction and checks

For a complete line section `A+B+R+S` on `C: v^4=x^3-3x+b`, take the deck-flipped point `tau(S)=(x_S,-v_S)` and form the line through `R,tau(S)`. If its remaining two intersections `U,V` are rational and distinct, its elliptic projection has the same images for `S` and `tau(S)`. Subtracting the two projected zero sums gives the signed equation `A+B-U-V=O`. The script checks both quartic sections, both elliptic zero sums, and this final signed point equation for every accepted row. These are producer-side arithmetic checks, not an independent verifier or a recovered target scalar. [pcc:unverified]

| Frozen P-192 measure | Result |
|---|---:|
| Input abscissae / seed-pair tests | 10,000 / 10,000 |
| Fixed projected factor-base columns | 4,946 |
| Original complete sections / distinct rows | 4,910 / 3,664 |
| Alternate-line candidates / complete alternate sections | 3,664 / 1,823 |
| Distinct nonzero signed two-line rows / exact rank mod `r` | 1,823 / 1,823 |
| Signed point equations checked | 1,823 |
| Off-base columns / private off-base columns | 3,646 / 3,646 |
| Rows with a private off-base column | 1,823 |
| Fixed-base closed rows / closed rank | 0 / 0 |
| `closed_rank + 1 >= 4,946` necessary gate | false |
| Linear solve / target descent / final target-log check | not reached / not reached / not reached |

The 4,910 original sections, 1,246 duplicate projected rows and 3,664 distinct original rows exactly match the [previous frozen secant sweep](../p192_bielliptic_line_sweep_20261128/REPORT.md). The new second line has a split rate of 1,823/3,664 for this schedule. That is a *valid-row* rate, not a closed-relation rate. Its two fresh columns per row give the residual matrix full row rank and no cancellation path to factor-base equations. The projected lines are also ordinary elliptic square-parabola relations, so this construction does not show a cover-specific attack advantage. [pcc:unverified]

## Reproduction and cost boundary

Run from the repository root:

```sh
python3 research/p192_residual_flip_20261129/screen.py
```

The standard-library Python source SHA-256 is `af1bd5ef007c295826250f89591a83b912985b81c2b2008166ae80dac728ac7e`. [`RESULTS.json`](RESULTS.json) retains the full integer counts and one local process observation: **3.530824 seconds wall, 16,640 KiB peak RSS**. A prior run before the rank audit reported the same accepted/closed counts and 15,616 KiB peak RSS; wall times are not a controlled performance comparison. `python3 -m py_compile` and a second execution passed. The initial attempt to use `/usr/bin/time` failed because that binary is absent; the source records `perf_counter` and `resource.ru_maxrss` directly.

The observed wall includes factor-base generation, 10,000 candidate tests, line factoring, group checks and sparse rank, with no precomputation excluded by the script. **Complete solving cost is unavailable**, because the fixed-base rank gate failed before linear algebra or individual-log descent. No Pollard-rho ratio, scalar recovery, complexity improvement or general impossibility claim follows from this bounded schedule. A distinct collector needs repeated residual images *and* enough closed independent rows; changing only the choice of the second line did not meet that requirement. [pcc:unverified]

Sources: the [existing factor-base analysis](../p192_bielliptic_line_sweep_20261128/FACTOR_BASE_ANALYSIS.md), [Joux–Vitse's cover and decomposition paper](https://www-fourier.ujf-grenoble.fr/~viva/research/articles/CoverDecomp.pdf), and [Tian's prime-order cover route](https://arxiv.org/abs/2012.07173). Those extension-field attacks obtain their advantage from a smaller field of definition for the destination; this same-field P-192 screen supplies no such bridge.
