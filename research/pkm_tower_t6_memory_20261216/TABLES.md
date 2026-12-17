# Tables: `t = 6` re-run with more memory — **it terminates at `D = 7`**

Every value `[pcc:unverified]`.

## The ladder, all terminating cells plus the one remaining bound

| `t` | `N` | `D_obs` | terminated? | `max_cols` | steps | wall | peak trace mem |
|---|---|---|---|---|---|---|---|
| 2 | 6 | 5 | yes | 368 | — | — | — |
| 3 | 9 | 6 | yes | 3285 | — | — | — |
| 4 | 12 | 6 | yes | 12314 dense / 5019 sparse | — | 2.8 s | 112 MB |
| 5 | 15 | 7 | yes | 35617 | — | ~270-303 s | — |
| 6 | 18 | **7** | **yes** | 106288 | 28 | 8751.0 s | 12699 MB |
| 7 | 21 | `>= 7` | no (`--max-nnz`) | 99276 | 21 | 203.6 s | 2332 MB |
| fit `4 + ceil(t/2)` | | 5, 6, 6, 7, **7**, 8 | | | | | |

The fit reproduces **every terminating cell**. Its next falsifiable call is
**8 at `t = 7`**, still untested.

## The same cell, before and after

| | merged run (PR #8443) | this run |
|---|---|---|
| `ulimit -v` | 12.87 GiB | 13.83 GiB |
| `--max-nnz` | 2.0e9 | 4.0e9 |
| `--budget` | 10800 s | 18000 s |
| steps reached | stopped **in** step 24 | completed **28** |
| `timed_out` | true | **false** |
| `D` | `>= 7` (bound) | **7** (measured) |
| `basis_len` | 11666 | **1** (the basis `{1}`) |
| `inconsistent` | false (not yet detected) | **true** |
| peak trace mem | 9498 MB | 12699 MB |
| wall | 2577.8 s | 8751.0 s |

Same seed, same binary, same instance: step 18 nnz 9,274,253 and step 22 nnz
573,812,533 are identical in both traces.

## Why the guard, not the memory, was the blocker

| step | degree | cols | nnz | ms | trace mem |
|---|---|---|---|---|---|
| 24 | 7 | 104600 | 987,620,989 | — | — |
| 25 | 7 | 105985 | 1,151,994,926 | 1,308,273 | 11898 MB |
| 26 | 7 | 106288 | **2,344,240,049** | 3,320,558 | 12699 MB |
| 27 | 6 | 48633 | 897,039,491 | 761,886 | — |
| 28 | 4 | 5228 | 16,155,380 | 832 | — |

**Step 26 held 1.17x the merged run's `--max-nnz 2000000000`**, so it could
not have run at all under the old setting. Steps 27 and 28 then collapse in
degree and width: that is the computation converging to the basis `{1}`.

Peak memory 12699 MB against a 14164 MB cap, so even at the largest step the
cap had ~10% headroom. Memory was never the blocker; the guard was.

## Sizing: the pre-registered estimate was wrong

| | predicted before the run | measured |
|---|---|---|
| bytes per nonzero | 9.9-13.1 | **~5.4** |
| nonzero ceiling | 1.2-1.5e9 | **2.34e9 reached** |
| outcome | termination "unlikely" | **terminated** |

The estimate came from peak memory at smaller matrices, where fixed overhead
dominates, so it overstated marginal cost roughly twofold.

## Tabulator output: this directory: 1 (1 f4, 0 dreg)

primes: [786433]; m: [3]; kinds: ['kummer']

## Observed arm: terminating solving degree and Macaulay shape

| engine | t | N | vars | eqs | D_obs | D_reached | D_lastprod | max_rows | max_cols | cols_to_sol | steps | basis | ms | sat | censored |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| f4_fp_tower | 6 | 18 | 19 | 20 | 7 | 7 | 4 | 141593 | 106288 | 106288 | 28 | 1 | 8750956 | refutation | no |
