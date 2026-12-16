# Spec A rows: 18 (10 f4, 8 dreg)

primes: [786433]; m: [3]; kinds: ['kummer']

## Observed arm: terminating solving degree and Macaulay shape

| engine | t | N | vars | eqs | D_obs | D_reached | D_lastprod | max_rows | max_cols | cols_to_sol | steps | basis | ms | sat | censored |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| f4_fp | 2 | 6 | 7 | 8 | 5 | 5 | 2 | 329 | 368 | 368 | 11 | 1 | 7 | refutation | no |
| f4_fp | 2 | 6 | 7 | 8 | 5 | 5 | 2 | 329 | 368 | 368 | 11 | 1 | 6 | refutation | no |
| f4_fp | 3 | 9 | 10 | 11 | 6 | 6 | 3 | 4149 | 3285 | 3285 | 17 | 1 | 121 | refutation | no |
| f4_fp | 3 | 9 | 10 | 11 | 6 | 6 | 3 | 4149 | 3285 | 3285 | 17 | 1 | 107 | refutation | no |
| f4_fp | 4 | 12 | 13 | 14 | 6 | 6 | 2 | 12896 | 12314 | 12314 | 19 | 1 | 2311 | refutation | no |
| f4_fp | 4 | 12 | 13 | 14 | 6 | 6 | 2 | 12896 | 12314 | 12314 | 19 | 1 | 2299 | refutation | no |
| f4_fp_tower | 4 | 12 | 13 | 14 | 6 | 6 | 2 | 5601 | 5019 | 5019 | 18 | 1 | 2617 | refutation | no |
| f4_fp_tower | 5 | 15 | 16 | 17 | 7 | 8 | 2 | 52129 | 35617 | 31397 | 31 | 18 | 268783 | solve | no |
| f4_fp_tower | 5 | 15 | 16 | 17 | 7 | 7 | 2 | 52129 | 31397 | 31397 | 24 | 1 | 255433 | refutation | no |
| f4_fp_tower | 5 | 15 | 16 | 17 | 7 | 8 | 2 | 52129 | 35617 | 31397 | 31 | 18 | 302954 | solve | no |

## Bound arm (--engine dreg): Hilbert function, D_reg, syzygy first fall degree

| t | N | D_reg | reached | ffd_syz^K | ffd_syz^K+ | HF(d) | censored |
|---|---|---|---|---|---|---|---|
| 2 | 6 | none | 14 | 4 | 4 | 1, 7, 22, 41, 50, 43 … (flat at 24) | no |
| 2 | 6 | none | 14 | 4 | 4 | 1, 7, 22, 41, 50, 43 … (flat at 24) | no |
| 3 | 9 | none | 14 | 4 | 4 | 1, 10, 46, 129, 246, 338 … (flat at 192) | no |
| 3 | 9 | none | 14 | 4 | 4 | 1, 10, 46, 129, 246, 338 … (flat at 192) | no |
| 4 | 12 | none | 14 | 4 | 4 | 1, 13, 79, 298, 781, 1509 … (settling at 1536) | no |
| 4 | 12 | none | 14 | 4 | 4 | 1, 13, 79, 298, 781, 1509 … (settling at 1536) | no |
| 5 | 15 | >14 | 14 | 4 | 4 | 1, 16, 121, 575, 1925, 4825 … (still falling at the cutoff (13937 > 12821 > 12406)) | D_reg censored at d=14 |
| 5 | 15 | >14 | 14 | 4 | 4 | 1, 16, 121, 575, 1925, 4825 … (still falling at the cutoff (13937 > 12821 > 12406)) | D_reg censored at d=14 |

`D_reg = none` is reported **only** where the Hilbert function has gone flat at a positive value: that is positive-dimensionality at infinity, so no degree of regularity exists and the governing bound is the syzygy first fall degree. Where `HF` is still *falling* at the `--hky-cmax` cutoff, nothing is concluded: the cell is reported as `D_reg > reached`, a bound.

## Paired read-out (Spec A Axis 1)

| t | D_obs | ffd_syz^K | D_reg | D_obs − ffd | reads as |
|---|---|---|---|---|---|
| 2 | 5 | 4 | none | 1 | 1 above the first fall degree -> not pinned at the bound |
| 3 | 6 | 4 | none | 2 | 2 above the first fall degree -> not pinned at the bound |
| 4 | 6 | 4 | none | 2 | 2 above the first fall degree -> not pinned at the bound |
| 5 | 7 | 4 | >14 | 3 | 3 above the first fall degree -> not pinned at the bound |

A gap above the first fall degree is **not** by itself an implementation gap: F4 is expected to terminate at or above the first fall degree. It rules out the 'already pinned at the governing bound' branch of Spec A's fork, which is the branch that would make the wall fundamental for this formulation. With no `D_reg` at `m = 3` there is no upper bound to compare against, so neither branch is established by Axis 1 alone.
