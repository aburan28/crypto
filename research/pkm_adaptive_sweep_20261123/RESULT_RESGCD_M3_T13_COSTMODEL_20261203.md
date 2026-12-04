# resgcd m = 3 at t = 13 under the NTT cost model — result

Follows `RESULT_RESGCD_M3_T12_COSTMODEL_20261130.md`. Every claim is
[pcc:unverified]. Claude Code, local 4-vCPU container, one thread per arm
(five arms in parallel), 16-bit curve `icv1-fp16-t351-d433f24e`, CLI seed
20261400, binary `c5220353`, |V| = 8192 (4156 abscissae), per-call limit
`TIMEOUT=86400` (24 h); no arm was censored (`solver_budget_exceeded` = 0).

## Amendment: 3 trials per arm

At t = 12 each arm ran 10 trials; at t = 13 the slowest arm would have taken
about 36 h at 10. The driver takes `NT` (trial-count override); this run used
`NT=3`. The three targets are the first three of one seeded walk (CLI seed
20261400, the seed used at t = 10…12), the same in every arm, so the arms are
paired target by target. They are three calls from one seeded stream, not
three independently seeded replicates, and reusing the seed of the earlier
rows makes this a continuation of that series, not independent evidence. The
bench row reports totals only (no per-call records, target hashes or replay),
so the spread between the three targets is not measured; the per-call
figures are means over three calls.

## Per-call F_p operations (an inversion counts 32)

| arm | relations | ops / call | tree / call | gcd / call | / classical | / grid |
|---|--:|--:|--:|--:|--:|--:|
| classical (Karatsuba, Euclid) | 3/3 | 2,891,008,373,866 | 374,824,595,835 | 2,456,598,345,343 | 1 | 3.94 |
| NTT, classical gcd | 3/3 | 2,701,063,316,619 | 184,879,538,588 | 2,456,598,345,343 | 0.934 | 3.68 |
| half on Karatsuba | 3/3 | 1,827,413,427,207 | 374,824,595,835 | 1,393,003,398,684 | 0.632 | 2.49 |
| half + NTT | 3/3 | 644,170,434,805 | 184,879,538,588 | 399,705,463,530 | 0.223 | **0.878** |
| grid | 3/3 | 733,477,609,472 | | | | 1 |

Relation counts equal across arms. **Half + NTT resgcd is below the grid at
t = 13: 0.878×.** This is the first measured point where it is.

## Phase ledger and what the counters cover

`solver_ops` is the count `resgcd_m3` returns
(`src/cryptanalysis/ic_framework/pkm_semaev.rs`). It is tree + gcd + a
residual that no counter names; `pkm_resgcd_setup_fp_mults` (building F_V
once) is a separate counter and is not in `solver_ops`. The residual is the
same in all four resgcd arms, because it does not depend on the multiply or
the gcd:

| t | residual / call | step | nontrivial gcds / call |
|--:|--:|--:|--:|
| 11 | 155,469,841 | | 1002 |
| 12 | 2,960,322,701 | 19.0× | 2034 |
| 13 | 59,585,432,687 | 20.1× | 5501.3 |

In the code it is (a) the target-independent S₃ coefficients (12|V|) and the
per-w S₃(w, x_R) coefficients (6|V|), about 0.15M per call, and (b) for each
w whose gcd is nontrivial, reading the roots of G off V[0..=k] by Horner
evaluation ((k+1)·deg G) and testing the candidate pairs (14 per pair). (b)
is almost all of it; the two parts are not counted separately. It is already
inside `solver_ops` (and so inside every resgcd figure above), not an extra
charge. It grows about 20× per t step, faster than either phase, because
deg G plausibly grows like |V|²/p on this 16-bit curve (inferred from
the code; deg G is not recorded); at t = 13 it is 9.3 % of the
half + NTT total, and at larger t on this curve it would become the
dominant term. A future counter should split (b) into root read-off and
pair tests.

The grid row's `solver_ops` is 0 by design: the grid's work is counted on
`pkm_grid_fp_mults_uncharged`. Both columns are this oracle's own counted
F_p multiplications per target; neither is the cost of a complete solve
(relation collection to a recovered logarithm), which was not run.

## Exit code and censoring

Every t = 13 row (and every t = 11, 12 row) has `exit_code = 1`. That is the
expected exit for this probe, not a crash: `--max-trials 3` stops the bench
before a logarithm is recovered, the report says `status: "incomplete"` with
the row `exhausted: true`, and `ic` exits 1 for any status other than
complete (checked on a t = 4 call of the same binary). The driver discarded
stderr at the time, so the t = 13 rows carry no raw stderr or raw bench JSON.
No row was censored: no exit 124 and `solver_budget_exceeded = 0` in all five.

## Wall time is not the ranking

The counted ratio half + NTT / grid is 1,932,511,304,415 / 2,200,432,828,416
= 0.878. The process walls go the other way: 7761 s against 7084 s, 1.096×.
The five arms shared four vCPU and the load changed as arms finished, so the
walls are contention-confounded and are not a matched timing; no
wall-clock ranking is claimed. At the counted ratio, the half + NTT arm's
margin is 267,921,524,001 counted multiplications over the three calls
(89.3G per call).

## Driver change after this run (resume admission)

The driver used for this run skipped any (label, t) already in the output
file, whatever its binary, configuration or exit (a censored or old-binary
row would have been taken as done). It now keys resume on `config_sha256`
(binary hash, label, t, factor base, oracle, trials, seed, timeout, bits)
and skips only a row with `disposition: "measured"`. Censored and failed
rows stay and are retried as a new `attempt`; raw bench JSON and stderr go
to `OUT.raw/`, and the aux seed is recorded (its search runs outside
`wall_s`). The t = 13 rows above were produced before the change and are
left as they are; none of them was resumed.

## Trend, t = 8 … 13

| t | \|V\| | classical | half + NTT | grid | half + NTT / classical | best / grid |
|--:|--:|--:|--:|--:|--:|--:|
| 8 | 256 | 0.127G | 0.127G | 0.0228G | 1.00 | 5.6 |
| 9 | 512 | 0.908G | 0.976G | 0.181G | 1.07 | 5.0 |
| 10 | 1024 | 6.632G | 5.323G | 1.439G | 0.803 | 3.70 |
| 11 | 2048 | 49.411G | 26.778G | 11.483G | 0.542 | 2.33 |
| 12 | 4096 | 374.721G | 130.216G | 91.743G | 0.348 | 1.42 |
| 13 | 8192 | 2891.008G | 644.170G | 733.478G | 0.223 | 0.878 |

Steps t = 12 → 13: classical 7.72×, NTT 7.69×, half on Karatsuba 6.16×,
half + NTT 4.95×, grid 7.99×. The classical Euclid gcd grows 7.95×
(|V|^3 per target), the half + NTT gcd 4.53×, the NTT product tree 4.73×,
the Karatsuba tree 5.98×. The t = 12 extrapolation (about 0.86× the grid)
was close to the measured 0.878×.

## Reading

- Within the m = 3 oracle, half + NTT resgcd now costs less per call than the
  grid on the same three targets. The margin is 12 % on three calls with no
  measured spread; the trend over t = 10 … 13 (3.70, 2.33, 1.42, 0.878)
  points the same way. This is a 16-bit diagnostic: nothing here was run on
  a larger field, and the crossing is not to be carried to M31 or any other
  field. If the ~0.62× step ratio held, t = 14 would be about
  0.54× the grid (extrapolation, not measured; whether |V| = 16384 fits this
  16-bit curve is not checked).
- The lead verdict is unchanged: per target, resgcd costs |V|^{2+o(1)} and
  the grid |V|^3; at the useful size |V| ≈ p^{1/3} both are above rho's
  p^{1/2} for the whole problem. The crossover changes which m = 3 oracle is
  cheaper, by a constant-plus-log factor, not the exponent. It is not an
  improvement over the index-calculus baseline against rho.
- Half-GCD needs the NTT underneath: on Karatsuba it cuts the gcd phase to
  0.567× classical Euclid (0.747× at t = 12), with NTT to 0.163×. The NTT
  multiply alone (classical gcd) saves only the tree, 0.934× overall.
- Wall times (five arms on 4 vCPU, then fewer as arms finished;
  host-dependent, not a ranking): grid 7084 s, half + NTT 7761 s, NTT 23103 s, classical
  27239 s, half on Karatsuba 29831 s.

Data: `t13_m3_costmodel_part_{a,b,c,d,grid}.jsonl`
(a = classical, b = half on Karatsuba, c = half + NTT, d = NTT, grid).
