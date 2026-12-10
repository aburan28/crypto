# Exponent ladder on the combined recipe — verdict of record (2026-12-09)

Cube-root goal 3's exponent-ladder round (`../AMENDMENT.md`, frozen 2026-12-08
before any combined-recipe ladder measurement exists; conductor T-65). The
combined recipe's constants were measured (PR #7333: R_relations 0.918377
REDUCES, R_linear_algebra 0.436414 MATERIAL-REDUCTION, E2E 0.912887); this
round measures its exponents. Harness: OpenCode. Every number here is
`[pcc:unverified]`; no pcc claim is registered. This is a measurement, not an
improvement: it changes no algorithm and no output.

## Question

PROTOCOL.md §1: the cube-root target is "an algorithm in which no phase grows
more steeply than `l^(1/3)`." The frozen ladder (ladder/runs/) measured the
phase exponents through quadtab — before C1/C2/C3: relations 0.258, linear
algebra 0.423 bitop [0.367, 0.481] / 0.379 width-normalized [0.323, 0.437],
descent flat. C2 measured linear-algebra cost at one size (0.436x).

**The core question: did C2 (W8) bring the LA phase's exponent under 1/3?**
Both readings of amendment 1 are reported, as the frozen protocol requires:
the bitop exponent (primary) and the width-normalized `~norm` exponent
(sensitivity).

## Method

This archive studies a weak cover over an extension field. Its four base
primes are 383, 661, 1009 and 1511. It supplies no S59 prime-field runtime.

The combined tree (frozen chainB + patch_w8.py + patch_sharedbfast.py; C1/STICK
already in chainB) and the frozen ladder instrument (`../build/patch_ladder.py`'s
two substitutions on the w8 bin copy; flags STICK=1 W8=1 SHAREDBFAST=1; the
FROZEN build, no `--features counted`, matching build_combined.sh and
ladder/build/build.sh). The frozen ladder design: fresh public targets at the
four rank-ready sizes p = 383, 661, 1009, 1511, 24 indices each (96 runs), the
prepare driver, the counted phases. Nonce: drand round 6694948 (the identical
targets to the original ladder). One run process at a time, local, non-isolated
host — counted bitops are the metric; CPU times are indicative only.

The fit is the frozen `analyze.py` (bitop primary) and amendment 1's
`analyze_a1.py` (width-normalized sensitivity), both reported as amendment 1 §2
requires.

## Controls

| Control | Result |
|---|---|
| PC: at p = 1009, the ladder binary reproduces the combined run's X arm (cb-run3/out/t0000) on every phase, b_count, rank, and the dexact + quotient bytes | pass (`pc-control.txt`, `controls.kv`) |
| Rows | 96 of 96 run. Every target exited 0 and reached rank at every size; no failures. |

## Result — exponents in l (both readings)

Each is the least-squares slope of ln(mean cost) on ln(mean l) over the four
sizes, with a stratified bootstrap 95% interval.

| Phase | bitop α [pcc:unverified] | 95% | vs 1/3 | width-normalized α [pcc:unverified] | 95% | vs 1/3 |
|---|---:|---|---|---:|---|---|
| relations | 0.269 | 0.260–0.278 | BELOW | 0.225 | 0.216–0.235 | BELOW |
| **linear algebra (α\*)** | **0.441** | 0.336–0.520 | **ABOVE** | **0.397** | 0.292–0.477 | **CONSISTENT** |
| factor base | 0.232 | 0.230–0.234 | BELOW | 0.188 | 0.186–0.190 | BELOW |
| descent | 0.034 | −0.002–0.070 | BELOW | −0.010 | −0.045–0.027 | BELOW |
| front (non-descent) | 0.280 | 0.267–0.296 | BELOW | 0.236 | 0.223–0.252 | BELOW |
| total | 0.119 | 0.096–0.144 | BELOW | 0.075 | 0.052–0.100 | BELOW |

`alpha_star_phase = linear_algebra` in both readings. Top-pair local slopes
(p1009 → p1511, bitop): relations 0.307, linear algebra 0.756, front 0.344,
total 0.225.

## Per size (amendment 1: rho priced at each size's width)

| p | bits(p) | mean l [pcc:unverified] | mean total [pcc:unverified] | relations share | LA share | descent share | distance to rho, registered [pcc:unverified] | distance to rho, width-priced [pcc:unverified] | mean CPU s |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 383 | 9 | 7.89e14 | 1.37e12 | 15.3% | 0.48% | 84.2% | 0.1616 | 0.1964 | 5.2 |
| 661 | 10 | 2.09e16 | 1.87e12 | 26.5% | 1.06% | 72.4% | 0.0429 | 0.0429 | 8.8 |
| 1009 | 10 | 2.64e17 | 2.24e12 | 41.5% | 2.06% | 56.4% | 0.0145 | 0.0145 | 15.3 |
| 1511 | 11 | 2.98e18 | 3.86e12 | 50.7% | 7.44% | 41.8% | 0.0074 | 0.0062 | 28.1 |

Both distances are lower bounds (§5a gaps open; no ranking). The descent here
is the prepare driver's base descent, not the L1+C1 descent.

## Answer to the core question

**The four-size study did not establish a linear-algebra slope below 1/3.**
The primary fit was 0.441 [0.336, 0.520], with its lower limit just above
1/3. The width-normalized fit was 0.397 [0.292, 0.477], which includes 1/3.
The original ladder gave 0.423 [0.367, 0.481] and 0.379 [0.323, 0.437]
under the same readings. Pairing all 96 targets by size, index, subgroup order
and target hash gives a combined-minus-original slope difference of +0.017894
(95% interval −0.031431 to +0.039903). The same within-size resamples were
used for both arms in 20,000 replicates (seed 20261208). The width adjustment
cancels in the paired difference. The interval includes zero. Equivalence
would require a specified tolerance. This comparison covers all changes
between the combined and original configurations. [Reproduce the fits](../verify_archived_slopes.py) [pcc:unverified]

## Cube-root status

- Linear algebra had the largest fitted slope among the four phases, and is
  the only phase whose primary interval lies above 1/3 on this ladder.
- **But the total is below l^(1/3) over the measured range** (383–1511): total
  exponent 0.119 bitop / 0.075 width-normalized. Descent is essentially FLAT
  (0.034, CI through 0) and its share falls (84.2% at p383 → 41.8% at
  p1511); relations is 0.269; LA's share is small (0.48% → 7.44%). The flat
  descent + sub-1/3 relations dominate the total.
- The lower bound on fully charged candidate cost divided by the registered
  rho model falls from 0.1616 to 0.0074. Both values are below one. The
  unpriced costs can move the full ratio above one, so the cost ranking and
  any speedup remain undetermined.

## Limits of extrapolation

Linear algebra's cost share rose from 0.48% to 7.44% across the four sizes.
At the largest size, relations accounted for 50.7% and base descent for
41.8%. These are observed shares. Four sizes on one curve family do not
determine which phase will dominate at larger sizes. [pcc:unverified]

## Deviations and gaps

1. The runner's `phases()` had a dropped close paren (copied from run.sh), so
   the first `results.tsv` extraction misaligned every row (the cpu value in the
   b_count column; the first analysis counted all 96 as failures). The 96
   prepare runs themselves completed and their outputs are valid. Fixed the
   runner's `phases()`; re-extracted `results.tsv` from the valid run outputs
   with `../reextract_results.py` (the runner's exact logic, checked field for
   field); re-ran both analyses. The buggy extraction is preserved at
   `results.buggy-extraction.tsv`.
2. Raw outputs are LOCAL in ephemeral scratch. Their SHA-256 list is
   `RAW.sha256.part00..01`; `cat` them in order, and the result hashes to
   `RAW.sha256.sha256`. AWS is not available to this lane, so there is no S3
   custody and no `bench.record/v1`. The public targets are regenerable from
   `nonce.txt` (drand round 6694948) + the generator (`gen_provenance.txt`).
3. The descent measured is the prepare driver's base descent, not the L1+C1
   descent.
4. CPU times are indicative: the host was shared.
5. PR #7392 (the round-opened PR: amendment + instrument + runner) was merged
   by the owner at the round-opened head; the record + verdict + the runner fix
   land via this follow-up PR.
