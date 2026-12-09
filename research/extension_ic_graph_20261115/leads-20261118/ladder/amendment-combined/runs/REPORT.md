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
descent flat. Only C2 (W8, on LA — the binding phase) can change an exponent,
and C2 measured only the LA constant (0.436x), never LA's exponent after W8.

**The core question: did C2 (W8) bring the LA phase's exponent under 1/3?**
Both readings of amendment 1 are reported, as the frozen protocol requires:
the bitop exponent (primary) and the width-normalized `~norm` exponent
(sensitivity).

## Method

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

**No — W8 did not bring the LA exponent under 1/3.** LA is the only phase above
1/3 in the bitop primary reading (0.441, CI lower limit 0.336 — marginal, just
over 0.333) and CONSISTENT with 1/3 in the width-normalized reading (0.397
[0.292, 0.477], the CI straddling 0.333). The exponent is unchanged from the
frozen quadtab ladder within the noise: the original LA was 0.423 [0.367, 0.481]
bitop / 0.379 [0.323, 0.437] width-normalized, and both original point values
lie inside the combined CIs. W8 cut the LA constant (0.436x, the C2 verdict),
not the exponent.

## Cube-root status

- Per the target's definition, **LA is the obstacle**: it grows as l^0.441
  (bitop, ABOVE 1/3) / l^0.397 (width-normalized, CONSISTENT). The recipe is
  not a cube-root algorithm while LA's exponent exceeds 1/3.
- **But the total is below l^(1/3) over the measured range** (383–1511): total
  exponent 0.119 bitop / 0.075 width-normalized. Descent is essentially FLAT
  (0.034, CI through 0) and is the largest share (84.2% at p383 → 41.8% at
  p1511); relations is 0.269; LA's share is small (0.48% → 7.44%). The flat
  descent + sub-1/3 relations dominate the total.
- **Asymptotically LA is the concern**: its share grows with size because its
  exponent (0.44) exceeds the total's (0.12). If LA's exponent holds, LA would
  dominate the total as l → ∞ and the total would grow as l^0.44 > l^(1/3).
  Over the measured range this has not yet happened.
- **Distance to rho** (lower bound; no ranking): the recipe's total is 0.7%–16%
  of the registered-price rho model, shrinking with size (0.1616 at p383 →
  0.0074 at p1511); the recipe is 6–135x cheaper than rho and pulls ahead as l
  grows (total exponent 0.119 < rho's 1/2).

## The next lever

Reduce LA's EXPONENT (W8 reduced its constant). LA is the asymptotic cube-root
obstacle. The descent round's negative (the F4 replay's reduction is already
optimized) + the flat descent exponent together say the descent phase is not
the exponent obstacle — LA is. The next round attacks the LA exponent (the
scalar Wiedemann's O(N^2) Berlekamp-Massey scaling on the sparse rows, or a
different LA structure).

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
