# Protocol (frozen before any session of this lane): where the binary k-sum incumbent's cost goes, and one cheaper candidate-generation arm

2026-12-01. Follow-up 3 of lane 3 (`../ic_binary_ksum_ecbench_20261201`). Scope: generic random-binary curves only (the three registered curves of that lane), ONE target charged cold,
no multi-target method, no weak family (no GHS/Weil descent, anomalous, MOV). Every number is `[pcc:unverified]`. Counted cost (L0), single thread, one shared host, not an admitted
measurement: no leaderboard/benchmarks row, no VALIDATION.json. No `src/` edit and no Rust build in this lane. Relabelling and accounting changes are not improvements; the distance to the
matched rho is reported as the distance remaining, never as a pass/fail gate.

## 1. Step 1: breakdown of the incumbent (done before this protocol, from the parent's raw records; `breakdown.py`, `breakdown.json`)

Incumbent = `k5-p-p0` (strictest at w = 0 in the parent) and `k4-p-p0`: `ksum:m=K,prune=1` over `binary-multiplier:size=N0,mult=1`, `targets=walk` (default). Mean over 432 runs per arm per curve,
share of S0 (w = 0, GAE / sqrt r):

| curve, arm | S0 | table build (oracle_setup adds) | walk-step additions (1 per trial) | walk overhead (jump table, restarts, scalar mults) | FB + LA + verify |
|:--|--:|--:|--:|--:|--:|
| B21 k5-p-p0 | 6.385 | 42.0 % | 39.0 % | 18.4 % | 0.5 % |
| B24 k5-p-p0 | 6.511 | 29.1 % | 54.5 % | 15.7 % | 0.6 % |
| B27 k5-p-p0 | 6.096 | 55.0 % | 39.3 % | 5.5 % | 0.2 % |
| B21 k4-p-p0 | 6.549 | 30.9 % | 48.9 % | 19.6 % | 0.5 % |
| B24 k4-p-p0 | 6.500 | 50.0 % | 36.1 % | 13.1 % | 0.7 % |
| B27 k4-p-p0 | 6.592 | 53.1 % | 41.3 % | 5.3 % | 0.3 % |

Priced native work U (S(w) = S0 + w U; lookups, target_guard_probes, table_insert_attempts, row_ops) is 7.3-8.7 per sqrt r, i.e. as large as S0: at w = 1 the per-trial lookup and guard probe (2 per trial) and the
table's insert attempts are about half of the cost. Dominant terms: the table build (set-up, 29-55 % of S0) and the walk's one addition per candidate (36-55 %); candidate verification (linear algebra, final verify) is below 0.5 %;
the hit rate is about 1.1e-3 to 2.3e-3 per candidate (B27 k5: 11.3k trials for 13 relations).

## 2. Mechanism (stated honestly: no new code, and not a new idea)

I found no cost-honest mechanism that is both new and implementable without editing the files reserved to other agents: the one remaining lever on the candidate-probe term, the sibling-pair walk (`walk_sib`),
has no binary-group implementation (`CountedGroup::sibling_pair` exists for `PrimeCurve` only; adding it means editing `src/cryptanalysis/ic_boundary.rs`, not mine), and at w = 0 it would be an accounting
trade (second point of a pair charged only as a priced native counter). What is available and applies to the two dominant terms are two options already in the library, which the parent's arms did not use:

- `split=1` (oracle option): the last two summands of every table sum from a precomputed pair-sum table; same table, same keys and witnesses, fewer build additions (all counted). Attacks the table-build term.
- `targets=stride-renew` (pipeline option): the target progression `R + [i]S` with a fresh stride `S` per renewal instead of the jump-table walk; removes the walk's jump-table materialisation, pooled restarts and
  scalar multiplications and the `walk_mix_hashes`. Attacks the walk-overhead term. It adds nothing uncounted: the stride arithmetic is charged as group operations (and its counters `stride_*`, `walk_modr_adds` as in the walk).

The arm family is `psr` = `ksum:m=K,prune=1,split=1` with `targets=stride-renew`, on `binary-multiplier:size=N,mult=1`, N = N0 + delta, delta in {-1, 0, +1, +2} (N0 as the parent). Decomposition controls at N0:
`ps` (split only) and `pr` (stride-renew only).
**Prior art and what is not independent.** `research/ic_ksum_split_20261118` measured exactly these levers (psr vs the pruned incumbent) on the same three binary curves (B21, B24, B27) with an older harness (before
the `ksum` dispatch was lost from the binary path and restored). Its ratios psr/p at w = 0 were 0.779 (B21), 0.821 (B24), 0.867 (B27) for the best arm. So this lane is a re-measurement at the current HEAD, on the parent's
cells and seeds, with the incumbent identity-gated; it is not a discovery, and the predictions below are informed by that study. A two-target, one-round smoke on B21-r1 (scratchpad, not in this directory) run before this
protocol showed `k5-psr-p0` S 4.87 / 5.15 against `k5-p-p0` 5.76 / 8.85 and was not used to set a threshold.

## 3. Design (frozen: `make_specs.py`, `SPECS.sha256`)

- Cells: B21 `icv1-f2m21-t2591-de54d72e`, B24 `icv1-f2m24-tm3047-2d0c0e8c`, B27 `icv1-f2m27-t12543-569dca8b`; targets are the parent's (`target_seed` 20261119000 + 10 n + replicate, 48 per replicate, 3 replicates), 3 rounds,
  measurement seed identical to the parent's (20261201000 + 10 n + replicate) so that the incumbent arms reproduce the parent's records run for run. 432 runs per arm per curve. `ecbench.spec/v2`, `curve_policy` diagnostic,
  L0, `--cpus none --allow-busy`, `RAYON_NUM_THREADS=1`. Binary: the parent's `bin/ecbench` (sha256 `3cadd212...`, parent `BINARY.sha256`); no rebuild.
- Arms per spec (24): `rho-neg` (matched reference), `rho-neg-aa`; incumbent `k{4,5}-p-{m1,p0,p1,p2}` (8, as the parent) and `k5-p-p0-aa`; new `k{4,5}-psr-{m1,p0,p1,p2}` (8), `k5-psr-p0-aa`;
  controls `k{4,5}-ps-p0`, `k{4,5}-pr-p0` (4).
- Identity gate (before the new arms are measured): a spec `B21-r1` with only `k5-p-p0` is run first and each of its 144 records must equal the parent's `k5-p-p0` record of the same (target, round) in `total_gae`
  and in every phase count (byte-identical counts). Then the full set of incumbent arms of all nine sessions is compared the same way by `analyze.py` and reported.
- Pricing: `ecbench band --weights 0,0.1,1` (§5a: unpriced native work and table inserts priced at w = 0, 0.1, 1 per operation); arms are ranked against each other only where the order holds at all three weights.
  Matched reference: `rho-neg` of the same spec, as printed by `band` (reading (a) of the parent) and, as sensitivity, priced as lane B did (canonicalisations only, reading (b)); distance = S(arm) / S(rho-neg).
  Because the incumbent's walk hashes (`walk_mix_hashes`, about 2 per sqrt r) are not priced by the band and the psr arm has none, the parent's reading (c) (charge them at w) would favour psr; it is reported as a
  sensitivity only and no claim rests on it.
- Verification: every record `verified`; `ecbench verify --replay 150 --replay-seed 20261201` on every session.
- Paired comparison of arm A over arm B: by (replicate, target, round), cluster bootstrap over (replicate, target), 4000 resamples, 95 % interval, at each w.

## 4. Predictions (falsifiable; not edited after the first new-arm session)

- **P1 (hard gate).** All runs verified; every verify receipt ok.
- **P2 (identity gate).** Every incumbent record (arms `k{4,5}-p-*`, `k5-p-p0-aa`, rho arms) equals the parent's in `total_gae` and phase adds/doubles/scalar mults: 0 differences.
- **P3 (the main prediction, same configuration).** `S(k5-psr-p0) / S(k5-p-p0)` (paired) at w = 0 is at most 0.92 on every curve (prior art 0.78-0.87), and at w = 1 at most 0.97 with the upper end of the 95 % interval
  below 1, on every curve. The same for `k4-psr-p0 / k4-p-p0` (prior art k4: 0.80, 0.84, 0.92 at w = 0 on B21, B24, B27, read from its results.md): at w = 0 at most 0.95 with the upper end below 1.
- **P4 (best against best, §5a).** `min` over the 8 `psr` arms of pooled S over `min` over the 8 incumbent arms is at most 0.93 at w = 0 on every curve, with the upper end below 1 at w = 0, 0.1 and 1 on every curve;
  and the best psr arm is the same arm at all three weights, or the order psr < incumbent holds at all three weights (the §5a rule for ranking).
- **P5 (distance remaining, band as printed, w = 0).** Best psr S / S(rho-neg): B21 at most 4.1, B24 at most 4.8, B27 at most 5.2 (parent's incumbent 4.86, 5.55, 5.69; prior art 3.86, 4.34, 4.97). Rho remains ahead on every cell
  (ratio > 1 at all weights, reading (a) and (b)).
- **P6 (controls).** `rho-neg-aa/rho-neg` = 1.000 and `k5-p-p0-aa/k5-p-p0` = `k5-psr-p0-aa/k5-psr-p0` = 1.000 exactly (same method id, same seeds) at every curve and weight.
- **P7 (decomposition).** `ps / p` at N0 is below 1 on every curve and weight (build additions removed, counted); `pr / p` is below 1 at w = 0 on every curve. (Prior art 0.91-0.96 and 0.86-0.96 at w = 0.)

Kill / reading rules. If P2 fails the incumbent is not the parent's arm and nothing is compared. If, on a curve, the upper end of the paired 95 % interval of `k5-psr-p0 / k5-p-p0` is not below 1 at some weight,
that (curve, weight) cell is not a measured improvement and is reported as such. A gain that does not come from removed counted operations (adds, doubles, scalar mults, priced lookups/inserts) is an accounting change
and is not claimed: the per-phase counts of the psr arms are tabulated beside the incumbent's. Class of any claim: a re-measured constant-factor reduction of the one-target generic binary k-sum cost at n = 21-27;
no exponent, no beating rho, nothing about security; the strongest label is `[pcc:unverified]`.

## 5. Not claimed

Wall time; any leaderboard/benchmarks row; larger n; any exponent; N0 + delta beyond the registered range; `free=1` (not re-run).
