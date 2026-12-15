# EXP-AMO-L3 run record (toy additive-closure alias quotient)

Status: executed once in full on `P_toy` (T101, T211, T1009), 3 closure replicates per cell, 30 size-matched null bases per closure replicate. All results are `[pcc:unverified]`. No timing, speed, exponent, sub-rho, PCC, leaderboard or benchmark claim is made.

## 1. Provenance

| item | value |
|---|---|
| crate | `/Volumes/SSD990-2/amadori-runs/L3` (`src/*.rs`, std only, no dependencies) |
| build | `CARGO_TARGET_DIR=/Volumes/SSD990-2/amadori-runs/L3/target TMPDIR=/Volumes/SSD990-2/llm/tmp/opencode/tmp cargo build --release` (rustc 1.93.1) |
| protocol | `.../prime_field_amadori_leads_20261214/experiments/EXP-AMO-L3-PROTOCOL.md`, sha256 `0373fa28…4263` |
| EXPERIMENTS.md | sha256 `06cc48c7…e484` |
| SEED_MANIFEST.json | sha256 `284a1847…ba73` (matches `SEED_MANIFEST.sha256`) |
| source files | sha256 per file in `results/SHA256SUMS.txt` (14 lines, all verified by `shasum -a 256 -c`) |
| crypto repo HEAD (read-only) | `d1d8ae68352b9c6e72c93120d58962bb1a840263`. The study declares base `4cab50fa7cd`; this differs and is recorded, not reconciled. |
| final run stamp | `2026-12-14T22:31:01Z` (from `date -u`); manifest stamp in `results/MANIFEST.json` |
| master seed | `85b1e2a3…f4f6`, derived as SHA-256 of the declared preimage; matches the manifest |

Raw outputs:
- `results/fixtures.json`: fixture gate per fixture.
- `results/controls.json`: all six controls per fixture.
- `results/raw/<FID>_a<a>_rep<k>.json`: per cell and replicate. Closure record, its 30 null records, the full census (tally, informative rows with signs, indices, labels, A, B, d, incidence vector), charged ledgers, and expression identities.
- `results/summary.json` and `results/summary_table.md`: derived statistics.
- `results/run.stdout.txt`: stdout of the final run. `results/MANIFEST.json`, `results/SHA256SUMS.txt`: hash manifest.

Commands (in order):
```
target/release/amadori-l3 manifest "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
target/release/amadori-l3 run      "$(date -u +%Y-%m-%dT%H:%M:%SZ)" | tee results/run.stdout.txt
shasum -a 256 -c results/SHA256SUMS.txt
```

## 2. Implementation summary

- Field and curve: affine add/double (`src/curve.rs`) with per-op counters (field add/mul/inv, group add/double). Independent oracle (`src/oracle.rs`): Fermat inversion and LSB-first scalar mul, separate code path, used as the replay for every triple outcome and every accepted witness.
- Fixtures: `T101` (p=101, a=59, b=6, r=107, G=(78,4), Q=(28,28), public log 37), `T211` (p=211, a=166, b=158, r=227, G=(155,121), Q=(79,79), public log 73), `T1009` (p=1009, a=1, b=14, r=1013, G=(0,425), Q=(779,357)). Gate: primality, nonsingularity, membership, `#E = r` by exhaustive count, `[r]G = O`, unique target log. The T1009 log (701) is not public and was computed by brute force; it is used only in control fixtures and the fixture gate.
- Seeds: SHA-256 (hand-written, checked against the two standard test vectors and `shasum`) gives the child stream as in `SEED_MANIFEST.json`. SplitMix64 with rejection sampling. Duplicate stream identities are rejected at open time; none occurred.
- Closure: seeds `a` = 3, 4, 6 for T101, T211, T1009 (protocol table). Closure `F = A ∪ pair sums ∪ triple sums`, dedup by exact point. Chosen expression = shortest, lexicographically first. Every alternative expression recorded.
- Alias span `W`: rows = chosen-tree rows plus alternative differences. Rank computed by two routes: an incremental lowest-column echelon (production) and a from-scratch Gauss-Jordan (cross-check).
- Census: all triples i<j<k, sign patterns with first sign +1. Classes: alias (in span of W), B=0, non-alias informative (outside W, B≠0, d=-A/B checked by `[d]G=Q`), nonzero rejected, invalid. Dedup of global-negation copies by canonical key (checked by control).
- Null arm: 30 bases per closure replicate, stream `null-base-size-<s>`, logical index 0..29, exactly `s` points, same census and replay.

## 3. Controls (all pass, all three fixtures)

| control | result |
|---|---|
| exhaustive group law, primary vs oracle, all r² pairs | PASS (0 mismatches) |
| planted alias X+Y−(X+Y)=O | classified alias, incidence reduces to 0 in W |
| planted non-alias, known zero sum, B=13≠0 | accepted informative, d recovered equals evaluator d |
| B=0 branch (labels forced, A=B=0) | retained as b_zero, not informative |
| sign/global-negation dedup (8 patterns → 4 classes) | PASS, negation gives −incidence |
| label permutation | zero-sum set and alias set identical; class changes recorded |

Control costs are not charged to the cells (they run before the full census on separate objects).

## 4. Cell results (final run)

Per replicate (`W_work` = literal protocol formula; `Y` = quotient rank / `W_work`):

| fixture | a | rep | s | closure zero-sum | alias | B=0 | non-alias informative | rank_alias | rank_raw | quotient | W_work | Y_closure | null median Y | per-rep ratio |
|---|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| T101 | 3 | 0 | 7 | 7 | 6 | 0 | 1 | 4 | 5 | 1 | 5127 | 1.95e-4 | 1.77e-4 | 1.15 |
| T101 | 3 | 1 | 7 | 6 | 6 | 0 | 0 | 4 | 4 | 0 | 5071 | 0 | 3.26e-4 | 0 |
| T101 | 3 | 2 | 7 | 7 | 6 | 0 | 1 | 4 | 5 | 1 | 5145 | 1.94e-4 | 1.77e-4 | 1.10 |
| T211 | 4 | 0 | 14 | 20 | 18 | 0 | 2 | 10 | 12 | 2 | 45381 | 4.41e-5 | 1.28e-4 | 0.34 |
| T211 | 4 | 1 | 14 | 30 | 18 | 0 | 12 | 10 | 11 | 1 | 42196 | 2.37e-5 | 1.29e-4 | 0.18 |
| T211 | 4 | 2 | 12 | 16 | 16 | 0 | 0 | 9 | 9 | 0 | 27842 | 0 | 1.34e-4 | 0 |
| T1009 | 6 | 0 | 41 | 125 | 75 | 0 | 50 | 35 | 40 | 5 | 1262150 | 3.96e-6 | 2.98e-5 | 0.133 |
| T1009 | 6 | 1 | 41 | 146 | 74 | 0 | 72 | 35 | 38 | 3 | 1265360 | 2.37e-6 | 2.90e-5 | 0.082 |
| T1009 | 6 | 2 | 41 | 102 | 75 | 0 | 27 | 35 | 38 | 3 | 1264535 | 2.37e-6 | 2.94e-5 | 0.081 |

Per cell (pooled over 3 replicates; null = 90 bases):

| fixture | a | closure s | R_cell (literal) | 95% bootstrap percentile CI | R_cell (field-only) | CI | null Y = 0 count |
|---|--:|---|--:|---|--:|---|--:|
| T101 | 3 | 7,7,7 | 1.100 | [0.000, 1.125] | 1.108 | [0.000, 1.132] | 20/90 |
| T211 | 4 | 14,14,12 | 0.185 | [0.000, 0.346] | 0.184 | [0.000, 0.345] | 0/90 |
| T1009 | 6 | 41,41,41 | 0.081 | [0.079, 0.139] | 0.081 | [0.078, 0.138] | 0/90 |

Count totals (closure / null over 90 bases):
- T101: zero-sum 20 / 135; alias 18 / 0; informative 2 / 133.
- T211: zero-sum 66 / 496; alias 52 / 0; informative 14 / 493.
- T1009: zero-sum 373 / 3796; alias 224 / 0; informative 149 / 3791.

Quotient ceilings: for every closure replicate, the quotient rank is at most `s − rank_alias` (T101: 3, T211: 4 to 5, T1009: 6). Null quotient medians are 1 (T101), 4 to 6 (T211), 36.5 to 37.5 (T1009), with maxima 3, 9, and 40.

## 5. Decision under the frozen rules

- Controls: all pass at all three fixtures. Ledgers are complete, no caps, no timeouts, zero arm failures.
- Positive gate: **not met**. No cell has a lower CI above 1.0, and there is no fresh held-out cell.
- Negative/obstructed: **met at T211 and T1009** (upper CI 0.35 and 0.14, both ≤ 1.05). The protocol's ratio is well below 0.95 there, which the protocol treats as negative/obstructed, not success.
- T101: **inconclusive.** Its upper CI (1.125) exceeds 1.05, and 20 of 90 null bases have Y = 0, so the null median is zero in some bootstrap resamples and the ratio is unstable. The protocol flags a too-small exact enumeration as a budget failure, not evidence either way.
- Kill rule ("upper CI ≤ 1.05 at all three cells"): **not formally triggered**, because of T101. Report it as: negative at T211 and T1009, inconclusive at T101.

Mechanism (descriptive, from the records): raw non-alias informative counts are not lower in the closure arm. T1009 closure has 149 / 3 ≈ 50 per replicate against 3791 / 90 ≈ 42 per null base, a raw ratio of about 1.18. The protocol's independent quotient collapses them to 3–5 rows, because the closure alias span already has rank 35 of 41 at T1009. Null bases have an empty W, so their rows can span up to `s`. The quotient ceiling is the operative constraint, not the raw counts.

## 6. Deviations and caveats (all recorded)

1. **Charging change after seeing results (disclosed).** The first full run charged the second-route rank cross-check (full Gauss-Jordan per zero-sum query) to the closure arm's alias-membership ledger. That cross-check made up about 9.6M of the closure arm's 10.9M `W_work` at T1009 (null arm about 0.05M), so it biased the ratio. I then moved the cross-check to a separate `verification_route_B_excluded_from_W` ledger, excluded it from primary `W_work`, and re-ran everything. The production membership and quotient cost stays charged in both runs. Results under the first charging, from the first run's stdout, were: R_cell literal = 0.797 (T101, CI [0, 0.814]), 0.064 (T211, CI [0, 0.161]), 0.0115 (T1009, CI [0.0083, 0.0164]). The decision differs. Under the first charging, all three upper CIs were ≤ 1.05 (T101 upper 0.81), so the frozen kill rule would have been met. Under the final charging, T101 is inconclusive (upper 1.125). The freeze rule ("do not adjust after seeing a result") was not honoured for this charging choice, so treat the final numbers with that caveat. Both sets are reported here, with the final numbers as primary.
2. **Literal W_work double counts nested field work**, because group add/double counters and field counters overlap. The literal formula is used as primary; the field-only variant (`w_field`) is reported as a sensitivity and gives essentially the same ratios.
3. **Label arithmetic and PRNG draws** are in a full-ledger variant (`w_full`) but not in the literal formula. Including them changes nothing at the reported precision.
4. **Bootstrap**: percentile bootstrap, 2000 resamples, over the 3 closure replicates and within-replicate null bases. The analysis RNG seed `0x4C33B0070000001` is not a frozen protocol stream. The protocol does not specify a CI method, so this is my choice.
5. **Closure size**: T211 replicate 2 has `s = 12` (a point collision reduced it from 14). It was not truncated.
6. **Not run**: the protocol's "three consecutive sizes plus a fresh held-out cell" positive gate. Only one `a` per fixture was run, per the frozen table. No sweep over `a`.
7. **Stdout placeholder**: the first version of the per-cell stdout line had blank fields. It was fixed and the final run regenerated it. `summary_table.md` is authoritative.
8. The T1009 target log (701) is evaluator-side only. The solver path uses only public G, Q and the computed `d = -A/B`.

## 7. Claim limits

Toy `P_toy` only. Exact enumeration on small groups. No exponent, sub-rho, relation-supply or cryptographic claim. Any positive reading would still need an independent held-out cell and a growth law, and none is asserted here. The T101 cell is too small (s = 7) to support any reading beyond inconclusive.
