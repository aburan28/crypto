# X34 pair-spectrum pipeline ladder on real curves: results

All numbers below are [pcc:unverified]. This is a development check on a shared 4-core host (no isolation, no EKS), single thread, one run of `x34 all 10` (243.7 s wall, about 4 CPU minutes, 5.96e10 counted ring multiplications in the linear algebra, which is inside the 2 CPU-hour budget; no cell was dropped, the 2^31 prime cell kept 10 targets).

Files: `src/main.rs` (instrument), `rows.jsonl` (173 rows including the 10 `ref_B677` rows: one per cell, target, replicate, with curve seed, target seed, planted scalar, all counters), `run.log`, `analyze.py` and `analysis_output.txt` (every number here comes from them). Build: `cargo build --release -j 2`; run: `./target/release/x34 all 10`.

## Instrument as built
Affine short-Weierstrass arithmetic over F_p (u64). Group order by baby-step giant-step in the Hasse interval on random points, intersected over further random points, then checked prime (n != p) and [n]P = O on four points. Factor base: the B smallest x with a rational point, y the smaller root. Pair spectrum: for each i < j all four signs, each computed as one literal addition (D = 2B(B-1) setup additions, as the recorded pipeline counts). Query R = aG + bQ, a, b from a splitmix64 stream seeded per (cell, B, target); Q = dG with d from the same stream. Probe: for every entry e, one counted addition R - e, one counted lookup of its x in the x index; each x hit gives a candidate relation verified by a full point check (y compared, one counted check per bucket entry examined); distinct signed 4-term rows admitted (cancelling indices allowed, deduplicated per query). Stop rule: whole queries until admitted rows >= ceil(1.05 B) + 10, then dense Gaussian elimination mod n on the matrix [c | -b | a] (ring multiplications and inversions counted in separate counters); if the planted scalar is not determined, one more query is run and the elimination repeated (retries are recorded; there were none in cells (a), (b), (c)). The scalar is read off as the pivot of the d-column and verified with [d]G = Q (counted separately). That check was run for every target, not only the designated target 0 of each prime; every target of cells (a), (b), (c) and the reference solved (`solved: true`).

## Reference check (B677 fixture)
Fixture on the curve of the protocol (checked: G on curve, [n]G = O, n prime). Setup additions 915,304 = 2B(B-1), matching the recorded pair setup exactly. Per query probes 915,304 = 4 C(677,2). Panel of 10 targets (seeded):
- Queries: 11 for 7 targets, 12 for 3 targets. Total counted additions (setup + full queries): 10,983,648 for the Q = 11 targets, 11,898,952 for the Q = 12 targets.
- Target 0: 10,983,648, which is -0.037 percent from 10,987,751 (and equal to the model 915,304 + 11 x 915,304). Within the 1 percent gate, Q = 11. Pass for target 0.
- Panel mean 11,258,239 is +2.46 percent from 10,987,751, outside 1 percent. The recorded pipeline is one target; the stopping rule makes Q random (11 or 12 here), so the match to 1 percent is a property of which target is drawn, not of the instrument. I did not tune anything to the number.
- Diagnostic: measured yield 66.46 admitted rows per query against the model 64.64 (16 C(677,4)/n); 11 queries give 725 to 748 rows against the 721 needed, so Q = 11 is only a few rows above the threshold and Q = 12 occurs when the draw falls short. The ledger quotes "about 707 rows (11 queries)" for the recorded run; with a 707-row threshold the same rows traces give Q = 11 for 8 of 10 targets, Q = 10 for one and Q = 12 for one. Probes counted to the instant the threshold is reached (not whole queries) average 10,476,652 additions with setup, which is -4.7 percent from the recorded value. The primary charge in every cell is whole queries, as the recorded count is exactly 11 x 915,304.
- The positive control (instrument reproduces the reference count) is therefore passed on target 0 and on 7 of 10 targets, and not on the panel mean.

## Cell (a): theta, p = 2147483647, fixture curve, 10 targets per B
| B | D | queries per target (range) | additions per query | lookups per query | wall per query (ms) |
|---|---|---|---|---|---|
| 128 | 32,512 | 1571 to 1812 | 32,512 | 32,512 | 1.19 |
| 256 | 130,560 | 190 to 223 | 130,560 | 130,560 | 5.64 |
| 512 | 523,264 | 23 to 28 | 523,264 | 523,264 | 28.1 |
| 1024 | 2,095,104 | 4 | 2,095,104 | 2,095,104 | 180.9 |
| 2048 | 8,384,512 | 2 | 8,384,512 | 8,384,512 | 792.8 |

Slope of log per-query additions against log D: theta (counted) = 1.000, least-squares interval [1.000, 1.000] (t-interval from five points, 3 degrees of freedom; zero residual because the probe pass costs exactly D additions by construction). Slope of log wall per query against log D: 1.187 [1.114, 1.259] (cache effect; wall is not a counted quantity).

## Cell (b): B ladder, p = 2147483647, fixture curve, 10 targets per B
| B | setup additions | mean total additions | min to max | queries | ratio against B = 677 (fewer) |
|---|---|---|---|---|---|
| 677 | 915,304 | 11,258,239 | 10,983,648 to 11,898,952 | 11 or 12 | 1.000 |
| 900 | 1,618,200 | 9,709,200 | 9,709,200 | 5 | 1.160 |
| 1200 | 2,877,600 | 9,208,320 | 8,632,800 to 11,510,400 | 2 or 3 | 1.223 |
| 1500 | 4,497,000 | 13,491,000 | 13,491,000 | 2 | 0.834 (more additions) |

Total additions are setup plus whole-query probes per target (setup charged to every target). B = 1500 is worse than 677 because at least two queries are needed for the planted scalar (one query, one R, fixes the unknowns only up to a common scale, since G itself appears in no relation) and the second query is mostly unused; B = 1200 needs 2 queries for 8 of 10 targets and 3 for 2. The model's 1.2x to 1.3x fewer at B about 1200 is observed as 1.22x on the panel mean.

## Cell (c): prime ladder, fixture-free curves from the stream seed, 10 targets per prime, B = round(1.5 n^(1/3)), r = n (group order)
| prime p | curve (a, b), found after tries | n | B | D | queries | additions (all targets equal) |
|---|---|---|---|---|---|---|
| 2097143 | (1374673, 69928) | 2098783 | 192 | 73,344 | 2 | 220,032 |
| 8388593 | (6529693, 1652821) | 8389877 | 305 | 185,440 | 2 | 556,320 |
| 33554393 | (26377405, 24997445) | 33550201 | 484 | 467,544 | 2 | 1,402,632 |
| 134217689 | (120889843, 43745116) | 134224967 | 768 | 1,178,112 | 2 | 3,534,336 |
| 536870909 | (74719449, 401409022) | 536874427 | 1219 | 2,969,484 | 2 | 8,908,452 |
| 2147483647 | (683928901, 1606089719) | 2147475787 | 1935 | 7,484,580 | 2 | 22,453,740 |

(G, curve seeds and all counters are in `rows.jsonl`.) Fit of log mean additions against log n: slope 0.6672, least-squares interval [0.6666, 0.6679] (6 points, 4 degrees of freedom), inside the instrument-validity window [0.60, 0.73]. Every target needs exactly 2 queries here (the single-query yield exceeds the row threshold by about 2x), so the additions are 3D and the slope reflects B proportional to n^(1/3) with rounding of B only.

## Controls
- Negative: B = 32 on the 2^31 fixture curve, 3 targets, query cap 20,000 (39.7 M probe additions each). Rows admitted 10, 4, 6 against 33 columns; rank 10, 4, 6 of 33. Every target failed the rank check (`FAIL_RANK_QUERY_CAP`); no solve was claimed.
- A/A: cell (b) B = 677 run twice with identical seeds and the same code. All 10 targets give identical queries, rows, probe additions, lookups, hits, point checks, ring multiplications and planted scalars (identical: true).
- Positive (reference): see the reference check above.

## Decision sentences (fixed wording)
- theta = 1.00 [1.00, 1.00]. Constants only (theta is not below 0.95).
- B-ladder ratio = 1.22 (B = 1200 against B = 677, additions to the stopping rule, panel means over 10 targets; 1.16 at B = 900 and 0.83 at B = 1500).
- Prime-ladder slope = 0.667 [0.667, 0.668].

## Deviations and notes
- During development an earlier build used a stricter stop rule (full column rank), which overshot Q to 17 to 29; I replaced it by determination of the planted scalar (pivot of the d-column), and added a minimum of two queries after seeing that one query cannot determine d. That build's output was deleted; every number above comes from the final code (reference rows are the `ref_B677` rows of `rows.jsonl`).
- The 2^31 ladder row uses a curve found from the stream seed, not the fixture curve; cells (a), (b) and the negative control use the fixture curve.
- Query construction (aG + bQ, Q = dG) and curve search are not counted in the additions.
- Shared host, single run, development check only; no claim beyond the decision sentences.

## Storage and amendment record
- `rows.jsonl` (116 KB) is committed gzip-compressed as `rows.jsonl.gz` (deterministic `gzip -9 -n`) because the repository's data-file threshold is 64 KiB and this container has no artifact-store credentials; `rows.jsonl.sha256` holds the SHA-256 of the uncompressed file. `gunzip -k rows.jsonl.gz` before running `analyze.py`.
- Amendment (dated 2026-11-29, recorded by the main session): the stop rule (planted scalar determined, minimum two queries) replaced the protocol's "admitted rows reach ceil(1.05 B) + 10" after development output had been seen; it preceded every number reported above, but it was chosen with knowledge of that development output. Both rules are stated here; the protocol text in `../PROTOCOLS_TONIGHT.md` is unchanged.
- Replay: the full run was repeated under `tools/benchrec.py run` (240 s); all 173 rows have identical counted fields (walls differ). Benchmark record: `benchmarks/records/20261129T0744Z-fp-ic-p25-x34-pair-spectrum-ladder.json` (raw files hashed; artifact-store upload needs AWS credentials this container lacks).
