# L2: re-tuning the Prime31 four-point pipeline's factor-base size

Date 2026-11-30. Lane L2. Every number is `[pcc:unverified]`. No git state touched. Counted additions are primary; CPU and wall are secondary and contended (4 vCPU shared with three other lanes, 1 thread per run).

## Verdict

The ledger's P1 prediction (research/fp_ic_p25_20261129/LEDGER.md section 3) holds in counted additions.

- Frozen B677: 10,987,626 additions (median of 33 cells; mean 11,265,008, because 10 of 33 cells need 12 queries instead of 11).
- B = 1200 (FB 1032 + LP 168): 8,638,133 additions, 2 queries in 33/33 cells, range 8,637,820 to 8,638,450. This is within 0.04 percent of the model's 8,635,200.
- Ratio g1200 / frozen B677, pooled: **0.767 (1.30x fewer), bootstrap 95% [0.757, 0.776]**. Against B677's median it is 0.786 (1.272x fewer), matching the predicted 1.27x. Per-cell paired ratios run 0.726 to 0.786; the spread comes from B677's 11-versus-12 query count, not from the B1200 arm.
- Best B among those measured is 1200; the model's integer-Q argmin is 1194. B = 900, 1000 and 1100 gain only 11 to 14 percent. B = 1400 loses (+4.4 percent) because Q is still 2.
- The gain costs CPU, not additions. Median CPU at B1200 is 0.115 s against 0.050 s at B677 (2.3x slower, contended). The dense rank on f = 1032 columns is f^3/3 = 3.66e8 ring operations against 4.40e7 at f = 509. That work is unpriced, and the binary does not count it. Priced at 0.0074 GAE per operation or more, the re-tune is a net loss (derivation in section 5).
- Gap to matched rho: IC / rho additions falls from 320x (frozen B677, median over targets) to 252x (B1200). Using the ledger's single rho run (45,177 additions), that is 243x down to 191x, as the ledger predicted. This is distance remaining, not a pass or fail gate.

Scope: the 987654321 target plus 10 pinned-seed targets (11 targets), 3 query-seed replicates each (33 cells per arm), fresh process per run, 363 IC runs. All 363 solves recovered the scalar, which an independent Python [d]G = Q check verified. The binary's own assertion also checks it. 88 of 88 rho runs also verified.

## 1. How the factor base is chosen, and whether B is a parameter

Read from `prime31_ic_20261115/native/lib.rs` (`Base::build`) and `prime31_four_summand_20261122/native/b677_fixture.rs`.

- The frozen fixture is hard-wired: `Hybrid677::build()` asserts 677 points. `mitm_four_fast.rs` hard-codes `FB = 509`, `LP = 168` and the target `Q`. B is not a parameter.
- **FB (509 columns)**: the on-curve points (y != 0, canonical y <= p - y) of the fully split Dickson fibre of D(x) = x^2 - 2 of depth 10. The terminal is c = D^10(seed) for the first seed >= 2 whose fibre splits completely with c != +-2. That is seed 3, c = 1616683971. The fibre has 1024 roots, 509 of them on the curve.
- **LP (168 points)**: the frozen RUN66 Y7 CSV (8 cosets times 21 roots, sha256 `fc484615...`). These points have no generator rule recoverable from the code. They come from an archived search (run52 to run66).
- Rows with fewer than 2 FB terms are discarded. The rest go to a large-prime graph (LP columns eliminated), then a dense rank on the FB columns plus the target column.
- The pipeline itself (`mitm_four`) is algebra-agnostic. It only needs B distinct-x curve points, a signed couple table of all 4 C(B,2) pair sums, and per query probes of R minus each couple.

**Generalised family used here** (`scripts/gen_fixtures.py`). The same scan rule, with the depth lifted from the code's cap of 10 to 12. This is valid because p + 1 = 2^31. Depth 12 gives seed 3, c = 1207221621, 4096 roots, 2062 curve points.

- FB for B: the first B - 168 of those points ordered by sha256(str(x)). Truncation is the one departure from the selection rule, and it is needed to reach arbitrary B.
- LP: the same 168 Y7 points.
- x-distinctness is asserted.
- `b677` is the exact frozen fixture (depth 10, all 509). `g677` is the generalised family at B = 677. It is a sanity arm: g677 against b677 is 0.988, with query counts 10, 11 and 12 instead of 11 and 12, so truncation does not itself move cost.

**Fidelity check.** My patched copy of `mitm_four_fast.rs` (`src/mitm_generic.rs`) differs only in the FB/LP compile-time constants (env `L2_FB`, `L2_LP`), the fixture loaded from CSV, and the target and query-seed taken from argv. On the frozen fixture, target 987654321 and seed 0x7033315f6d340101, it reproduces the frozen normalised output hash `a3f1e8a9589e420d...` (EXACTNESS.txt) exactly. It gives 11 queries and probe_additions 10,068,344. Charged group additions are 10,987,529; the recorded 10,987,751 also includes 222 fixture-construction additions that the CSV loader does not charge. The metric reported below is `charged_group_work.group_additions`.

**Build note.** The frozen build fails as lead c_prime31_pins predicted: `f4-source/build.rs` rejects `glv_invariant_base.rs` (hash 7d68d79c... against the pinned 32c38ce6...). I did not fix that. `mitm_four_fast.rs` does not use `crypto_lib`, so I built a standalone crate (`Cargo.toml` here) that depends only on `prime31-algebraic-ic` (the unchanged original `lib.rs`) and `serde_json`. Binary and source hashes are in `raw/BUILD_SHA256SUMS.txt`. rustc 1.97.0, `cargo build --release`, no lockfile pin enforced (cargo rewrote the copied Cargo.lock). Levers `12345678`, 1 thread.

## 2. Model re-derivation

total(B) = 2B^2 + Q(B) * 4 C(B,2), with Q(B) = ceil(1.05 B / y(B)) and y(B) = 16 C(B,4) / n, n = 2,147,446,831.

| B | y(B) | Q | total (model) | ledger |
|---|---:|---:|---:|---|
| 677 | 64.638 | 11 | 10,985,002 | 10.985M, matches |
| 1200 | 640.53 | 2 | 8,635,200 | 8.64M, matches |

The integer-Q argmin over B in [300, 2500] is 1194, with Q = 2 from there up to the next cliff.

- Setup is exactly 4 C(B,2) = 2B(B-1) couple entries (915,304 at B = 677). The model's 2B^2 overstates it by 2B, a 0.03 percent effect.
- Measured additions exceed the model by 2,600 to 7,000 (0.03 to 0.06 percent). This is table construction, scalar setup for the queries and relation replays. Measured and model agree to better than 0.1 percent at every B with a stable Q.
- Dense rank f^3/3 is reported separately and is not in the additions: 4.40e7 at B677 (f = 509), 3.66e8 at B1200 (f = 1032), 6.23e8 at B1400. It is a derived upper bound. The binary does not count it.

Model-to-measured Q matched at B = 677 (11), 900 (5), 1000 (4), 1100 (3), 1200 (2) and 1400 (2). The 5 percent margin is soft near a cliff: at B = 1150 one of 33 cells needed Q = 2 where the model says 3. At B = 1180 the model says 3 but 27 of 33 cells needed only 2 (additions 8.35M against 11.13M predicted for Q = 3).

## 3. Measurements (1 thread, 33 cells per arm, order interleaved)

Order within each (target, replicate) cell is a deterministic sha256 permutation of all arms (`scripts/run_sweep.py`). The A/A arm (`b677_aa`) is a second frozen B677 process in each cell.

| arm | B | FB | model Q | measured Q (count) | model total | additions median | additions range | ratio to B677 (pooled, 95% CI) | CPU s median (range) | dense f^3/3 | IC/rho (median over targets, range) |
|---|---:|---:|---:|---|---:|---:|---|---|---|---:|---|
| b677 (frozen) | 677 | 509 | 11 | 11:23, 12:10 | 10,985,002 | 10,987,626 | 10,987,481 to 11,903,272 | 1.000 | 0.050 (0.038-0.076) | 44.0M | 320x (239-428) |
| g900 | 900 | 732 | 5 | 5:33 | 9,711,000 | 9,713,749 | 9,713,497 to 9,713,969 | 0.862 [0.852, 0.873] | 0.075 (0.059-0.108) | 130.7M | 283x (212-379) |
| g1000 | 1000 | 832 | 4 | 4:33 | 9,992,000 | 9,995,344 | 9,995,118 to 9,995,571 | 0.887 [0.876, 0.898] | 0.099 (0.073-0.131) | 192.0M | 291x (218-390) |
| g1100 | 1100 | 932 | 3 | 3:33 | 9,673,400 | 9,676,933 | 9,676,686 to 9,677,257 | 0.859 [0.849, 0.870] | 0.114 (0.091-0.177) | 269.9M | 282x (211-377) |
| g1150 (extra) | 1150 | 982 | 3 | 3:32, 2:1 | 10,573,100 | 10,577,552 | 7,932,934 to 10,577,965 | 0.932 [0.913, 0.948] | 0.144 (0.105-0.163) | 315.7M | 308x (230-412) |
| g1180 (extra) | 1180 | 1012 | 3 | 2:27, 3:6 | 11,132,120 | 8,352,364 | 8,352,195 to 11,137,186 | 0.786 [0.756, 0.818] | 0.114 (0.083-0.248) | 345.5M | 243x (182-394) |
| **g1200** | 1200 | 1032 | 2 | 2:33 | 8,635,200 | **8,638,133** | 8,637,820 to 8,638,450 | **0.767 [0.757, 0.776]** | 0.115 (0.093-0.168) | 366.4M | **252x (188-337)** |
| g1400 | 1400 | 1232 | 2 | 2:33 | 11,754,400 | 11,761,253 | 11,761,012 to 11,761,698 | 1.044 [1.031, 1.057] | 0.285 (0.214-0.412) | 623.3M | 343x (256-459) |
| g677 (sanity) | 677 | 509 | 11 | 10:2, 11:24, 12:7 | 10,985,002 | 10,987,575 | | 0.988 | 0.049 | 44.0M | 320x |
| h1200 (exploratory) | 1200 | 509 | 2 | 4:31, 3:2 | 8,635,200 | 14,398,661 | 11,518,608 to 14,399,065 | 1.263 | 0.177 (0.136-0.242) | 44.0M | 420x |

The ratio is the ratio of mean additions across the 33 cells, with a bootstrap over cells (4000 resamples, seed 20261130). The IC/rho column divides each target's median IC additions over its 3 replicates by that target's median rho additions (8 seeds), then takes the median over the 11 targets.

- **Targets.** Target index 0 is 987654321 with the frozen query seed. Targets 1 to 10 are `sha256("L2-retune-20261130:target:k")[:8] mod (n-1) + 1`. Query seeds are `sha256("L2-retune-20261130:qseed:k:rep")[:8]`, except (target 0, rep 0), which is the frozen seed. The seed policy follows docs/experiment-seeds.md in spirit: explicit panel, one stream per cell shared across arms (paired), raw failures retained (there were none).
- **A/A.** The two frozen B677 arms are identical in additions, queries, probe count, field multiplications, rows, ranks and classes in 33 of 33 cells. The CPU ratio of the second arm to the first has median 0.976, range 0.72 to 1.52. Per-run CPU noise is therefore about +-50 percent on this contended host, and only the median ordering is informative. The 2.3x CPU effect at B1200 is well outside that.
- **Spread.** Additions at B >= 900 vary by less than 0.01 percent across targets, because Q is deterministic and the table and probe counts depend only on B. The visible spread is in Q only: B677 and the cliff-adjacent arms 1150 and 1180.
- **Stage breakdown** (median, ms, contended, from the binary's ledger). B677: couple table 8.4, x-index 5.1, collection 32.8, sort, graph and replay 6.8. B1200: 19.2, 15.3, 57.7, 26.5. The graph and rank stage grows 3.9x, which is the dense-rank effect. B1400's collection is 133 ms and its graph and replay is 99.5 ms.
- **LA ops.** The binary has no linear-algebra counter. Reported instead: rows entering the rank (classes with 2 or more FB terms) and rows total, in `raw/ic_records.jsonl` (B677: 685 of 724; B1200: 1260 of 1276), the derived f^3/3, and the summed `graph_ms`. These are not measured ring-operation counts.

## 4. Matched rho reference

- The ledger's 45,177 additions is the single-seed run of the v5-inspired 64-jump negation rho (`prime31_graph_ecdlp_20261123/evidence/beat-rho-diagnostic-20261128/README.md`, `rho_neg_dp.rs`): 355 walks, 44,428 steps.
- The 8-seed panel on target 987654321 (`beat-rho-seed-panel-20261128/RESULT.md`; reran as `fp_ic_p25_20261129/x5_seed_panel_rerun/RESULTS.md`) has median 25,643 additions, range 14,433 to 76,489.
- This lane copied `rho_neg_dp_seeded.rs` to `src/rho_generic.rs`, changing only the target (argv) so that it can run on the other 10 targets. It reproduces the published seed-0 result on 987654321 (33,775 additions, 33,211 steps, 247 walks). Over 11 targets times 8 panel seeds (88 runs, all verified): median **34,248**, range 1,768 to 98,400. Per-target medians are in `raw/analysis.json`.
- Caveat inherited from the lab: this rho is a diagnostic comparator, not the repository's tuned `RhoV3::v5` or v6. A stronger rho only widens the gap. The Section 5a pricing of unpriced native work on both arms has not been applied here.

Distance remaining, additions, IC / matched rho:

| IC arm | vs rho median 34,248 (pooled) | vs per-target rho median (median, range over targets) | vs ledger single run 45,177 |
|---|---:|---|---:|
| frozen B677 | 329x | 320x (239-428) | 243x |
| g1200 | 252x | 252x (188-337) | 191x |

Re-tuning B closes about 23 percent of the log-gap in this sense, but the gap stays two orders of magnitude. The ledger's model says IC/rho scales as about 5 r^(1/6) for this pipeline, so tuning B only moves a constant.

## 5. Dense rank priced, and why additions are not the whole story

Unpriced native work per solve: one hash or Bloom lookup per probe (the measured `probe_additions`: 10.07M at B677, 5.76M at B1200) plus the dense rank, upper bound f^3/3. Priced at c GAE per operation (derived):

- B677: 10.99M + c * (10.07M + 44.0M).
- B1200: 8.64M + c * (5.76M + 366.4M).
- At c = 0: 10.99M against 8.64M, a win for B1200. At c = 0.1: about 16.4M against 45.9M. At c = 1: about 65.0M against 380.7M.
- Break-even c = 2.35M / (372.1M - 54.0M) = 0.0074 GAE per operation. Above that the re-tune loses.

The measured CPU agrees in direction: 2.3x slower at B1200 despite 1.27x fewer additions. Under the Section 5a band the order flips, so the 1.27x is a real reduction in group additions only. It is not a clean improvement in priced cost. Per the success criterion this is not a relabelling: the additions are measured. But claiming an improvement needs the dense-rank accounting, and the pipeline's accounting does not charge it.

## 6. Limits

- Single curve (p = 2^31 - 1), one LP pool (168 Y7 points), FB truncated from a depth-12 Dickson fibre. Different FB geometry might shift Q at the cliffs (the mitm control is geometry-blind, but the graph LP yield is not proven geometry-blind here).
- Each target's 3 replicates differ only in the query stream. Additions are almost deterministic given Q, so 33 cells overstate how independent the evidence is for the ratio's width. The honest spread is in Q at the cliffs.
- CPU and wall: contended, 4 vCPU shared, ranges wide, 1 thread. No isolab-eks route, no L2 admission, no pcc claim, no VALIDATION.json, no benchmarks/ row and no leaderboard change. The protocol (arms, cells, seeds) was not preregistered before data. This is a development measurement under the AGENTS.md rules, not a validated result.
- The frozen-closure build was not repaired (L4's task). Standalone crate hashes are recorded.
- h1200 (FB 509 + LP 691, so the dense rank stays at 4.4e7) is exploratory. It was a one-shot check of whether growing LP instead of FB avoids the dense-rank cost. It does not work: rows need at least 2 FB terms, so Q rises to 4 and additions are 14.4M (1.26x worse). A bigger LP pool needs a different relation shape.

## 7. Open threads

1. Count the dense-rank and graph-elimination ring operations in the binary (a `Counts` extension) and price them per Section 5a at 0, 0.1 and 1 GAE. This decides whether any B > 677 is a priced improvement.
2. Cheaper LA at large B: a sparse Wiedemann rank on the FB block (m B^2 instead of f^3), or a double-large-prime graph that eliminates more columns before the dense stage. This is the one route to turn 1.27x fewer additions into a CPU win.
3. Cliff fine-tuning: the row margin is soft (B = 1180 mostly stops at Q = 2). A row-margin or early-stop rule could move the Q = 2 cliff down. Measure Q against B in 1150 to 1200, and test Q = 1, which needs y >= 1.05 B, roughly B >= 2500, at which point setup dominates.
4. Re-run the winning arm on isolab-eks with L2 admission, a frozen seed panel, a replay certificate, a VALIDATION.json and a matched rho band, before any benchmarks/ or leaderboard row.
5. Rebuild the exact frozen closure once L4 resolves the `glv_invariant_base.rs` pin. The hash match on `a3f1e8a9...` shows the standalone build is byte-equivalent in output on B677.
6. A stronger matched rho (repository `RhoV3::v5` or v6) for the distance-remaining figures.

## Files

- `NOTES.md`: this file.
- `fig_additions_vs_B.svg`, `fig_additions_vs_B.png`: additions against B, model line, measured points, rho line (linear zoom and log panels).
- `scripts/gen_fixtures.py`, `scripts/run_sweep.py`, `scripts/run_rho.py`, `scripts/analyze.py`.
- `src/mitm_generic.rs`, `src/rho_generic.rs`, `Cargo.toml`, `Cargo.lock`: patched copies. Originals are untouched.
- `fixtures/*.csv`: x, y, is_FB per point, sorted by x.
- `raw/ic_records.jsonl` (363 runs), `raw/rho_records.jsonl` (88 runs), `raw/analysis.json`, `raw/analysis_stdout.txt`, `raw/BUILD_SHA256SUMS.txt`.

Reproduce: `python3 scripts/gen_fixtures.py`. Then build one binary per FB with `L2_FB=<fb> L2_LP=168 CARGO_TARGET_DIR=/tmp/L2/t<fb> cargo build --release` for fb in 509, 732, 832, 932, 982, 1012, 1032 and 1232. Build `t509_691` with `L2_LP=691`. Then run `python3 scripts/run_sweep.py`, `python3 scripts/run_rho.py` and `python3 scripts/analyze.py`.
