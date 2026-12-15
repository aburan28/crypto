# REPORT — correlated target streams and the relation matrix (SUBEXP-3)

Status: complete. Every number below is an unverified assertion `[pcc:unverified]` (no `PCC-*` id is minted; no
coordinate-input evaluator was built; no CI-signed verdict exists). Toy sizes only (14–20 bit prime fields).
`f64` is used for the three spectral statistics only (`sigma1`, `sigma2`, `fiedler_gap`); all other statistics
are exact integers. The null is a matched random matrix, not a model of every structured IC matrix.

## Decision
**Inconclusive for the full pre-registered H0; negative-for-this-protocol on the pre-registered falsifier.**
- **Falsifier (core_rows or sge_muls, |d| ≥ 3 against BOTH nulls, same sign, ≥ 2 sizes): not hit** in the
  primary panel (10 seeds) and not hit in the held-out confirm panel (10 further seeds), for `ap_chain`,
  `doubling` and `low_x`, at m = 2 and m = 3 `[pcc:unverified]`. On the 2-core and on exact Markowitz
  elimination cost no correlated schedule is distinguishable from `iid` or `ER_null` at these sizes.
- **Instrument-power criterion: failed for one channel.** The block-diagonal control separates on
  `fiedler_gap` at m = 3 (|d| = 8.0–19.3) but not at m = 2 (|d| ≤ 0.7), because every m = 2 matrix (a sparse
  graph, mean column degree 2.5) is already disconnected, so the spectral gap is ≈ 0 for every arm. By the
  frozen rule this makes the Fiedler channel at m = 2 `inconclusive`, and with it H0 as a whole; it is not
  reinterpreted after the fact.
- **A replicated deviation from H0, outside the frozen falsifier statistics:** `ap_chain` at m = 2 has a lower
  rank over `F_n` than both nulls (−3.1 to −4.1 sd at p ≥ 65537 in the primary panel, −2.3 to −5.0 sd in the
  confirm panel) and, post hoc, a much smaller giant connected component of the signed relation graph
  (≈ 100 columns against ≈ 375 at p = 262147). It is adverse for linear algebra (fewer independent relations from
  the same number of rows), not a sub-quadratic structure, and it is unexplained.
- SUBEXP-3 is therefore **not closed in full**: closed on 2-core / SGE cost, open on m = 2 connectivity
  (new, adverse, unexplained) with the next tests below. No claim of speed-up, sub-rho cost or NIST-size
  relevance follows.

## Question and mechanism
Do arithmetic-progression (`ap_chain`), doubling-chain (`doubling`) and smallest-x (`low_x`) target streams
change the relation matrix compared with iid targets and an Erdős–Rényi matrix of identical shape? Rows record
`R = ±P_{i_1} ± … ± P_{i_m}` over a factor base of x-interval points (the per-target column is dropped; the
object is the factor-base projection, not a solvable discrete-log system). Protocol: `PROTOCOL.md`; seeds:
`SEEDS.json`.

## Inputs and hashes
| item | value |
|---|---|
| `SEEDS.json` sha256 | `867d8a069bb6ab810b8b3bb1ca81dc56768c470c7c004572b00c9dbac06299a7` |
| `PROTOCOL.md` sha256 | `14c982553ecbcdbb76b5e47424b796acdbe6cf56b55aa8fb4d483abab04dada9` |
| curves (a = 3, ordinary, prime order) | p = 16381 (b = 12, n = 16493); 65537 (73, 65983); 262147 (16, 262027); 1048573 (20, 1046993) |
| cells | m = 2: \|B\| = 160/260/420/700, 200/325/525/875 rows; m = 3: \|B\| = 80/110/140/220, 100/138/175/275 rows |
| freeze commit (protocol, seeds, crate) | `361a34ffd1` (before any statistic was measured); later source changes only add `row_targets`/`probe_targets` to the harvest record, the post-hoc `diag` module and figure edits, and the primary/confirm outputs were re-verified byte-identical afterwards |
| primary `results-summary.json` / `cells.jsonl` | `c516e42c…a1cc` / `2241f4ca…c66d` |
| confirm `results-summary.json` / `cells.jsonl` | `c888c059…27f` / `821c1cba…6377` (sha256 prefixes; full values in `results/*/results-summary.replay.json`) |
| runtime | primary 11.9 s single thread (`taskset -c 20`), whole 8-cell sweep incl. replay ≈ 25 s |

## Raw outcome (primary panel; mean ± sd over 10 seeds; `[pcc:unverified]`)
`low_x` is deterministic (one value); `rank` and Fiedler shown where informative.

| p, m | core_rows iid / ap / dbl / low_x / ER | sge_muls iid / ap / dbl / low_x / ER |
|---|---|---|
| 16381, 2 | 159±6.4 / 160±7.4 / 161±6.2 / 153 / 162±7.9 | 335±92 / 376±59 / 368±91 / 527 / 360±99 |
| 65537, 2 | 258±9.3 / 260±8.3 / 260±7.4 / 270 / 259±12.8 | 635±118 / 586±70 / 586±152 / 428 / 515±122 |
| 262147, 2 | 422±10.5 / 411±13.6 / 420±7.3 / 411 / 421±12.5 | 979±198 / 1033±50 / 877±118 / 970 / 822±163 |
| 1048573, 2 | 698±10.2 / 697±15.2 / 702±10.0 / 700 / 701±10.3 | 1394±466 / 1702±55 / 1471±252 / 1981 / 1335±312 |
| 16381, 3 | 91.1±2.9 / 90.9±2.2 / 91.4±1.4 / 93 / 91.1±3.1 | 1023±180 / 1027±101 / 1011±97 / 1204 / 900±149 |
| 65537, 3 | 123.5±4.0 / 126.3±3.8 / 127.0±4.6 / 126 / 125.8±3.2 | 1717±231 / 1914±227 / 1935±218 / 1825 / 1727±181 |
| 262147, 3 | 161.8±4.1 / 162.4±4.6 / 162.0±4.8 / 161 / 162.2±3.6 | 2827±493 / 3152±481 / 2644±277 / 3172 / 2451±448 |
| 1048573, 3 | 252.9±3.9 / 251.3±4.8 / 249.2±7.5 / 253 / 251.6±5.5 | 6383±584 / 6969±1144 / 6144±812 / 6460 / 6422±703 |

| p, m=2 | rank iid / ap_chain / dbl / low_x / ER |
|---|---|
| 16381 | 147.3±3.4 / 137.4±6.0 / 145.6±2.7 / 143 / 143.1±1.7 |
| 65537 | 235.4±3.7 / 220.3±5.8 / 236.9±2.3 / 230 / 236.5±5.2 |
| 262147 | 380.0±4.6 / 358.9±6.7 / 379.1±3.3 / 383 / 382.8±4.9 |
| 1048573 | 633.3±7.1 / 602.6±11.4 / 636.7±5.2 / 638 / 636.9±6.2 |

Figure (primary panel, standardized by the ER-null sd; shaded ±1 sd, dashed ±3 sd): the `rank` panel shows the
`ap_chain` bars (orange) leaving the band at m = 2; every other panel stays inside it except the
degenerate m = 2 Fiedler cells, which are marked n/a.

![statistics by schedule](results/figure-stats-primary.svg)

Counts (72 comparisons per group per panel; `d` = pooled-sd standardized difference):

| group | primary: \|d\|≥1 / ≥2 / ≥3 | confirm: \|d\|≥1 / ≥2 / ≥3 |
|---|---|---|
| A/A (`iid_AA` vs `iid`, 72) | 6 / 0 / 0 | 2 / 0 / 0 |
| correlated vs nulls (432) | 73 / 20 / 9 | 80 / 21 / 10 |
| `iid` vs `ER_null` (72) | 4 / 0 / 0 | — |

The 9 (primary) and 10 (confirm) `|d| ≥ 3` correlated-vs-null cells are exactly: `ap_chain` rank at p ≥ 65537
(m = 2); `low_x` `sigma1`/`sigma2` at p = 1048573 (m = 2, deterministic single value 3.52 against null 3.15 ± 0.11);
a few `fiedler_gap` cells at m = 2 whose "difference" is 1e-8–1e-7 float noise around zero (degenerate, not
structure); and `low_x` `sigma2` at p = 16381, m = 3 (one cell, not replicated in the confirm panel). None is on
`core_rows` or `sge_muls`. Counts of `|d| ≥ 1` exceed the A/A rate, which is the rank/connectivity effect
plus `low_x` single-value cells; Welch and permutation p-values are in `results-summary.json` and are not used
for the decision (≈ 650 comparisons were made).

## Positive controls (instrument power)
Planted matrices of identical `(rows, cols, weight)`: block-diagonal, three-hub star, pendant columns.
Predeclared statistic per control: block → `fiedler_gap`, star → `sigma1` and `deg_disp`, pendant → `core_rows`.

![controls](results/figure-controls-primary.svg)

| control (stat) | m = 3: \|d\| vs ER null across p | m = 2 |
|---|---|---|
| block (`fiedler_gap`) | 8.0 – 19.3 (pass) | 0.0 – 0.7 (**fail**: null gap already ≈ 0) |
| star (`sigma1`, `deg_disp`) | 19 – 157 (pass) | 36 – 715 (pass) |
| pendant (`core_rows`) | 5.6 – 12.8 (pass) | 4.4 – 12.8 (pass) |

Descriptive, not predeclared: on `sge_muls` the planted controls separate only at m = 3 (star 4.3–10.4 sd;
block 2.7–5.9; pendant 1.5–3.6) and not at m = 2 (< 2.1 for every control). So the "no difference on
`sge_muls`" statement is better supported at m = 3 than at m = 2. The table is the primary panel. In the confirm
panel `all_pass = false` solely from the four m = 2 block cells; there the m = 3 block range is 3.9 – 31.7
(still ≥ 3) and the star m = 3 range is 13.8 – 257.

## Replay, A/A and other checks
- **Replay:** both panels were run twice in one process with `--replay-check`; `results-summary.json` and
  `cells.jsonl` are byte-identical (`replay_identical_bytes: true`, both panels), and the later rebuilds with
  extra record fields re-produced the same sha256 values.
- **A/A:** an independent iid panel from a second root (`iid_AA`) agrees with `iid` (largest |d| 1.34 over all 72 primary comparisons, no
  |d| ≥ 2 in either panel).
- **Relation validity:** the unit test `harvested_rows_equal_their_target_up_to_sign` checks, for all four
  schedules and m = 2, 3, that every row sums to `±R` for the target it came from, that `ap_chain` probes
  differ by a constant, that `doubling` probes are exact doublings and that `low_x` abscissae increase. An
  earlier version of that test only checked "the sum is on the curve", which is vacuous; it was replaced
  before the figures were finalized (see session log).
- **SGE correctness:** the Markowitz routine's rank equals a dense Gauss rank on 12 random matrices and a
  hand-built set, over a prime modulus; the signed-graph identity `rank = n − #balanced components` is
  checked against dense rank on 20 random m = 2 matrices.
- **Seed invariance of `low_x`:** replaying the schedule at the next seed gives the same rows hash in all
  16 cells (`low_x_seed_invariant: true`); `low_x` is one sample, not ten.
- **Shortfall / censoring:** 0 of the 656 (primary) matrices hit the probe cap or fell short of the row target.
- Tests: `cargo test --release` 19 passed; `cargo clippy --all-targets --release -- -D warnings` clean (four style
  lints allowed crate-wide, listed in `src/lib.rs`).

## Post-hoc addendum (not part of the frozen decision)
Added after the primary and confirm panels were read, to explain the `rank` deviation. For m = 2 the matrix is a
signed graph and `rank = n_cols − (# balanced components)`; the diagnostic counts components on the same
matrices (`results/addendum/components-{primary,confirm}.json`).

| p (m = 2) | giant component iid / ap_chain / dbl / ER (primary) | balanced components iid / ap_chain / dbl / ER |
|---|---|---|
| 16381 | 145 / 55 / 143 / 141 | 12.7 / 22.6 / 14.4 / 16.9 |
| 65537 | 232 / 94 / 234 / 233 | 24.6 / 39.7 / 23.1 / 23.5 |
| 262147 | 374 / 106 / 372 / 378 | 40.0 / 61.1 / 40.9 / 37.2 |
| 1048573 | 624 / 115 / 626 / 626 | 66.7 / 97.4 / 63.3 / 63.1 |

The confirm panel gives the same picture (`ap_chain` giant 78 / 95 / 82 / 138). The `ap_chain` relation graph
splits into many more, smaller components, even though isolated columns and probes per matrix are unchanged within noise; the extra components
are small trees plus balanced components that contain a cycle (≈ 13 at p = 262147 against ≈ 0 for `iid` and the ER null, from
balanced − tree components); `doubling` is indistinguishable from the nulls. I do not have a
mechanism. A fixed difference `T` makes every pair of consecutive AP targets satisfy a 4-term relation among
factor-base points, but I did not test that this produces the fragmentation, so it stays a hypothesis.

## Cost accounting (same binary, counters on the curve)
The study has no solver: `C_LA`, `C_descent`, `C_recovery` are not measured, so a cold end-to-end `C_cold` is
**unknown** (not zero) and no rho comparison of a solver is claimed. Measured in-process, per cell, mean over 10
seeds (setup = factor base pair map, harvest = target scan): relation-harvest group additions for the 875-row
m = 2 matrix at p = 1048573 ≈ 1.3 × 10⁶ (all four schedules within 4 % of one another), for the 275-row m = 3
matrix ≈ 1.06 × 10⁵; a plain Pollard rho (16-way walk, Brent, no negation map) solves a fresh DLP at that size
in 2.26 × 10³ ± 0.90 × 10³ group additions (10/10 solved, 0 restarts), i.e. relation harvesting alone costs
≈ 47× (m = 3) to ≈ 580× (m = 2) that rho solve before any linear algebra. A negation map would lower the rho
figure by at most ≈ √2 and widen the gap. Nothing in this study improves on rho. Exact SGE multiplications
over `F_n` are reported per matrix in `cells.jsonl` (`sge_muls`).

## Claim limits
- Toy fields ≤ 20 bits, one curve per size, one factor-base shape per size; no extrapolation to cryptographic sizes.
- A matched ER matrix is one null; the planted controls show power for three specific structures (block, star,
  pendant) and not for structure invisible to 2-core, rank, Markowitz cost, top-2 singular values, degree
  dispersion and the co-occurrence gap.
- The Fiedler statistic is uninformative at m = 2 (all arms disconnected); the m = 2 conclusion rests on
  `core_rows`, `sge_muls` (low power, see above), rank and the post-hoc component counts.
- ~650 comparisons per panel were made; unadjusted p-values are in the JSON, the decision rule uses `d`.
- The `diag` addendum and its component statistics were chosen after seeing the data.

## Next tests (to settle the open part)
1. Dependence of the `ap_chain` m = 2 fragmentation on the step: `T` drawn at random (done) versus `T` in the
   factor base, `T = [2]G`, and `T` of small order multiples; pre-registered, same panels.
2. Dependence on the number of probes and on the factor-base density, to see whether the effect is a
   finite-size artefact of the x-interval factor base (giant fraction against `|B|/√n`).
3. A connectivity/balance statistic for m = 2 in the frozen set (replacing the blind Fiedler gap) with its own
   planted-block power check, then rerun on fresh seeds.
4. Larger m = 2 sizes (2^22–2^24) only if (1)–(3) keep the deviation; the 24-bit rung was not attempted here.

## Lean (`lean/RelationMatrix.lean`, v4.35.0, core only, 0 sorry)
`tools/lean/proof-gate.sh` result: `PASS 18 thm 0 trusted` (receipt in `lean/receipt/`); axioms are `propext`,
`Classical.choice`, `Quot.sound` only. Proved: (1) the peeling lemma in null-space form — a column with a single
nonzero entry forces `c r = 0` in every left dependency, `IsDep M c ↔ IsDep (zeroRow M r) c ∧ c r = 0`, and the
zeroed matrix gains exactly the dependency `e_r`; (2) the Markowitz first-step identity — the score
`(rowLen−1)(colDeg−1)` equals the number of touchable off-pivot positions, the one-step fill-in is at most the
score, and equals it when every touched position was zero before. **Gaps recorded, not proved:** rank–nullity
(so "rank drops by exactly the number of removed rows" follows from the proved null-space statement plus the
standard theorem, not inside Lean), `rank M = rank Mᵀ`, invariance under row permutation, iterated peeling to a
fixpoint, and the specialization to `F_n` (the lemmas are for any `Lean.Grind.Field` with decidable equality).

## Sources checked
- Repo: `docs/ic/SUCCESS_CRITERIA.md`, `research/prime_ic_lead_heatmap_20261114/TABLES.md` (`SUBEXP-3`: "No run
  recorded … expected closure"), `docs/experiment-seeds.md`, AGENTS.md workflow rules.
- Lead atlas `crypto-autoresearcher/knowledge/leads/ecdlp/`: grep for "correlated target", "SUBEXP-3", "2-core",
  "Markowitz", "structured gaussian" returns no hit (negative query; consistent with "not tried before").
- research-kb: unavailable here (no shared catalog at `/home/adamburan/work/research-kb/data`); a miss is not
  evidence of absence.
- Related, not duplicated: sibling PR #8125 (`research/prime-ic-novel-leads-20261213`, Riemann–Roch rational-graph
  bases); this lead does not re-implement them.

## Files
`PROTOCOL.md`, `SEEDS.json`, `native/correlated-la/` (Rust crate), `results/{primary,confirm}/` (summary, per-matrix
`cells.jsonl`, replay receipts, SVGs), `results/addendum/`, `results/figure-*.{svg,png,pdf}`, `lean/`.
No typst/pandoc is installed here, so the PDF deliverable is the three figure PDFs rendered with `rsvg-convert`;
no combined PDF report was produced.
