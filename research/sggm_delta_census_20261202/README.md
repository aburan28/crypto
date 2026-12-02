# T23 SGGM delta-census: 1/delta beside sqrt(r) and matched rho (2026-12-02)

**Lead.** #1 of `workspace:docs/ic-thesaurus/structure-generic.md` ("Open leads" row 1, entry
"Structured-GGM delta-fraction bound (ePrint 2026/384)"), T23 in
`RESEARCH_IC_LEADS_ASSESSMENT_20261018.md` section 5.5.
**Verdict: KILLED as a kill test** (it cannot remove any IC arm that measured cost has not
already removed); two small char-2 arms are in-model dominated by rho. Details below.
Every number in this note is **[pcc:unverified]**.

**Read this first: the work already exists, natively.** `src/bin/sggm_census.rs` (3,065 lines,
spec `research/sggm_census_20261201/SPEC.md`, snapshot `check-20261202.json`) landed
earlier today. It covers the same 116 leaderboard rows plus 6 ecbench session arms.
AGENTS.md "Implementation language: no Python" forbids Python for research result
generation. **`delta_census.py` must not be moved to `tools/ic/`.** It is an independent
cross-check: a third instrument beside the W3 Rust audit and the native bin. The two things
it adds are listed under "Next action" for porting into `sggm_census.rs`.

## Question

For every IC arm with committed relation records, what is delta? Delta is the fraction of
targets the arm's structure covers: targets that decompose over sampled targets. Does
1/delta exceed sqrt(r)? If it does, the CGHW bound T = Omega(min(sqrt q, 1/delta)) says the
arm's structure cannot beat rho in the model.

**Caveat.** The lab could not extract 2026/384's EC statement
(`research/lit2026_w3_ggm_audit_20261011/README.md`, "Gap, stated"). Treating an m-term
decomposition oracle as the paper's partial operation is the lab's own derivation, and
unique factorization fails for EC sums. A flag here holds only in the model. It is not a
theorem about ECDLP.

## Method

- `delta_census.py` reads only committed JSON, uses no randomness, and writes
  `delta_census.json` and `delta_census.md`.
  - **Tables B (prime, random char 2), 107 arm-rows.** Exact integer trials and relations
    come from `docs/ic/runs/ic-boundary-ledger-round5-2026-09-22.json`, summed over the
    3 seeds. All 107 agree with the board's per-repetition means.
  - **Table C (Koblitz 32-target batch).** Two rows per curve:
    - collection density: relations / aimed trials. The draws are aimed, so this is a
      conditional density.
    - target-descent density: 32 / (32 x descent_trials_per_target).
  - **Table A (Koblitz one target).** 64 / (64 x `online_trials_mean`) from
    `research/ic_tool_program/rule/v9/analysis.json`.
- **Interval.** Wilson 95%. It is nominal on walked targets, which are serially
  dependent, and on geometric-stopping descents.
- **Matched rho.** GAE per target = `reference_s * sqrt(r)`, taken from the row's own
  reference. The batch rows use per-target normalisation.
- **Flags.**
  - point: 1/delta_hat > sqrt(r).
  - robust: 1/(Wilson upper) > sqrt(r).
  - exact, which needs no sampling: delta_exact_upper = the round-5
    `decomposition_probability_ceiling_exact` (`ic_boundary::ExactCeiling`, which counts the
    class-cancelling multisets) + sum over j < m of C(B+j-1, j)/r, an upper bound on the
    star inputs. It is also tested against sqrt(r/A) and 1/(A delta).
- **Controls.**
  - Positive and calibration control (`toy_control.py`, seeds frozen in `seeds.json`
    before the first run). The toy curve is y^2 = x^3 + 65465x + 125645 over F_p,
    p = 131071, with prime order r = 131321.
    - Arms: m = 2, factor bases over the k smallest abscissae, k in {2,4,8,13,16,32,64}.
      The exact delta of each arm is computed by enumerating the constrained set, so 3
      arms are planted above the threshold and 4 below it. k = 13 sits on the threshold.
    - Sampling: 50 replicates x 2 independent streams x N = 20,000 uniform targets per arm.
  - A/A: the two seed streams are compared per arm.
  - Instrument A/A:
    - against W3's `table.json` (`crosscheck_w3.py`);
    - against the native bin's snapshot (`crosscheck_native.py`).
  - Replay: a second full run gave byte-identical `toy_control.json` and
    `delta_census.json` (`replay.sha256`).
- **Compute.** About 10 s total, local, under 100 MB.

## Results

### Controls

| control | result |
|:--|:--|
| Wilson coverage of delta_exact (700 intervals) | 95.9% (per arm 0.91–0.98) |
| flag correctness, 6 off-threshold arms, robust flag | 100% (600/600) |
| flag at the threshold arm k = 13 (1/delta = 360.8 vs sqrt r = 362.4) | point flag agrees with the truth 59% of the time, robust flag 98% |
| A/A between streams, z per arm | −1.63 … +1.64 (all \|z\| < 1.96) |
| census vs W3 audit `delta_measured` | 116/116 ids, max relative difference 5.9e-12 |
| census vs native `sggm_census` `fraction` | 116/116 ids, max relative difference 5.9e-12 |

### Census (131 arm-rows; full table in `delta_census.md`)

| group | arm-rows | range of log2(1/delta) − log2(sqrt r) | flagged |
|:--|--:|:--|--:|
| prime, Table B | 72 | −11.5 … −0.82 | 0 |
| random char 2, Table B | 35 | −9.6 … **+1.50** | **2** |
| Koblitz one target, Table A (descent) | 6 | −16.2 … −4.7 | 0 |
| Koblitz batch, Table C (collection, aimed) | 9 | −16.2 … −7.5 | 0 |
| Koblitz batch, Table C (descent) | 9 | −16.0 … −3.2 | 0 |

**The two flagged arms.** Both are "folded, walked, base at the family optimum, m = 2"
arms. The f2m18 arm is the char-2 leader on the board.

| arm | succ/trials | delta_hat [95%] | 1/delta | sqrt r | delta_exact_upper | 1/delta_exact | in-model flag | with sqrt(r/A) | with 1/(A delta) | measured IC/rho |
|:--|--:|:--|--:|--:|--:|--:|:--|:--|:--|--:|
| icv1-f2m15-t131 balanced | 21/7590 | 0.00277 [0.00181, 0.00423] | 361 | 128 | 0.00435 | 230 | yes | yes | yes | 15.1 |
| icv1-f2m18-t393 balanced | 24/6677 | 0.00359 [0.00242, 0.00534] | 278 | 181 | 0.00523 | 191 | yes | yes | **no** | 10.6 |

- **Agreement with the native bin.** The native bin marks these two arms `permissive`, with
  the flag `kill_measured_only`. It uses delta_used = max(c·capacity, f) with c = h, where
  h = 2 for f2m15 and h = 8 for f2m18. That capacity is 3.4x and 28x the exact ceiling the
  round-5 ledger already records. On the exact ceiling the flag no longer rests on the
  measurement alone. Only the loose c = h bound rescues these two arms.
- **f2m18 is marginal.** It passes the plain test and the sqrt(r/A) test. It fails the
  weaker 1/(A delta) test.

### Why the census cannot kill anything new

- **Cost is at least the trial count.** On all 107 Table-B rows the measured whole-process
  IC cost per solve is at least 1.135x the trials per solve. This was checked from
  `delta_census.json` and the board's repetitions; the minimum is on the f2m27 balanced arm.
- **So the flag implies a loss to rho.** Trials per solve are at least relations/delta,
  which is at least 1/delta. If 1/delta > sqrt(r), the measured cost already exceeds
  sqrt(r), which is above the matched rho cost up to rho's constant. The flag therefore
  fires only on arms whose IC/rho column already says they lose (15.1x and 10.6x).
- **The model charges nothing for search.** Every arm that loses to rho with
  1/delta << sqrt(r) loses on the cost per trial: S3/S4 solves, table lookups and
  canonicalisation. The SGGM charges these as free star evaluations.
- **The board's IC losses are invisible to the model.** For example, every m = 3 arm has
  delta ≈ 1 and 1/delta ≈ 1, yet IC/rho is 6–200x.
- **Same split as the W3 audit.** W3 found the model "separates sparse from dense
  configurations and cannot see the dense ones". This census confirms it with exact
  counts and intervals.

**Koblitz descent cross-check.** The measured descent density matches the naive count
C(|F|+s−1, s)/r within the interval on every one-target row. Examples:

| curve | measured delta | counted delta |
|:--|--:|--:|
| n47 | 0.232 | 0.228 |
| n61 | 4.57e-6 | 4.68e-6 |

So the descent rows sit 3–16 bits on the permissive side. By the same counting, an m = 2
descent at n = 131 escapes the flag only with |F| ≳ (2·sqrt r)^(1/2), about 2^32.8 points
(derived here, not measured).

### Rows lacking the records needed

- **Algebraic m = 2 linear ladder** (`research/ic_m2_linear_ladder_20261024/`). The records
  give trials per solve but no relation count. The census shows only the report's model
  delta = 2^(2d−n−2). On that model the n = 13 and n = 19 (a = 0) rungs are flagged, which
  is no surprise since measured IC/rho there is 3.6x and 48x.
- **Leaderboard component and diagnostic sections with relation counts but no
  sampled-target denominator:** `f4_fp_ic`, `jv_cover_linear_stage`, `postgb_linear_stage`,
  `quartic_polynomial`, `quartic_thin`, `quartic_dense`, `ghs_weak_n4`,
  `ghs_weak_relstage`, `conductor_gap_count`, `f6_small_cold`, `native_tournament_pilot`.
  None has a Table A–C row.
- **`n83_image_closed_degree2`.** It records useful_relation_probability = 0, so it is
  trivially flagged.
- **The six ecbench session arms** (`research/ecbench_factor_bases_20261013/sessions/`) are
  covered by the native bin, which finds 5 kills there. This census does not read them.

## Verdict

**KILLED** as a kill test. NARROWED in one respect.

- **Why killed.** The census runs, and its controls pass. It flags only 2 of 131 arm-rows,
  and both already lose to rho on measured cost. It is provably unable to flag an arm
  whose trials per solve are below sqrt(r). So it cannot replace or anticipate the
  measured IC/rho column, and the thesaurus's "cheapest kill test for every IC row"
  premise is refuted.
- **What is left open.** One definitional fix: use the exact ceiling where it is recorded.
  That fix moves the two small char-2 balanced arms from `permissive` to in-model `kill` in
  the native bin.
- **ECC2K-130 / n = 73, 83.** The census cannot settle the structural question before
  engineering, contrary to the thesaurus's suggestion. The arms there are dense in the
  model (delta → 1), and their cost is entirely the decomposition search the SGGM does
  not charge.

## Next action

These are for the parent. None of them is in this directory.

1. Do **not** land `delta_census.py` as `tools/ic/delta_census.py` (AGENTS.md "no
   Python"). Port its two additions into `src/bin/sggm_census.rs`:
   - the exact-ceiling delta, `decomposition_probability_ceiling_exact` + inputs, from
     the round-5 ledger, as an alternative to c = h capacity;
   - the Koblitz descent and one-target delta rows from `descent_trials_per_target` and
     v9 `online_trials_mean`.

   Then add `--check` regressions against `delta_census.json` (131 rows).
2. Record in the thesaurus entry and in T23 that the delta-census is a closed instrument.
   Its kill power is a subset of measured IC/rho. Point it at `sggm_census` as the tool
   of record.
3. If a binding lower bound is still wanted, it has to charge the star evaluations. That
   is a different model and not this lead.

## Files

| file | what |
|:--|:--|
| `delta_census.py` | the census (cross-check instrument; Python, not for landing as a tool) |
| `delta_census.json`, `delta_census.md` | census output, 131 arm-rows + ladder + lacking-records list |
| `toy_control.py`, `toy_control.json` | positive/calibration/A/A control on the toy curve |
| `seeds.json` | frozen seed manifest (policy isogeny-labs/experiment-seeds/v1) |
| `crosscheck_w3.py`, `crosscheck_w3.json` | instrument A/A vs W3 Rust audit |
| `crosscheck_native.py`, `crosscheck_native.json` | instrument A/A vs native `sggm_census` |
| `replay.sha256` | hashes of the replayed outputs (identical to the first run) |

Reproduce from the repository root (Python 3.13):
`python3 -I research/sggm_delta_census_20261202/delta_census.py && python3 research/sggm_delta_census_20261202/toy_control.py && python3 -I research/sggm_delta_census_20261202/crosscheck_w3.py && python3 -I research/sggm_delta_census_20261202/crosscheck_native.py`.

## Sources checked

- `workspace:docs/ic-thesaurus/structure-generic.md`: entry "Structured-GGM delta-fraction
  bound", open-leads row 1, gap 12, proposal 3.
- `RESEARCH_IC_LEADS_ASSESSMENT_20261018.md`: T23 (l.156) and section 5.5.
- `research/lit2026_w3_ggm_audit_20261011/README.md` and `reports/run-20261011T2012Z/table.json`:
  the delta mapping, the EC gap and 208 configurations. This is prior art for most of T23.
- `research/sggm_census_20261201/{README.md,SPEC.md,check-20261202.json}` and
  `src/bin/sggm_census.rs`: the native implementation of this lead, landed 2026-12-02.
- `backlog/XP-20261201-sggm-delta-census/README.md`.
- `docs/session-logs/2026-11-30.md` (l.12299, 12343: "census must be native, not Python") and
  `2026-12-01.md` (l.3493–3509, 3662: SGGM bin recorded as closed).
- `docs/ic/leaderboard.json`, `docs/ic/runs/ic-boundary-ledger-round5-2026-09-22.json`,
  `research/ic_tool_program/rule/v9/analysis.json`, `research/ic_descent_20260930/README.md`,
  `research/ic_m2_linear_ladder_20261024/REPORT.md`, and
  `src/cryptanalysis/ic_boundary.rs` (`ExactCeiling`, l.17644).
- A repo grep for `delta.census|δ-census|SGGM|2026/384`. The grep timed out partway and
  returned 18 files. All of them are covered by the items above or are paper and survey
  mentions.
- **research-kb MCP:** not available in this session. No `search_knowledge` tool was
  exposed, so no `source_id` is recorded. The novelty question is moot, since the lab's
  own native tool already implements the lead.
