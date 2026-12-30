# Plan C rerun: GHS-weak B0/B2 against a batched negation rho at mid q

Preregistration for `research/rho_reference_audit_20261121/AUDIT.md` revision 5, "Step 5 — Plan C:
row 16 (and row 28 at q = 991 and 2011), GHS-weak B0/B2 vs a batched negation rho at mid q".
Frozen before any measurement is taken. Study directory
`research/rho_audit_rerun_C_20261229`. Host L0 (shared 4-vCPU VM), at most 2 threads, pinned.

## 0. Knowledge base

`research-kb` is **unavailable** in this session: `ToolSearch` for `search_knowledge` returned no
matching MCP tool (it returned `EnterWorktree` and `WebSearch` only). No `source_id` is recorded.
The prior art used instead is read directly from the repository and cited by `repo:path`:

- `research/rho_reference_audit_20261121/AUDIT.md` (rows 16, 28; Plan C)
- `research/quartic_n4v2_20261020/{rho2.rs,v2.rs,summ2.rs,README.md}` (the instrument)
- `research/quartic_n4_20261019/{common.rs,ghs.rs}` (the counted field and curve arithmetic)
- `research/quartic_n4_la_20261021/results/summary_primary.json` (row 28, B2)
- `docs/ic/LEADERBOARD.md` L818-852 (row 28 family), L920-935 (row 16 B0 vs rho_neg)

## 1. Claim under test

The audit's question for rows 16 and 28 is whether the "IC at or below rho" reading survives an
honestly strong rho. The lever this plan tests is **batching the field inversion of the negation-map
rho walk**: the audit's estimate is that the negation map alone gives √2 and that "a K-inversion per
step priced at r_inv = 15-26 F_q mults could give another 1.2-1.6".

**Claim C.** Advancing the `rho_neg` walk in L lockstep lanes with one simultaneous (Montgomery)
inversion per round lowers the counted cost of the matched rho reference by a factor
φ > 1, large enough to move the at-risk cells of row 16 (B0, q ≤ 4051) and row 28 (B2, q = 991 and
q = 2011) across 1.

**Predictions, stated before data** (from the audit, L495-532):

- P1 (identity control): `rho_neg_lanes` at L = 1 equals `rho_neg` step for step.
- P2 (calibration control): the mean steps are about `sqrt(pi*ell/4)`.
- P3: row 16 B0 / batched rho is **near 1 at q = 8191** and **0.6-0.8 at q = 32719**.
- P4: row 16 B0 stays below 1 at w = 0 and w = 1 at q ≥ 16363 (robust).
- P5: row 28 B2 / batched rho is **about 1.1-1.4 at q = 991** and **about 0.74-1.0 at q = 2011**
  (i.e. 0.434 × 1.7-2.3).
- P6 (this session's own prior, from the arithmetic of `Kf::inv`, recorded so it can be wrong):
  because `Kf::inv` is already a Frobenius/norm inversion costing 23 F_q-mul + 1 F_q-inv, not a
  generic inversion, Montgomery batching **in K** replaces 23 mul + 1 inv by 3 K-mul = 33 mul and
  buys only φ ≈ 71/66 = 1.08 per addition at r_inv = 15; batching the F_q **norm** inversion inside
  `Kf::inv` buys φ ≈ 71/59 = 1.20 per addition. Both are then diluted by the unbatched per-run setup
  and reduced by the distinguished-point tail of L lanes, so the realised φ is predicted to be
  **1.00-1.15**, below the audit's 1.2-1.6.

## 2. Arms

All arms are the *same* walk; only how the inversion is taken differs. All are counted through the
same `Cnt` in `research/quartic_n4_20261019/common.rs`.

| arm | meaning |
|:--|:--|
| `plain` | `rho2::rho_plain`, N4's plain walk, no negation map. The published reference of **row 28** |
| `neg` | `rho2::rho_neg`, the negation-map walk (R = 32, look-ahead, snapshot cycle check, doubling escape). The published reference of **row 16** |
| `lanesK<L>` | new `rho2::rho_neg_lanes`, L lockstep lanes, one Montgomery simultaneous inversion **in K** per round: 3(L-1) K-mul + 1 K-inv. The literal Plan C arm |
| `lanesQ<L>` | new `rho2::rho_neg_lanes`, L lockstep lanes, Montgomery simultaneous inversion of the **F_q norms** inside `Kf::inv`: per lane 4 + 11 + 5 + 3 F_q-mul, shared 3(L-1) F_q-mul + 1 F_q-inv. Declared here before data as an extension of the plan, because P6 says the literal K-batching is the weaker of the two |

`lanesK1` and `lanesQ1` are the identity-control arms.

## 3. Instances

The frozen N4 instances, reproduced deterministically by `Inst::search(q, seed, 200000)` from the
committed sources — the same instance family as `docs/ic/LEADERBOARD.md` L818-852 and L920-935.

**Frozen panel** (reduced from the plan's full grid to fit the ~90 min measurement budget; the cells
dropped and why are in §7):

| grid | q | seeds | arms | runs per arm per instance |
|:--|:--|:--|:--|--:|
| G1 | 991, 2011, 4051, 8191 | 1..5 | plain, neg, lanesK16, lanesQ16 | 30 |
| G2 | 16363, 32719 | 1..5 | plain, neg, lanesK16, lanesQ16 | 20 |
| G3 (L sweep) | 991, 4051, 16363 | 1..3 | lanesK8, lanesQ8, lanesQ32, lanesQ64 | 20 |
| G4 (A/A) | 991, 4051, 16363 | 1..5 | neg | 60, split i < 30 (A) and i >= 30 (B) |
| C1 (identity) | 991, 2011, 4051, 8191 | 1..3 | neg, lanesK1, lanesQ1 | 10 |

Run index `i` selects an independent planted `k` and an independent walk seed (`seed*1000 + i`), so
the A/A split is two independent samples of one arm on one instance.

## 4. Controls

- **C1, identity.** For every (q, seed, i) in C1, `lanesK1` and `lanesQ1` must agree with `neg`
  **exactly** in `steps`, `adds`, `lookahead`, `cycles`, `cycle_adds`, `ok`, and in every counted
  field `c.mul`, `c.inv`, `c.add`, `c.lmul`, `c.hash`, `c.cmp`. Any single mismatch fails the whole
  study and no verdict is reported.
- **C2, calibration.** Per arm and q, mean `steps / sqrt(ell)` is reported against
  `sqrt(pi/4) = 0.886`. The protocol of the source study
  (`research/quartic_n4v2_20261020/summ2.rs` L221-226) excludes a rho arm at a size whose mean
  `steps/sqrt(ell)` lies outside [1.0, 1.5] (plain) or [0.75, 1.15] (neg). **That rule is applied
  here to `plain` and `neg` unchanged.** For the lanes arms the band is [0.75, 1.5] (wider on the
  high side, because L lanes carry L unfinished distinguished-point tails by construction); a lanes
  cell outside it is reported and excluded.
- **G4, A/A.** The noise floor is the A/B ratio of two independent 30-run samples of `neg` on the
  same instance. A measured φ is only called a difference if its interval excludes 1 **and** its
  point value is outside the A/A spread at the same q.

## 5. Metrics

Primary, counted and host-independent:

- `M-eq = c.mul + r_inv * c.inv + r_lmul * c.lmul`, at the **frozen** `N4V2_FIXED = 15, 1.1`
  (r_inv = 15, r_lmul = 1.1). This is the whole-run cost, exactly as
  `research/quartic_n4v2_20261020/summ2.rs` L208 defines it, including the per-run setup
  (target and partition-point scalar multiplications), which is unbatched in every arm.
- Secondary sensitivity: the same M-eq at the measured `r_inv` of the published studies
  (r_inv ≈ 19.4 at q = 8191 in `quartic_n4_la_20261021/results/summary_primary.json`,
  r_inv ≈ 24.3 at q = 32719 here). Higher r_inv favours batching.

Secondary and **unverified** (shared host, another agent running): `wall`, `cpu`.

## 6. Analysis, frozen

1. Per (arm, q): pool the runs of all seeds of that q. Report mean M-eq with a 2000-resample
   bootstrap 95% interval over runs, mean steps/sqrt(ell), and the ok count. Failed and timed-out
   runs are retained in the raw data and counted in `ok`; mean M-eq is over successful runs only
   (the source study's convention).
2. **Strong-rho factor.** φ_arm(q) = mean M-eq(reference arm) / mean M-eq(arm), reference `neg` for
   row 16 and `plain` for row 28, with a paired bootstrap 95% interval (resample run indices of both
   arms independently, 2000 times).
3. **Exact repricing** of the published cells (the IC side is unchanged by a rho-side law change, so
   no IC run is taken; this is the convention of AUDIT.md Plan B step 1 and
   `research/ic_genus2_16_speedup_20261117/P1/PROTOCOL.md` L40-44):
   `ratio_new(q, w) = ratio_published(q, w) * φ_best(q)`, where φ_best(q) is the largest φ over the
   batched arms at that q that passes C2. The interval is the outer product of the published
   interval and φ's bootstrap interval.
   Published inputs, quoted before data:
   - row 16, B0 vs `neg`: `docs/ic/LEADERBOARD.md` L927-929 —
     q = 4051: 1.19 [1.09, 1.3] (w=0), 0.51 [0.47, 0.554] (w=1);
     q = 65479: 0.403 [0.361, 0.453] / 0.192 [0.173, 0.217].
   - row 16, B0 vs `plain`: `docs/ic/LEADERBOARD.md` L822-828 and
     `research/quartic_n4v2_20261020/results/summary.json` — q = 991: 1.69 [1.49, 1.91];
     2011: 1.08 [0.966, 1.21]; 4051: 0.735 [0.662, 0.816]; 8191: 0.477 [0.438, 0.522];
     16363: 0.384 [0.347, 0.425]; 32719: 0.334 [0.302, 0.374] (all w = 0).
   - row 28, B2 vs `plain`: `research/rho_reference_audit_20261121/AUDIT.md` L145, L292 —
     q = 991: 0.791; q = 2011: 0.434 [0.388, 0.485]; q = 4051: 1/3.9 = 0.256; q = 32719: 0.082
     (w = 0 readings; the source report gives no band table).
4. **Reproduction check.** This session's measured mean M-eq for `plain` and `neg` is compared with
   the published `rho_meq` of `research/quartic_n4v2_20261020/results/summary.json` and
   `research/quartic_n4_la_20261021/results/summary_primary.json` at the same q, at those studies'
   own r_inv. A disagreement above 15% is reported and weakens every conclusion that rests on the
   published IC side.

## 7. Decision rules, frozen, in the audit's terms

For each cell (row, arm, q), on the repriced interval of step 6.3:

- **REVERSED** — the repriced IC/rho interval lies entirely **above 1** at w = 0 *and* at w = 1
  (the §5a band rule: a cell is ranked only where the order holds across the GAE band).
- **SURVIVES** — the repriced interval lies entirely **below 1** at w = 0 *and* at w = 1.
- **UNRESOLVED** — the repriced interval contains 1 at either end of the band, or the two ends
  disagree in sign. The point ratio is reported as the distance remaining.
- **NOT DECIDED BY BATCHING** — the study-level verdict, taken when the best batched arm is **not
  faster than the unbatched reference**: φ_best(q) ≤ 1, or φ_best(q)'s interval contains 1, or
  φ_best(q) lies inside the A/A spread, at every at-risk q of the panel. Then every cell keeps the
  standing AUDIT.md revision 5 gives it, and the remaining lever is named.

The study verdict is the worst case over the at-risk cells: row 16 at q ≤ 4051 and row 28 at
q = 991 and q = 2011.

**Cells dropped from the plan's grid, and why** (frozen here, before data):

- q = 65479 and above, both rows: AUDIT.md revision 5 already calls these ROBUST with a margin of
  about 2.9 at w = 1 against F_high = 2.3 (L38-41), and P6 predicts φ ≤ 1.15, which cannot move
  them. One repriced number is still reported for q = 65479 from the published ratio, without a run.
- Re-running the B0 and B2 **IC** arms: the IC side is untouched by a rho-side change, so the
  published IC M-eq is reused and only the rho side is re-measured (step 6.3). This is the single
  largest saving and it is why the panel fits in the budget.
- L = 128 and above: `rhopar`-scale lane counts are outside the plan's L = 16-64 range.

## 8. Code and binaries

- Change: `rho2::rho_neg_lanes`, `batch_inv_k`, `batch_inv_q`, `add_batch` added to
  `research/quartic_n4v2_20261020/rho2.rs`; the `lanesK<L>` / `lanesQ<L>` arms added to
  `rho_cmd` in `research/quartic_n4v2_20261020/v2.rs`. No other repository file is edited.
- Build: `rustc --edition 2021 -O v2.rs -o $SCRATCH/v2`, `CARGO_TARGET_DIR` not used (direct
  `rustc`, as `research/quartic_n4v2_20261020/README.md` L163 specifies); scratch is
  `/tmp/claude-0/s/980096273447/scratchpad/reruns/C/`.
- The sha256 of the sources and of the binary are in `FROZEN.sha256`.
- Execution: `python3 tools/benchrec.py run benchmarks/records/20261127T0609Z-rho-audit-rerun-ghs-weak-batched-row16.json ./run_C.sh`, pinned with `taskset -c 2` and `taskset -c 3` (two threads).

## 9. Pilot runs (taken before the freeze, declared, not used in any verdict)

To size the panel, 24 runs at q = 991 seed 1 of `neg`, `lanesK16`, `lanesQ16`, `lanesK64`, and
3 runs each of `neg`/`lanesK1`/`lanesQ1`/`lanesK16`/`lanesQ16` at q = 991 seed 1, and 2 runs of
`plain`/`neg`/`lanesQ16` at q = 32719 seed 1, were executed while the lane code was being written.
They are retained at
`/tmp/claude-0/s/980096273447/scratchpad/reruns/C/pilot/` and copied into `raw/pilot/`.
They are **excluded from the analysis**. They are the reason L = 8 was added to G3 and why
q = 65479 was dropped.
