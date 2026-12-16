# Is the AP-chain relation-matrix deviation at m = 2 an artifact? Order, selection, duplicate-target, step and coverage controls (follow-up to isogeny-labs/crypto#8148)

Status: complete. Every number below is an unverified assertion `[pcc:unverified]` (no `PCC-*` id is minted: this study
builds no coordinate-input evaluator). Every table carries the tag in its caption; the cells are means over 10 seeds
unless stated. Toy sizes only (14–22 bit prime-order curves, `j ≠ 0, 1728`); no sub-rho, speed-up, solver or NIST-size
claim is made or implied; the cold end-to-end cost of anything here is **unknown, never zero**.

## Decision

**reproduced adverse effect (open lead)** — in the frozen vocabulary of `PROTOCOL.md`: **survives the controls**.

- **Replicated (rule R passes).** `ap_chain` at `m = 2` has a much smaller giant component than `iid` at every size:
  `d = −5.3, −6.0, −12.8, −27.4, −18.1` at 14/16/18/20/22 bits (primary) and `−5.8, −6.4, −7.8, −26.7, −18.4`
  (held-out confirm), negative at 4 of 4 frozen sizes and 5 of 5 overall in both panels `[pcc:unverified]`. The rank
  deficit reported by #8148 replicates in sign at every size against both nulls; its standardized size is
  `−2.6, −1.9, −1.6, −3.7, −6.2` against `iid` (primary) and `−1.8, −2.4, −2.3, −3.7, −4.9` (confirm), so `|d| ≥ 3`
  only at 20 and 22 bits `[pcc:unverified]`.
- **No control explains it.** Order: **not the cause** — the same targets in shuffled order (`ap_reorder`) give the
  same matrices up to the quota boundary (`|d| ≤ 1.04` against `ap_chain` over 75 comparisons) and deviate from
  `iid` exactly as `ap_chain` does `[pcc:unverified]`. Duplicates: **not the cause** — 49 of 50 primary and 50 of 50
  confirm `ap_chain` cells probe no duplicate `±`-class at all and every one of them shows the deviation at
  `z ≤ −3` against its own cell's `iid` `[pcc:unverified]`; the frozen *exact* form of A2 is nevertheless **not met on
  the primary panel** (one cell, see A2). AP code path: **clean** — `ap_nonconsec` is within noise of `iid` on all 75
  comparisons in both panels (largest `|d| = 1.20`) `[pcc:unverified]`. Step: **step-independent** — `T = G` and
  `T = [2]G` both deviate from `iid` at every size and do not differ from `ap_chain` (`|d| ≤ 0.91`) `[pcc:unverified]`.
  Coverage: **not explained** — the `ap_chain`/`iid` ratio of `giant/n_cols` falls from 0.335 to 0.161 across the
  density sweep and `|d| = 29.6` at the highest coverage `[pcc:unverified]`.
- **What the effect is and is not.** It lives on the connectivity channel (giant component, component count, balanced
  components) and on exact rank, where the deficit is 4–7 % of the rank per row at every size `[pcc:unverified]`. It
  does **not** live on the two statistics the lead brief's falsifier names: 2-core rows (`|d| ≤ 1.18` primary,
  `≤ 0.70` confirm) and Markowitz SGE multiplications (`|d| ≤ 1.14`, `≤ 1.32`), with or without the order control
  `[pcc:unverified]`. The brief's falsifier therefore does **not** fire as written, while its second instrument — the
  `m = 2` connectivity statistic with its power check — shows the effect at every size under every control.
- **Consecutiveness is what matters (and is the lead).** A random 5–10 % subset of the *same* AP window
  (`ap_shuffled`) behaves like `iid` (`|d| ≤ 1.10` on `giant`), so the deviation is a property of the *consecutive*
  target set, not of the window's coset `[pcc:unverified]`. The frozen A1 rule text, read on the frozen arm
  `ap_shuffled`, outputs "order is the cause"; that reading conflates order with consecutiveness (`PROTOCOL_ADDENDUM.md`
  §3), and both readings are reported.
- **Mechanism (post hoc, labelled, decides nothing).** 55–57 % of `ap_chain` rows are implied by another row through
  a weight-2 relation of a step multiple `[k]T` (`k ≤ probes`) — the hypothesis of the Lean lemma `shift_support_edge` —
  against 0 % for a wrong step `[pcc:unverified]`. The rows come in complete bipartite blocks between the step-orbit
  clusters of the factor base, so the 525 rows of an 18-bit matrix connect only 121 orbit-cluster pairs where the
  same rows of `ap_shuffled` connect 317 `[pcc:unverified]`. This is the formal content of #8148's conjecture ("a
  fixed difference `T` makes every pair of consecutive AP targets satisfy a relation among factor-base points"),
  and it predicts every control's outcome, including the step-independence and the orbit degree ≈ 2.5 measured at all
  five sizes `[pcc:unverified]`. The next test is named below.

## The deviation under test, quoted from isogeny-labs/crypto#8148

`research/prime_correlated_la_spectral_20261213/REPORT.md` (merged `73e3f263d9`), "Decision": "`ap_chain` at m = 2 has a
lower rank over `F_n` than both nulls (−3.1 to −4.1 sd at p ≥ 65537 in the primary panel, −2.3 to −5.0 sd in the
confirm panel) and, post hoc, a much smaller giant connected component of the signed relation graph (≈ 100 columns
against ≈ 375 at p = 262147). It is adverse for linear algebra (fewer independent relations from the same number of
rows) ... and it is unexplained." Its "Post-hoc addendum" ends: "I do not have a mechanism." `[pcc:unverified]`

This study reproduces both statistics under an independent root, harness and statistics set: at `p = 262147` the
`ap_chain` giant is 74.8 ± 32.7 against `iid` 376.6 ± 6.6 (primary) and 119.5 ± 46.0 against 376.5 ± 7.6 (confirm)
`[pcc:unverified]`.

## Question and design

Is the deviation an artifact of (A1) the **order** in which targets are probed, (A2) **duplicate targets**, (A3) the **AP
code path**, (A4) the **step** `T`, or (A5) the factor-base **coverage** — or does it survive all five? Frozen before any
statistic was measured: `PROTOCOL.md` (sha256 `9ccbbd3e…`) and `SEEDS.json` (`7581274d…`) at commit `8a7353d641`;
post-freeze additions in `PROTOCOL_ADDENDUM.md` §1–§9, none of which changes a frozen rule, seed or instance. Rust only
(`native/apctl`, zero dependencies); no Python was written for this study.

Instances (public synthetic toy curves, ordinary, prime order `r`, `j ≠ 0, 1728`; the four 14–20 bit curves are #8148's,
recomputed and asserted by the crate; the 22-bit rung is new) `[pcc:unverified]`:

| p | bits | b | r | n_cols | rows | δ |
|---|---|---|---|---|---|---|
| 16381 | 14 | 12 | 16493 | 160 | 200 | 3.085 |
| 65537 | 16 | 73 | 65983 | 260 | 325 | 2.041 |
| 262147 | 18 | 16 | 262027 | 420 | 525 | 1.343 |
| 1048573 | 20 | 20 | 1046993 | 700 | 875 | 0.935 |
| 4194301 | 22 | 13 | 4196809 | 1200 | 1500 | 0.686 |

Panel design: 10 seeds per `(p, arm)` (primary, reps 0–9, decides) and 10 held out (confirm, reps 10–19); density
sub-panel at `p = 262147`, `n_cols ∈ {210, 297, 420, 594, 840}`, 5 seeds `[pcc:unverified]`. Arms: `iid`, `iid_AA`
(A/A, independent root), `er_null`, `ap_chain`, `ap_shuffled`, `ap_dedup`, `ap_nonconsec`, `ap_step_g`, `ap_step_2g`,
`ap_step_fb`, `ap_cycle` (descriptive only), `ap_reorder` (the literal order control), `planted_block`, `planted_star`.
`d = (mean_a − mean_b)/sqrt((sd_a² + sd_b²)/2)`, n−1 standard deviations; a decision rule reads `|d| ≥ 3`. All
statistics are exact integers or exact ratios (no floating-point statistic). Identity I (`rank = non-isolated columns −
balanced components`, char ≠ 2) is computed two ways — union-find with switching parity, and exact elimination over
`F_r` — and a mismatch voids the cell.

## Decisions on the frozen rules

Read on the primary panel; the confirm panel replicates and is reported beside `[pcc:unverified]`.

| rule | reading | primary | confirm |
|---|---|---|---|
| **R** replication | `ap_chain` vs `iid` on `giant`, `d ≤ −3` | **replicated**: 4/4 frozen sizes, 5/5 all | replicated: 4/4, 5/5 |
| **A1** order (addendum: on `ap_reorder`) | `ap_reorder` vs `ap_chain` / vs `iid` on `giant` | **order is not the cause**: within noise 4/4 (`d = 0.01, 0.12, 0.00, 0.00`), deviating from `iid` 4/4 (`−5.3, −5.1, −12.8, −27.4`) | not the cause: 4/4, 4/4 |
| A1, frozen text on `ap_shuffled` | `ap_shuffled` vs `ap_chain` / vs `iid` | "order is the cause": within noise of `iid` 4/4, deviating from `ap_chain` 4/4 | same |
| A1, consecutiveness | same numbers, other question | **consecutiveness is needed**: a random subset of the window behaves like `iid` (`|d| ≤ 1.10`) | same (`|d| ≤ 1.33`) |
| **A2** duplicates, exact form | `dup_targets = 0` in every `ap_chain` cell | **not met**: 1 cell of 50 (`p = 262147`, rep 4: 126 of 501 probes; giant 14, rank 290) | met: 0 of 50 |
| A2, per cell | duplicate-free cells with `giant ≤ mean_iid − 3 sd_iid` | 49 of 49 | 50 of 50 |
| A2, statistical form | `ap_dedup` vs `ap_chain` on `giant` | `d = 0` at every size — **vacuous**: `ap_dedup`'s matrices are byte-identical to `ap_chain`'s in 50 of 50 cells (a duplicate probe adds no row) | identical, 50 of 50 |
| **A3** AP code path | `ap_nonconsec` vs `iid`, every statistic | **clean**: 0 of 75 comparisons at `|d| ≥ 3` (max 1.20) | clean: 0 of 75 (max 1.15) |
| **A4** step | `ap_step_*` vs `iid` and vs `ap_chain` on `giant` | **step-independent**: `T = G`: `−10.3, −4.4, −11.8, −21.1, −19.8` vs `iid`, `|d| ≤ 0.71` vs `ap_chain`; `T = [2]G`: `−4.8, −6.3, −8.3, −13.1, −14.9` vs `iid`, `|d| ≤ 0.91` vs `ap_chain` | step-independent |
| **A5** coverage (density panel) | `ap_chain`/`iid` ratio of `giant/n_cols` vs δ | **not explained by coverage**: 0.335, 0.268, 0.361, 0.277, 0.161 at δ = 0.34 … 5.38; `|d| = 29.6` at the top | — |
| power, frozen rule | `planted_block` on `giant` vs both nulls, every cell | **met**: 5/5, 5/5 (`|d| = 39–86`) | met: 5/5, 5/5 |
| power, addendum rule | adds `planted_star` on `components` | **not met**: vs `iid` 3/5, vs `er_null` 2/5 | not met: 2/5, 3/5 |
| calibration A/A | `iid_AA` vs `iid`, 75 comparisons | `|d| ≥ 1`: 1; `≥ 2`: 0; `≥ 3`: 0 | 2; 0; 0 |
| harness | identity I, shortfalls | 0 mismatches in 700 matrices; 0 shortfalls outside `ap_cycle` | 0; 0 |

**A2, stated plainly.** The frozen exact form ("duplicates are excluded iff `dup_targets = 0` in every primary `ap_chain`
cell") is not satisfied on the deciding panel: one cell of fifty hit a window in which `R_i = −R_j` for `i + j` in a short
range, so 126 of its 501 probes were `±`-twins of earlier probes `[pcc:unverified]`. The corroborating statistical form
cannot repair that, because it is a tautology here: a duplicate probe contributes exactly the rows of its earlier twin,
which are already present, so `ap_dedup` reproduces `ap_chain`'s matrix byte for byte — in that cell too. What the data
do show is that duplicates are not the cause: every duplicate-free cell (49 of 50 primary, 50 of 50 confirm) carries the
deviation at `z ≤ −3`, and the held-out panel satisfies the exact form. The verdict "excluded" is therefore read from the
per-cell evidence and the confirm panel, not from the frozen exact form on the primary panel, and this is recorded in
`PROTOCOL_ADDENDUM.md` §7.2.

**A1, stated plainly.** The frozen control `ap_shuffled` shuffles the whole window, but the harvest stops at the row
quota, so it probes a random subset of the window rather than the same targets in another order. The frozen rule text
applied to it says "order is the cause" — which would be the wrong conclusion: `ap_reorder` (exactly the targets
`ap_chain` probed, shuffled) reproduces `ap_chain`. What `ap_shuffled` removes is consecutiveness, and consecutiveness
is what the deviation needs. The frozen thresholds, statistic and sizes are unchanged; only the arm the rule is read on
was corrected, before the panels ran (`PROTOCOL_ADDENDUM.md` §3), and both readings are kept.

**Power, stated plainly.** The frozen power rule (block-diagonal control on `giant`) is met at every cell in both panels,
so the `giant` channel — the one every connectivity rule reads — has power. The addendum's stricter rule fails because
the star control's declared statistic, `components`, has a floor: a star has exactly 1 component while the nulls sit at
2.6 ± 1.65 (14 bits) to 14.0 ± 3.68 (22 bits), so `|d|` is 1.37 at 14 bits and 2.2–2.35 against `er_null` at 14, 16 and
20 bits `[pcc:unverified]`. On `giant` the star separates at 3 of 5 cells (post hoc reading) `[pcc:unverified]`. The
`components` statistic enters no decision rule; the addendum's verdict "instrument lacks power" is reported as its own,
narrower statement about that statistic.

## Raw outcome (primary panel; means over 10 seeds; `[pcc:unverified]`)

| p | arm | rank | giant | comps | balanced | 2-core rows | SGE muls | probes |
|---|---|---|---|---|---|---|---|---|
| 16381 | iid | 146.8 | 143.8 | 2.6 | 1.6 | 157.2 | 295 | 66 |
| 16381 | er_null | 144.4 | 142.9 | 2.4 | 1.4 | 162.2 | 307 | — |
| 16381 | ap_chain | 137.8 | 60.2 | 9.2 | 8.1 | 161.1 | 283 | 64 |
| 16381 | ap_reorder | 138.1 | 60.5 | 9.0 | 7.9 | 160.6 | 285 | 64 |
| 16381 | ap_shuffled | 146.8 | 144.3 | 2.7 | 1.7 | 161.0 | 296 | 64 |
| 16381 | ap_nonconsec | 145.3 | 143.4 | 2.6 | 1.6 | 160.6 | 298 | 66 |
| 16381 | ap_step_g (= ap_step_fb) | 134.8 | 47.6 | 11.0 | 9.2 | 159.6 | 298 | 66 |
| 16381 | ap_step_2g | 138.9 | 58.6 | 10.1 | 8.5 | 158.7 | 271 | 66 |
| 65537 | iid | 237.0 | 232.0 | 4.2 | 3.2 | 256.3 | 481 | 157 |
| 65537 | ap_chain | 225.9 | 84.7 | 15.7 | 15.0 | 259.0 | 453 | 156 |
| 65537 | ap_reorder | 226.2 | 89.1 | 15.3 | 14.6 | 258.6 | 447 | 155 |
| 65537 | ap_shuffled | 234.1 | 230.1 | 4.0 | 3.0 | 263.4 | 548 | 161 |
| 65537 | ap_step_2g | 224.4 | 88.6 | 15.9 | 14.8 | 261.0 | 456 | 161 |
| 65537 | ap_step_g (= ap_step_fb) | 227.6 | 109.2 | 13.7 | 12.8 | 262.0 | 448 | 159 |
| 262147 | iid | 381.3 | 376.6 | 5.0 | 4.0 | 417.4 | 894 | 383 |
| 262147 | ap_chain | 354.0 | 74.8 | 31.7 | 30.6 | 420.7 | 749 | 397 |
| 262147 | ap_reorder | 354.0 | 74.8 | 31.7 | 30.6 | 421.2 | 743 | 396 |
| 262147 | ap_shuffled | 380.4 | 356.8 | 6.3 | 5.2 | 417.5 | 778 | 384 |
| 262147 | ap_step_2g | 368.0 | 110.7 | 24.2 | 22.5 | 409.0 | 735 | 400 |
| 262147 | ap_step_g (= ap_step_fb) | 362.7 | 87.8 | 25.0 | 23.3 | 422.7 | 725 | 393 |
| 1048573 | iid | 635.2 | 624.6 | 8.9 | 7.8 | 696.0 | 1429 | 946 |
| 1048573 | ap_chain | 608.2 | 127.1 | 39.1 | 38.4 | 683.3 | 1187 | 935 |
| 1048573 | ap_reorder | 608.2 | 127.1 | 39.0 | 38.3 | 683.4 | 1180 | 934 |
| 1048573 | ap_shuffled | 634.9 | 624.3 | 8.8 | 7.7 | 696.8 | 1205 | 917 |
| 1048573 | ap_step_2g | 604.9 | 133.2 | 39.6 | 38.1 | 690.5 | 1208 | 938 |
| 1048573 | ap_step_g (= ap_step_fb) | 610.4 | 123.5 | 38.0 | 36.5 | 700.5 | 1227 | 958 |
| 4194301 | iid | 1091.2 | 1074.8 | 14.0 | 13.0 | 1184.0 | 2358 | 2188 |
| 4194301 | ap_chain | 1028.9 | 160.8 | 67.6 | 66.8 | 1193.0 | 2100 | 2206 |
| 4194301 | ap_reorder | 1028.9 | 160.9 | 67.5 | 66.7 | 1192.6 | 2087 | 2205 |
| 4194301 | ap_shuffled | 1084.1 | 973.6 | 19.5 | 18.3 | 1184.3 | 2025 | 2164 |
| 4194301 | ap_step_2g | 1017.8 | 151.5 | 81.9 | 80.8 | 1188.4 | 2175 | 2184 |
| 4194301 | ap_step_g (= ap_step_fb) | 1034.8 | 161.8 | 71.2 | 69.4 | 1177.4 | 2122 | 2201 |

Standardized differences against `iid` (`ap_chain` unless stated), in size order 14/16/18/20/22 bits `[pcc:unverified]`:
`giant` `−5.27, −6.01, −12.79, −27.43, −18.09`; `components` `+3.21, +5.47, +1.96, +6.14, +11.48`; `rank`
`−2.62, −1.87, −1.57, −3.72, −6.22`; `cols_touched` `−0.63, +0.12, −0.10, +0.51, −0.82`; `probes`
`−0.43, −0.18, +0.43, −0.40, +0.39`; `core_rows` `+0.71, +0.35, +0.20, −1.18, +0.51`; `sge_muls`
`−0.27, −0.29, −1.00, −1.14, −0.90`; `consec_overlap` `+0.46, +0.35, −0.13, +0.15, +0.39`. Against `er_null`:
`giant` `−5.27, −6.08, −12.81, −27.08, −17.93`; `rank` `−2.12, −2.18, −1.64, −4.18, −5.82`. Rank per row:
`iid` 0.734 / 0.729 / 0.726 / 0.726 / 0.727 against `ap_chain` 0.689 / 0.695 / 0.674 / 0.695 / 0.686 — a deficit of
6.1 / 4.7 / 7.2 / 4.3 / 5.7 % `[pcc:unverified]`. Giant over `n_cols`: `iid` 0.899 / 0.892 / 0.897 / 0.892 / 0.896
against `ap_chain` 0.376 / 0.326 / 0.178 / 0.182 / 0.134 `[pcc:unverified]`.

The confirm panel gives the same picture (`giant` `d = −5.78, −6.36, −7.80, −26.67, −18.37`; `core_rows` `|d| ≤ 0.70`;
`sge_muls` `|d| ≤ 1.32`; `ap_reorder` vs `ap_chain` `|d| ≤ 0.47` over 75 comparisons) `[pcc:unverified]`. Welch and
permutation p-values are in `results-summary.json` and are not used for any decision; p-values are read against the
A/A counts, never against 0.05.

## The lead brief's predictions and falsifier

The brief (`briefs/LEAD_G_APCHAIN.md`) pre-registered two predictions and one falsifier. All numbers in this section are
`[pcc:unverified]`.

- **P1 — "the duplicate rate is 0 for full-order `T` and explains the deviation where `ord(T)` is small."** The
  antecedent is vacuous on these instances: every curve has prime group order, so every `T ≠ O` has order exactly `r`
  and the small/medium order classes do not exist (`PROTOCOL_ADDENDUM.md` §1). What can be read: the duplicate rate
  *is* 0 for full-order `T` in 99 of 100 `ap_chain` cells (126 of 501 probes in the hundredth), and the deviation is
  present in every duplicate-free cell; the constructed analogue of a small-order stream, `ap_cycle` (the window visited
  cyclically over its first `rows/16` points), forces duplicates at every cell (3188 to 23907 per matrix) and is short
  by construction (34.6 to 68.1 rows obtained against 200 to 1500 wanted), so it is reported descriptively and enters
  no comparison. P1's second half is untestable here and is not claimed.
- **P2 — "with order and selection controls applied, `ap_chain` is within 1 sd of `iid` on every statistic at both
  sizes."** False on the connectivity channel with and without the order control (`giant`, `components`, `balanced`:
  `|d|` 2–27 at every size; `rank`: `|d| ≥ 3` at 20 and 22 bits); true on 2-core rows, SGE muls, probes, columns touched
  and `consec_overlap` (`|d| ≤ 1.3` everywhere, both panels, `ap_reorder` included). The selection control of the brief
  (`ap_offset`, "each target probed with an independent random-walk restart") has no counterpart in this study's
  exhaustive harvest; its A/A form `ap_nonconsec` is distributionally `iid` by construction and removes the deviation by
  definition.
- **Falsifier of P2 — "the deviation persists under (2) and (3) at ≥ 3 sd on 2-core or SGE muls at both sizes."** It
  does **not** fire as written: on 2-core rows and SGE muls the deviation never reaches `|d| = 3` in either panel, under
  either control (`core_rows`: `−1.18 ≤ d ≤ 1.21`; `sge_muls`: `−1.32 ≤ d ≤ 1.10`). The deviation that persists under
  the order control (2) is on `giant`, `components` and `rank`. The brief's decision rule was written on the wrong
  statistics for this effect; the decision above rests on the frozen `PROTOCOL.md` rules (giant channel, power met),
  not on a re-reading of the brief's falsifier.

**Reading of the decision word.** "explained artifact" would require one of the five controls to remove the deviation;
none does. "not reproduced" is excluded by rule R at 10 of 10 sizes across two panels. "inconclusive" would require a
rule to be inconclusive or the instrument to lack power on the channel read; rule R, A3, A4 and A5 are decisive, A1 is
decisive on the addendum's control (and its frozen-arm reading is reported), the power rule on `giant` is met, and the
one frozen form that failed (A2's exact form on the primary panel) is answered by 99 duplicate-free cells that carry
the deviation. The remaining word is the one above.

## Mechanism (post hoc, labelled; decides nothing)

Chosen after the panels were read (`PROTOCOL_ADDENDUM.md` §7.6); every number is from
`results/addendum/posthoc.json` over the primary reps and is `[pcc:unverified]`. It is reported because #8148 named
the absence of a mechanism as its open thread, and because the brief asks to characterise an effect that survives the
controls.

**The link relation.** Two rows of targets `R_0 + [j]T` and `R_0 + [j']T` are *linked* when they share one column with the
same sign and their other signed terms `σ P_v`, `τ P_u` satisfy `σ P_v − τ P_u = ±[j' − j]T`. A linked row is implied
by the row it links to: given `R = σ P_u + τ Q` and `[k]T = σ P_v − σ P_u`, the target `R + [k]T` decomposes as
`σ P_v + τ Q`. This is the hypothesis of the Lean lemma `shift_support_edge` (a row for `R` and the shifted row for
`R + T` agree off the support of the step's relation). Connected components of the link graph on rows are *blocks*,
and the number of blocks is the number of independent relations the harvest produced.

| p | rows | blocks | linked fraction | wrong step | largest block (rows) | orbit degree | orbit clusters / largest | cluster pairs, `ap_chain` | cluster pairs, `ap_shuffled` | seed-graph giant | full giant |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 16381 | 200 | 87.2 | 0.564 | 0.000 | 11.6 | 2.46 | 46 / 13.5 | 49.6 | 143.9 | 12.2 | 60.2 |
| 65537 | 325 | 145.0 | 0.554 | 0.000 | 11.1 | 2.41 | 76 / 12.6 | 82.2 | 209.6 | 14.9 | 84.7 |
| 262147 | 525 | 225.2 | 0.571 | 0.000 | 16.3 | 2.61 | 118 / 15.5 | 121.0 | 316.9 | 12.9 | 74.8 |
| 1048573 | 875 | 379.4 | 0.566 | 0.000 | 14.3 | 2.52 | 203 / 18.2 | 216.2 | 489.1 | 17.3 | 127.1 |
| 4194301 | 1500 | 649.2 | 0.567 | 0.000 | 14.5 | 2.54 | 343 / 20.8 | 364.5 | 720.4 | 18.6 | 160.8 |

Table caption: `ap_chain` rows (primary reps 0–9, means) `[pcc:unverified]`. *Blocks* = connected components of the link
graph; *wrong step* = linked fraction when the same rows are scored against a step they were not produced with;
*orbit degree* = mean number of factor-base points `P_v` with `P_v ∓ P_u = [±k]T`, `1 ≤ k ≤ probes`; *cluster pairs* =
number of distinct pairs of orbit clusters the rows connect (same lag range for both arms); *seed graph* = one
representative row per block.

**What the table says.**

1. 55–57 % of `ap_chain` rows are implied by another row; with a wrong step the test finds 0 %. The dependence is real,
   exact, and a property of the step.
2. The rows are spent on few column classes: 525 rows connect 121 orbit-cluster pairs, where the same number of rows of
   `ap_shuffled` (same window, random 5 % subset) connect 317 — a concentration of 2.9× at 14 bits, 2.6× at 16 and 18 bits, 2.3× at 20 bits and
   2.0× at 22 bits. The consecutive arm's harvest has the connectivity of a graph with ~225 independent edges on 420 columns
   (seed-graph giant 12.9, i.e. subcritical), blown up by the orbit clusters to a giant of 75.
3. **A quantitative prediction holds at every size.** For this design (x-interval base, exhaustive harvest,
   `rows = 1.25 n_cols`) the expected orbit degree is `4 · probes · n_cols / r ≈ 4 × 0.625 = 2.5` independently of `p` and
   `n_cols`; measured 2.41–2.61 at the five sizes.
4. The running rank (the brief's "rank increment per row", summarised) shows the dependence starting in the first
   quarter of the rows: rank per row after 25 / 50 / 100 % of the rows is 0.95–0.96 / 0.86–0.89 / 0.67–0.70 for
   `ap_chain` against 1.00 / 0.98–0.99 / 0.72–0.73 for `iid` `[pcc:unverified]`.
5. The effect does not vanish at small bases within reach: at `p = 262147` with `n_cols` = 40 / 80 / 140 / 210 (5 seeds,
   post-hoc window rule), the `ap_chain` giant fraction is 0.47 / 0.37 / 0.35 / 0.34 against `iid` 0.90 / 0.90 / 0.89 /
   0.90, and rank per row 0.70 / 0.68 / 0.69 / 0.69 against 0.73 `[pcc:unverified]`.

**A worked block (p = 262147, rep 0; `ap_chain`, 525 rows, giant 55).** Columns 66, 178, 227 and 147 satisfy, up to the
sign of `T`, `P₁₇₈ − P₆₆ = [89]T`, `P₂₂₇ − P₆₆ = [126]T`, `P₁₄₇ − P₆₆ = [192]T`, `P₂₂₇ − P₁₇₈ = [37]T`: four factor-base
points on one segment of the step's orbit. They share ten partner columns {9, 40, 136, 142, 163, 166, 193, 313, 337,
355}, and for each partner the rows `hub + partner` appear at window indices whose differences are exactly the hub
lags: `(227, 355)` at 25, `(178, 355)` at 62, `(66, 355)` at 151 — three rows from one decomposition; across the ten
partners these four hubs carry 31 rows on 14 columns (rank ≤ 14 for those rows) `[pcc:unverified]`.

**Why every control behaves as it does.** *Order*: the link relation is a relation between rows, not between probes, so
the row set — hence the graph — does not depend on the visiting order (`ap_reorder ≡ ap_chain`). *Duplicates*: a twin
probe adds no row. *Code path*: `ap_nonconsec` draws offsets uniform in `[1, r−1]`; the lags between probed targets are
then of order `r`, where no factor-base point has an orbit mate, so no propagation occurs. *Step*: the orbit degree is
`4 · probes · n / r` for every `T`, so `G`, `[2]G` and a random `T` produce the same block statistics. *Coverage*: raising
`δ` lowers `probes` but raises `n²`, and the number of orbit clusters touched grows with `n` (46, 76, 118, 203, 343
across the ladder), so the concentration gets worse, not better. *Consecutiveness*: with a random 5 % subset of the
window only 5 % of a row's potential partners are probed, so blocks do not close and the sampled links reach across
clusters (317 cluster pairs for the same rows) — the harvest percolates like `iid`.

**What it means, and what it does not.** For an index-calculus stage that harvests *all* decompositions of consecutive AP
targets over one factor base at `m = 2`, the relations are heavily dependent: about 5 % of the rank per row is lost and
the relation graph is a union of small dense blocks. The 2-core size and the SGE operation count are unaffected. Whether
this is a cost for any solver is **not measured here** (no `C_LA`, `C_descent`, `C_recovery`; `C_cold` unknown), and
nothing here is evidence about cryptographic sizes, where `n_cols²·probes/r` for a realistic base is a different regime.

**Named next test (open lead).** Pre-register (i) the block count and the orbit-cluster-pair count of this section as
frozen statistics, and (ii) a harvesting rule that undoes the closure — one decomposition per target chosen by an
independent descent (the brief's `ap_offset` in its original sense), or a deterministic interleave of two independent
windows — with the prediction that the `ap_chain`/`iid` giant ratio returns to within `|d| < 1` while `probes` stay
matched. Then (iii) `m = 3` (out of scope here: identity I is specific to weight-2 rows) and (iv) a 24-bit rung with the
union-find rank only.

## Cost accounting (same binary, counters on the curve; `[pcc:unverified]`)

Per matrix (primary panel, means over 10 seeds; AP arms include window production in setup, 8452 additions at 18 bits)
`[pcc:unverified]`:

| p | `iid` adds / muls / invs | `ap_chain` adds / muls / invs |
|---|---|---|
| 16381 | 22245 / 67396 / 22178 | 23548 / 70660 / 23544 |
| 65537 | 84964 / 256780 / 84806 | 85805 / 257432 / 85800 |
| 262147 | 331478 / 999796 / 331094 | 341112 / 1023362 / 341109 |
| 1048573 | 1350665 / 4067099 / 1349718 | 1322216 / 3966679 / 1322213 |
| 4194301 | 5319797 / 15998798 / 5317608 | 5317519 / 15952590 / 5317516 |

Matched reference in the same process: Pollard rho on a fresh DLP, plain (16-way walk, Brent) and negation-map, 10
targets per `p` per panel, all solved; pooled over both panels (20 solves per cell) `[pcc:unverified]`:

| p | plain adds (min..max), steps | negation adds (min..max), steps, escapes, restarts |
|---|---|---|
| 16381 | 1012 (746..1502), 299 | 1084 (765..3660), 294, 148, 10 |
| 65537 | 1182 (865..1613), 360 | 1645 (851..5439), 648, 310, 20 |
| 262147 | 2111 (1198..4335), 1188 | 2071 (1128..7514), 957, 516, 26 |
| 1048573 | 3638 (1721..7546), 2605 | 3520 (1234..12038), 2135, 1225, 39 |
| 4194301 | 5484 (1870..13446), 4353 | 12970 (3096..40402), 9670, 7119, 157 |

The §5a band (unpriced field work at 0, 0.1 and 1 GAE per multiplication or inversion; `total = adds + λ·(muls + invs)`)
`[pcc:unverified]`: one `ap_chain` matrix costs 23548 / 32968 / 117751 (14 bits) to 5317519 / 7444529 / 26587624 (22
bits); one plain rho solve costs 1012 / 1448 / 5373 to 5484 / 7738 / 28016 in the same units. The negation-map variant is
*not* stronger at 18–22 bits under this implementation (fruitless-cycle escapes and restarts: 12970 against 5484 additions
at 22 bits); the protocol's expectation that it would be is recorded as not met, and nothing below depends on it.

**Boundary.** This study has no solver: `C_LA`, `C_descent`, `C_recovery` are not measured, `C_cold` is **unknown — never
zero** — and no comparison of these matrices to rho as a solver is made or implied. The reference exists so that the
harvest counters can be read on the same scale as #8148's.

## Lean (`lean/SignedRelationGraph.lean`, `leanprover/lean4:v4.35.0`, core Lean 4, no Mathlib)

Standalone file, as 2004 other research proof files in this repository: compiled by the repository proof gate
(`tools/lean/proof-gate.sh`: `lean -o` under the directory's `lean-toolchain`, then `AuditAxioms.lean` over the module).
Result: **PASS, 23 theorems, 0 trusted (`native_decide`), 0 `sorry`**, transitive axioms `propext`, `Classical.choice`,
`Quot.sound` only; receipt in `lean/receipt/`. `lake build` does not apply to a standalone file (no lakefile);
`lean4checker` is not installed on this host, so the kernel re-check it would give is **not** done `[pcc:unverified]`.

Proof map (every status below is read from the gate receipt) `[pcc:unverified]`:

| report statement | Lean declaration | hypotheses | status |
|---|---|---|---|
| the row multiset, not the probe order, determines the dependency space (control A1) | `dep_append_comm`, `combo_append` | coefficient/row lengths match | in receipt |
| switching by units leaves the left null space unchanged (so "balanced" is well defined) | `dep_switch_iff` | `σ j ≠ 0` for all `j` | in receipt |
| a peel chain has only the zero left dependency (the "iterated peeling to a fixpoint" gap of #8148) | `peel_chain_dep_trivial`, `peel_chain_independent` | `PeelChain rs` | in receipt |
| two parallel signed edges are independent iff their sign products differ (where char ≠ 2 enters identity I) | `parallel_independent`, `parallel_pm_independent` | `s − t ≠ 0` / `1 + 1 ≠ 0` | in receipt |
| a balanced triangle is dependent; an unbalanced one is independent | `balanced_triangle_dep`, `unbalanced_triangle_independent` | distinct columns; `1 + 1 ≠ 0` | in receipt |
| adding a multiple of one row to another preserves the dependency space (rank invariance under row operations) | `dep_add_row_iff`, `dep_add_row_zero` | none | in receipt |
| support bound: a row for `R + T` agrees with the row for `R` off the support of the step's relation | `shift_support` | `t j = 0` | in receipt |
| weight-2 case: the two rows differ in at most the step edge's two positions | `shift_support_edge` | `k ≠ u`, `k ≠ v` | in receipt |

**Recorded gaps.** (a) The *counting* form of identity I (`rank = non-isolated columns − balanced components`) needs
rank–nullity and is **not** formalized in Lean; it is checked numerically on every matrix (0 mismatches in 1475 matrices).
(b) "a forest admits a peel chain" (the combinatorial half) is not formalized. (c) The lemmas are stated over any
`Field K` with decidable equality; the instance `F_r` is not constructed here. (d) The block mechanism of the previous
section is *not* formalized: `shift_support_edge` is its one-step algebraic core, and the statements about orbit
clusters, blocks and their counts are measurements.

## Harness self-checks, replay and data

- Identity I holds in every matrix: 700 primary + 700 confirm + 75 density, 0 mismatches `[pcc:unverified]`. Every
  harvested row is a true relation by construction (`R ∓ P_k ∈ ±FB` by x-coordinate) and the tests check the group law
  against scalar multiplication on all frozen curves.
- `--replay-check`: every panel re-run in a fresh pass in the same process — byte-identical
  (`replay_byte_identical: true` in all three receipts). The per-cell rows of this run reproduce the sha256 of the
  first run, made with an earlier revision of the crate: `1fbd1d17…` (primary), `1c59312a…` (confirm), `12b64ce5…`
  (density) `[pcc:unverified]`.
- Raw per-cell rows (408 KB each) are in the `isogeny-labs/artifacts` store, study
  `20261214-prime-correlated-la-ap-followup`, pointed to by `results/{primary,confirm}/.artifacts.json`
  (content hash and byte count); the density rows (43 KB) are in Git.
- Receipts pin `protocol_sha256`, `seeds_sha256`, `sources_sha256` (`05e86fd1…`), the cells hash and the summary hash.
- No cell was censored, re-rolled or replaced; 0 shortfalls outside `ap_cycle`, which is short by construction.
- Frozen-design limitation (`PROTOCOL_ADDENDUM.md` §9): the generator rule equals the factor-base rule, so `G = P_0`
  and `ap_step_g` and `ap_step_fb` are the same arm; the step control has two distinct steps.

## Limitations and honesty

Toy sizes 14–22 bits, one curve per size, one factor-base shape per size outside the density panel, 10 seeds per cell,
one null of each kind. The `components` statistic cannot separate a star from the nulls at 3 of 5 cells (floor
effect). A2's exact form fails on the primary panel and is repaired only by per-cell evidence and the held-out panel.
The brief's falsifier (2-core rows, SGE muls) does not fire; the decision rests on the frozen protocol's rules and the
connectivity channel. The mechanism is post hoc: its predictions hold at every size measured, but it was not
pre-registered, and a pre-registered test is the named next step. Every number is an unverified assertion until CI signs
a verdict; nothing here is evidence about cryptographic sizes.

## Exact paragraph to add to #8148's report (posted there as a comment; that PR is not edited)

> **Follow-up (isogeny-labs/crypto#8170, `research/prime_correlated_la_ap_followup_20261214`).** The `ap_chain` `m = 2`
> deviation replicates under an independent root and harness — giant component `d = −5.3 … −27.4` at 14–22 bits, rank
> deficit 4–7 % per row — and is **not** an artifact of probe order (`ap_reorder`: same targets, shuffled order, identical
> matrices), duplicate targets (99 of 100 cells have none and all deviate), the AP code path (`ap_nonconsec` ≡ `iid`,
> 0 of 75 comparisons), the step (`G`, `[2]G`, random `T` all deviate alike) or coverage (stronger at higher δ). It needs
> *consecutive* targets: a random subset of the same window behaves like `iid`. It is absent on the 2-core and on SGE
> cost (`|d| ≤ 1.3`), so the pre-registered falsifier is not hit and the effect is on connectivity and rank yield.
> Mechanism (post hoc): 55–57 % of the rows are implied by other rows through weight-2 relations of `[k]T` over the
> factor base (Lean: `shift_support_edge`), so the rows form complete bipartite blocks between the step-orbit clusters of
> the base and the harvest has the connectivity of about 0.44 times its row count (87 blocks for 200 rows, 649 for 1500). Decision: reproduced adverse effect (open
> lead), "survives the controls" in the frozen vocabulary; next test pre-registered in #8170. `[pcc:unverified]`

## Files

`PROTOCOL.md`, `SEEDS.json` (frozen), `PROTOCOL_ADDENDUM.md` (§1–§9), `native/apctl/` (Rust, zero dependencies:
`ec.rs`, `harvest.rs`, `graph.rs`, `linalg.rs`, `stats.rs`, `rho.rs`, `diag.rs`, `figure.rs`, `run.rs`, 38 tests),
`results/{primary,confirm,density}/{results-summary.json, results-summary.cells.jsonl, results-summary.replay.json,
figure-giant.svg, figure-controls.svg | figure-density.svg}`, `results/addendum/posthoc.json`, `lean/SignedRelationGraph.lean`,
`lean/lean-toolchain`, `lean/receipt/…`. Commands: `cargo test --release`; `cargo clippy --all-targets --release -- -D warnings`;
`exp compute -- taskset -c 17 ./target/release/apctl run --manifest ../../SEEDS.json --panel <primary|confirm|density>
--out ../../results/<panel> --replay-check`; `./target/release/apctl diag 10 ../../results/addendum`;
`tools/lean/proof-gate.sh research/prime_correlated_la_ap_followup_20261214/lean/SignedRelationGraph.lean`.
