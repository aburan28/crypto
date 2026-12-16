# PROTOCOL addendum — additions made after the freeze, and one obstruction

`PROTOCOL.md` (sha256 `9ccbbd3e4b7e10e6a75c875d527316f345ef8de482bde12059605fe82ffc9aa0`) and `SEEDS.json`
(sha256 `7581274dece93ae61fa0c74991bb984fb1c0b7a2cacfd27fdd264c68c42f3109`) are frozen at commit
`8a7353d641` and are **left byte-identical**: their hashes are the freeze pins carried by every receipt.
This file records what was added afterwards, and why. **No frozen decision rule, seed, root, panel offset
or instance was changed, removed or re-read.** The additions are arms, statistics and proofs the lead brief
(`briefs/LEAD_G_APCHAIN.md`, read in full after the freeze) names and the frozen protocol did not carry;
every one of them only adds evidence, and none of them can change the verdict of rule R or of A1-A5, which
are still read on exactly the arms, statistics and sizes the frozen text names.

## 1. Obstruction: there is no "small multiplicative order of `T`" class on these curves
The brief asks for `ap_chain` "with step `T = [t]G` for `t` of forced multiplicative order class
(measure `ord(T)`): small (`< 10 n_rows`), medium, full", and predicts (P1) that the duplicate rate is 0
for full-order `T` and explains the deviation where `ord(T)` is small.

Every instance of this study has **prime** group order `r`, so for every `T != O` the order is exactly
`r` — `ord(T) in {1, r}` and nothing else. The small and medium order classes **do not exist** on these
instances, and `ord(T)` is not a free parameter: it is `r` for all seven AP arms, which the receipts
record. P1's antecedent is therefore vacuous here, and P1 cannot be tested as written. Choosing a
composite-order curve instead would have changed the instances, which the freeze forbids and which would
also have damaged comparability with isogeny-labs/crypto#8148 — the whole point of the follow-up.

**What was done instead.** The *mechanism* P1 is about is a target stream that revisits a small set of
points. That is reproduced directly, without needing a small-order `T`, by the new arm **`ap_cycle`**:
the same AP window, visited cyclically over its first `rows / 16` points, so the stream revisits the same
`+-`classes over and over and duplicates are forced at every cell by construction. It is the constructed
analogue of the brief's small-order class, not that class, and is labelled so everywhere.

`ap_cycle` cannot fill the row quota — a cyclic set of `L` targets yields at most about `L * delta` rows —
so its matrices are **short by construction**. Its shape is therefore not matched to the nulls and it is
reported **descriptively only** (`ap_cycle_descriptive` in `results-summary.json`: rows obtained against
rows wanted, duplicate count, rank): no `|d|` comparison is formed from it and it enters no decision rule.
Its shortfalls are counted separately from every other arm's, which must be zero.

## 2. Statistics added (all exact; none replaces a frozen one)
- `sge_muls`, `peak_nnz` — exact structured Gaussian elimination with Markowitz pivoting, the definition
  of isogeny-labs/crypto#8148, re-implemented here from the statistic's description rather than from that
  crate's code. These are two of #8148's own frozen falsifier statistics, so carrying them makes the
  `iid` arm readable against its published values and keeps the two studies commensurable.
- `consec_overlap` — the brief's "pairwise row-overlap of consecutive targets": the mean number of shared
  columns between the row supports of consecutively probed targets. It is the direct measurement of
  #8148's conjectured mechanism, and it does not exist for the synthetic arms (recorded as absent, never
  as zero).
- `rows_target` alongside `rows` on every record, so a shortfall is visible in the raw row rather than
  inferred.

## 3. Arms added
- **`ap_reorder`** — the brief's *literal* order control: **exactly** the targets `ap_chain` probed, visited
  in a shuffled order, so the target set is identical and only the visiting order differs. The probe count
  is outcome-dependent, so the arm is harvested in two passes (run `ap_chain` under the same seeds to learn
  the count, then shuffle that prefix of the window).
  The frozen `ap_shuffled` shuffles the *whole* window and therefore draws a random **subset** of it: it
  answers the different question of whether **consecutiveness** matters. Both are reported. Rule A1 is now
  read on `ap_reorder` (the control it describes) and the `ap_shuffled` reading is reported beside it as
  `verdict_consecutiveness`. Reading A1 on `ap_shuffled` alone would have conflated "order" with
  "consecutive", which is this addendum's only correction to how a frozen rule is applied — the rule's
  thresholds, statistic and sizes are unchanged.
- **`planted_star`** — the brief's second power control: every row touches a hub column, so the matrix is
  one star component. Its declared statistic is `components` (a star has one; `iid` has tens), as
  `planted_block`'s is `giant`. The power rule now requires **both** controls to separate from **both**
  nulls by `|d| >= 3` at every cell; the frozen text required only `planted_block` on `giant`, so this
  is strictly harder to pass.
- **`ap_cycle`** — see §1.

## 4. Lean additions
`lean/SignedRelationGraph.lean` gained the brief's two further obligations: `dep_add_row_iff` (adding a
multiple of one row to another reindexes the left null space, so the elementary row operations leave the
rank alone — with `dep_append_comm` for row order, which was already there) and `shift_support` /
`shift_support_edge` (if the step `T` has a relation `t` over the factor base, a row for `R` and the
shifted row for `R + T` agree outside the support of `t`, the brief's support bound and the formal content
of #8148's conjectured mechanism).

## 5. One relaxation in the other direction
`PROTOCOL.md` allowed `rank_gauss` to be computed for seed 0 only at 22 bits, expecting an
`O(rows * cols^2)` elimination. The implementation is a *sparse* elimination whose fill-in on weight-2
rows is bounded, so it is cheap enough to run on **every** matrix of every panel. The identity-I
cross-check is therefore applied everywhere rather than at one seed, which is strictly stronger than the
frozen text and cannot weaken any verdict.

## 6. Reading of "4 primary sizes"
The frozen rules are phrased over "4 primary sizes" (the instances inherited from #8148) while the frozen
instance table also carries the new 22-bit rung. Every rule is evaluated on the four frozen sizes, exactly
as written, and the 22-bit counts are reported beside them (`*_all_sizes` fields) and never folded in.

## 7. Readouts and diagnostics added after the panels were read (2026-12-15; decide nothing)
Recorded in `results/addendum/posthoc.json` (`apctl diag`, labelled POST HOC in the document itself) and in the
`decisions` object of every `results-summary.json`. No frozen rule reads any of them; no threshold, seed, root,
arm, instance or panel offset of the frozen text was changed, and the per-cell rows reproduce the first run's
sha256 exactly (`1fbd1d17…` primary, `1c59312a…` confirm, `12b64ce5…` density). The frozen protocol file and
`SEEDS.json` are byte-identical to the freeze.

1. **Rule A5 is now evaluated as frozen.** The first version of `run` did not evaluate A5 at all. `decisions`
   now computes the `ap_chain`/`iid` ratio of `giant / n_cols` for every density cell and reads the frozen text:
   ratio rising monotonically towards 1 and `|d| < 3` at the highest `δ` is the *coverage artifact*; a ratio
   that is flat or falls is *not explained by coverage*; anything else is inconclusive.
2. **A2 is reported in its two forms instead of one string.** The exact form (`dup_targets = 0` in every primary
   `ap_chain` cell) and the corroborating statistical form are separate fields, with the per-cell reading
   (every duplicate-free cell against the `iid` distribution of the same cell). The statistical form turns out to
   be **vacuous by construction**: a duplicate `±`-class probe contributes exactly the rows of its earlier twin,
   which are already present, so `ap_dedup`'s matrices are byte-identical to `ap_chain`'s (the receipts count the
   identical rows). The exact form is **not met on the primary panel** (one cell of fifty) and met on the
   held-out confirm panel. The verdict says so; it does not say "excluded" on the strength of the vacuous form.
3. **A1 carries the frozen-text reading on the frozen arm.** The same rule text is applied to `ap_shuffled`
   (`verdict_frozen_reading_on_ap_shuffled`) and recorded beside the §3 reading on `ap_reorder` (`verdict`) and
   the consecutiveness reading, so the report can state what the frozen text outputs on the frozen arm.
4. **The power rule is reported in two forms:** the frozen rule (`planted_block` on `giant` against both nulls at
   every cell) and the stricter §3 rule (adds `planted_star` on `components`), with the per-cell `components`
   values that show the floor effect. The `planted_star` reading on `giant` is labelled post hoc.
5. **The decision word is computed by the binary** from the rule verdicts (`decisions.overall.decision`), with
   the standing of the panel (deciding, held-out, density) beside it.
6. **Post-hoc statistics** (`results/addendum/posthoc.json`, primary reps 0–9 unless stated):
   - the **link graph on rows**: two rows of targets `R_0 + [j]T` and `R_0 + [j']T` are linked when they share one
     column with the same sign and their other signed terms differ by `±[j' − j]T` — the hypothesis of the Lean
     lemma `shift_support_edge`; its connected components are **blocks** (the independent relations), and the
     **seed graph** is one representative row per block. Negative control: the same rows scored against a step
     they were not produced with (`ap_chain_wrong_step`);
   - the **step-orbit graph** on the factor base (edges `{u, v}` with `P_v ∓ P_u = [±k]T`, `1 ≤ k ≤ probes`) and
     the number of orbit-cluster pairs the rows of each arm connect;
   - the brief's **"rank increment per row (running)"**, summarised as the exact rank of the first quarter, half
     and three quarters of the rows in probe order, divided by that row count;
   - a **small-base sweep** at `p = 262147`, `n_cols ∈ {40, 80, 140, 210}`, 5 seeds, arms `iid` and `ap_chain`
     (the frozen density panel starts at 210), with the window widened to `W = max(16·rows, ⌈40·rows/δ⌉)` so the
     quota is reachable at tiny coverage — a post-hoc window rule, labelled.
7. **Figure.** `figure-controls.svg` now carries the `ap_reorder` pairs, since rule A1 is read on `ap_reorder` (§3).
8. **Lean pin.** `lean/lean-toolchain` (`leanprover/lean4:v4.35.0`) added; the receipt is regenerated by
   `tools/lean/proof-gate.sh` (PASS, 23 theorems, 0 trusted, 0 sorry).
9. **One frozen-design limitation, reported not repaired.** The frozen generator rule ("smallest `x ≥ 1` with a
   nonzero smaller-y root") is the factor-base rule, so `G = P_0` and the two step arms `ap_step_g` and
   `ap_step_fb` are the same arm. The step control therefore has two distinct steps (`G` and `[2]G`), not three.
   Neither was changed: the frozen text is read as written and the coincidence is stated in `REPORT.md`.
