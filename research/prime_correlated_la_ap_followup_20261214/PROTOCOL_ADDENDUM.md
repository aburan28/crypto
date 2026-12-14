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
also have broken comparability with isogeny-labs/crypto#8148 — the whole point of the follow-up.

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
