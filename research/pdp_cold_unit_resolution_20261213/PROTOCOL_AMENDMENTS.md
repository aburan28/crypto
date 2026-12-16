# Protocol amendments and deviations

`PROTOCOL.md` is left exactly as frozen (commit 07eac45b7c, before any
measurement code existed). Everything this study did that the frozen text does
not say is recorded here, dated, with its reason. None of these is a
prospective amendment: each was made after the freeze, and the arms they add
are therefore **amendments, not preregistered arms**.

## A1. Two further charged arms, added 2026-12-13 after the freeze

**Frozen text.** "Arms per cell: `full_split` (as merged), `full_split_charged`,
`right_lazy` (as merged), `on_demand` (as merged), `both_lazy_scan` (as
merged), `both_lazy_charged`." Six arms.

**Delivered.** Eight: `right_lazy_charged` and `on_demand_charged` were added.

**Why.** The frozen protocol names defect D2 as the `BTreeMap` membership of
"the rival arms", but its arm list prices membership only on the full-split
side. Reading the merged source after the freeze showed the same unpriced
lookup in two more places: `left.get(&c)` in `lazy_right_query` and
`in_box.contains(&d)` in `ondemand_211_query`. Pricing one rival and not the
others would have left the comparison unit incommensurate in exactly the way
the study exists to remove, so the two twins were added.

**Standing.** `right_lazy_charged` and `on_demand_charged` are amendments.
They carry the same controls as the preregistered arms (witness identity,
arithmetic invariance, parity, verification), and the P4 rows that rest on them
are flagged here rather than read as preregistered results. The study's
headline, the collapse of the cross-unit disagreement, does not depend on them:
it is a statement about `both_lazy_charged` against `full_split_charged`, both
of which are in the frozen list. What the two added arms change is that
`right_lazy_charged`, not an unpriced arm, is the runner-up in the comparison
unit.

## A2. Identity compares full witness encodings, 2026-12-12 owner review

The frozen text says the charged arm "must return a byte-identical witness".
The first implementation compared the FNV-1a digest of the witness. On the
owner's review the comparison was changed to the full point sequence and every
cell re-run; the receipts carry `"identity_compares": "full witness
encodings"`. The digest is still recorded, because the predecessor's receipt
stores only a digest and the provenance check must compare like with like.

## A3. Parity means agreement, not universal success

The frozen text calls for "parity (every arm returns a verified witness for the
same target)". At the multiplier-2 cell the density is 0.54, so some targets are
not decomposable over the box at all, and the first implementation read that as
a parity failure. Parity is checked as agreement between the arms: every arm
must agree that a target is decomposable, and agree when it is not. This is the
control the frozen text intended; the wording did not cover a density below 1.

## A4. The 2^28 rung was not reached

Recorded as gap G1 in `records/GAPS.md` with the resource measured.

## A5. What the panels are, and are not

Seven cells of 50 targets each give 350 target rows, which are **not 350
independent targets** (owner review 2026-12-12). The A/A control re-runs the
primary cells with the same seed, so its 100 rows repeat the primary rows by
construction, and the multiplier-2 cell draws from the same seeded stream as
the multiplier-4 cell at the same prime. The seven cells hold 200 distinct
(field, input hash) identifiers. The two seeds are the predecessor's own, so
the targets are its targets; this is replay, not an independent sample, and no
claim here rests on treating the rows as independent draws.
