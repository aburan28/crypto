#set page(paper: "a4", margin: 2cm)
#set text(size: 10pt)
#set heading(numbering: "1.")
#align(center)[#text(size: 15pt, weight: "bold")[Resolving the PDP cold-mechanism winner across units] \
#text(size: 9pt)[`research/pdp_cold_unit_resolution_20261213` · 2026-12-13 · every number `[pcc:unverified]` · no speed or breakthrough claim]]

= The defect
PR #7923 reports its density-1 cold winner as unresolved across units: both-lazy bounded wins in group additions and group-law calls, full split wins in point comparisons by 7.8 million to 142 million times. Two separable causes sit behind that.

*D1, implementation.* `lazy_both_query` phase 1 holds `r_seen` in a `Vec` and finds a complement by scanning it, charging one comparison per element: 23 to 427 million per median query. Phase 2 of the same function already uses an ordered map.

*D2, accounting.* Every rival arm looks membership up in a `BTreeMap` or `BTreeSet`, which charges nothing: `self.left.get(&comp)` in `SplitTable::query`, `left.get(&c)` in `lazy_right_query`, `in_box.contains(&d)` in `ondemand_211_query`. The receipt shows full split at exactly 3 comparisons per median query at every rung while its left table grows from 60,936 to 227,528 states. A membership cost that does not move with the table is unpriced, not cheap.

= Instrument
`ChargedSet`: open addressing, power-of-two capacity, linear probing, deterministic hash, first-wins insertion, growth at load factor 1/2. One comparison charged per occupied slot actually inspected, on probe, on insert and on every reinsertion during growth. Four charged arms are the merged mechanisms with their membership structure swapped and nothing else changed. The baseline arms are the merged crate's own functions through a path dependency, never a copy. 6/6 tests, 0 clippy warnings.

= Controls and provenance
P1 witness identity (on full witness encodings, not digests), P2 arithmetic invariance, cross-arm parity, strict witness verification and the A/A control hold at every cell. Every merged arm reproduces PR #7923's published medians and per-target witness hashes exactly; the 2^24 curve rediscovers as $a = 3$, $b = 7$ with order 16,773,749, and its multiplier-2 cell reproduces density 0.54. The provenance predicate names every way it can fail (missing predecessor cell, empty or short panel, mismatched input hash, wrong arm count) and is pinned by `figures/test_provenance.py` against the malformed fixtures an owner review showed the first version silently accepted.

= Amendments
`PROTOCOL.md` is left as frozen and `PROTOCOL_AMENDMENTS.md` records what went beyond it. Two of the eight arms were added after the freeze, when the merged source showed the same unpriced lookup in `lazy_right_query` and `ondemand_211_query`; they are amendments, not preregistered arms, and the headline compares two preregistered ones. The seven cells give 350 target rows but 200 distinct (field, input hash) identifiers, because the A/A control repeats the primary cells and the multiplier-2 cell shares a stream: this is the predecessor's targets replayed, not an independent sample. `total_arm_*` is construction plus the median single query, not a complete discrete-log ledger. At $p = 67108879$ the deterministic discovery returns $a = 0$, so that rung's curve has $j = 0$ and its readings do not generalise to ordinary non-special curves; the 2^24 and 2^28 rungs are generic-$j$.

= Results
#table(columns: (auto, 1fr), stroke: 0.4pt, inset: 4pt,
[*P3* scan vs structure], [holds: both-lazy comparisons per median query fall 918x at 2^24, 2,119x at 2^26, 3,959x at 2^28, 1,539x at the multiplier-2 cell.],
[*P4* membership priced], [holds: per median query at 2^24, full split 3 → 695, right-lazy 1,059 → 2,387, on-demand 1,059 → 341,163.],
[*P5* units agree], [fails: additions and group-law calls name `both_lazy_charged`, comparisons name `full_split_charged`.],
)

#figure(image("figures/disagreement.svg", width: 85%), caption: [The cross-unit disagreement before and after pricing every arm's membership the same way. Log scale.])

#figure(image("figures/per_arm.svg", width: 100%), caption: [Point comparisons per median query, membership unpriced (red) against membership counted (blue). The scan arm falls by three orders of magnitude; the three map arms rise off zero.])

= Decision
P1 and P2 hold and P5 fails, so the winner stays *unresolved across units* at these cells, with the disagreement attributed. It is no longer the scan or the unpriced lookups, both now gone, but the difference between an arm that amortises construction and one that does not. The size of the claim changes: the published inversion of 7.8 million to 142 million does not survive commensurate charging, and what survives is 1.79x at 2^24, 2.50x at 2^26 and 2.43x at 2^28, with 4.6x at density 0.54 -- flat across the top two rungs rather than growing with the field. PR #7923's comparison-unit readings should be read as superseded by this receipt; its addition and group-law readings are unaffected and reproduced exactly. Any future arm in this lane that uses a map for membership must price it, or report no comparison-unit number at all. Class: accounting correction plus one implementation fix on existing mechanisms; no new mechanism, no exponent, no claim against rho.
