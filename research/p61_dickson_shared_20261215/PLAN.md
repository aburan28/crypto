# Cold cost with free selection

15 December 2026 · [PR #8394](https://github.com/isogeny-labs/crypto/pull/8394) · [pcc:unverified]

Question after [#8392](../p61_dickson_circuits_20261215/REPORT.md). If every table lookup, negative test and witness choice is free, can the sum of the initial table size and the number of independent draws reach a cube-root budget? Extend the [lists of #8360](../p61_split_cost_20261215/REPORT.md) to allow unrestricted selection of any matching entry and any signed triple, with hindsight. [pcc:unverified]

- Fix M records, each allowing at most f explicit signed offsets of even norm at most four. Use f = 1 and 2 for the primary comparisons. Every triple plus offset has at most one possible endpoint. No limit on how many pairs can use one endpoint. An independent draw supplies a uniform label in a population D. One row may be selected per draw. Stop at the earliest prefix allowing a dependent subset. Allow all subsets, repetitions and retrospective revisions. [pcc:unverified]
- Count circuits of short tuples with the offsets fixed, then pass from uniform product labels to actual draws. Test whether the resulting exponent for the family with D of order p and b of order the seventh root of p exceeds one third. Keep both costs in items. [pcc:unverified]
- At b = 486, use bounds on intersections of affine subspaces with the signed triples to calculate the expected first dependence under full uniform product sampling. Check the exact cost after minimizing over M. Test the numerical comparison to the cube root in both orientations even if it fails. [pcc:unverified]
- As a separate sensitivity test, drop the price of a draw and require one recorded shifted key per position. Charge only distinct keys, allowing reuse across draws. Bound this version independently, including the case where one key covers both signs. [pcc:unverified]
- Cross-check the geometry on all affine subspaces of a small vector space, endpoint replacement on explicit finite controls and the large arithmetic via independent integer implementations. Include assumptions, failure cases and reproducible sources. No new curve arithmetic or samples. [pcc:unverified]
