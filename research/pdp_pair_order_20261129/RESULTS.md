# Balanced q-only PDP free-order screen

Local finite diagnostic, 2026-11-29. Protocol: [PROTOCOL.md](PROTOCOL.md). Raw archive: [evidence/local-20261129-0639](evidence/local-20261129-0639). Source commit `7ee0dcff5c14bf28488de64d7bdd0be0c0108d48`; draft PR #5553. The repository KB wrapper was unavailable; prior q-only cap results and the F4 and PKM papers are cited in the protocol. This is not a `p^{o(1)}` runtime or rank proof. [pcc:unverified]

## Outcome

All 15 frozen cells exited zero and agreed with exact group-law reachable-set truth; every returned signed witness re-added to its target. All 15 F4 calls were censored (`budget_exceeded=1`), including the six positive p769 cancellation calls. No cancellation cell qualified for the frozen rank trigger. The conditional 64-target rank panel was therefore not run; this screen supplies zero F4-uncensored rows for the five p769 base columns. The positive relations in the raw records came from the charged fallback after F4 stopped. They cannot establish uncensored F4 relation rank.

The permutation changed where F4 stopped but did not resolve the degree-five/six reducer obstruction. `qquu` reached a degree-five dense cap at 2M on p769 cancellation; `uuqq` reached its 250 ms cooperative budget in that cell. All three orders were censored at both caps. Neither a lower partial operation count nor an earlier stop is a solver gain.

## Frozen cells

`C` is the positive cancellation target and `S` the fixed-scalar negative control. `time` means the cooperative F4 budget; `cap` means an attempted dense reducer exceeded the cell's cap. `dense` is the attempted reducer's dense entries at the stopped step, not completed elimination work. `ops` counts partial F4 elimination multiply-adds in millions. Wall is the cold process elapsed time in milliseconds, including fixture, base, solver, fallback, and independent truth check.

| Cap | p | Order | Target | Stop | Degree | Dense | Ops M | Wall ms |
| ---: | ---: | :--- | :---: | :--- | ---: | ---: | ---: | ---: |
| 2M | 769 | uuqq | C | time | 5 | 1,165,069 | 2.50 | 606 |
| 2M | 769 | uuqq | S | cap | 6 | 2,936,307 | 41.04 | 538 |
| 2M | 769 | qquu | C | cap | 5 | 2,213,300 | 32.46 | 366 |
| 2M | 769 | qquu | S | cap | 6 | 7,139,929 | 97.50 | 3,186 |
| 2M | 769 | uquq | C | cap | 6 | 4,673,902 | 43.43 | 607 |
| 2M | 769 | uquq | S | cap | 6 | 2,960,695 | 41.11 | 764 |
| 4M | 769 | uuqq | C | cap | 6 | 4,584,160 | 43.26 | 488 |
| 4M | 769 | uuqq | S | cap | 6 | 5,444,251 | 96.96 | 2,134 |
| 4M | 769 | qquu | C | cap | 6 | 11,834,514 | 41.03 | 449 |
| 4M | 769 | qquu | S | cap | 6 | 7,139,929 | 97.50 | 3,348 |
| 4M | 769 | uquq | C | cap | 6 | 4,673,902 | 43.43 | 700 |
| 4M | 769 | uquq | S | time | 6 | 0 | 97.75 | 2,309 |
| 2M | 12289 | uuqq | C | time | 5 | 58,777 | 30.88 | 744 |
| 2M | 12289 | qquu | C | cap | 5 | 2,213,300 | 32.46 | 375 |
| 2M | 12289 | uquq | C | cap | 6 | 4,673,902 | 43.46 | 490 |

The full JSON records distinguish the 250 ms F4 budget from fallback and total time. Across 15 cells, process wall ranged 366–3,348 ms (median 607 ms), solver wall 48–276 ms (median 79 ms), F4 partial ops 2.50–97.75 million (median 43.26 million), and peak RSS 9,848–106,908 KiB (median 17,840 KiB). Fixture, base, oracle preparation, and independent reference phases had respective median times 0.077, 0.014, 0.086, and 0.239 ms. The fallback visited 8,191–10,239 DFS nodes per cell and logged 2.70–24.66 million uncharged grid field multiplies; these ledgers are not a complete native field-work price. The base had 10 signed points/five columns for p769 and 12/six for p12289.

## Reproduction and limits

The targeted unit test `projective_pairlift_m4_quartic_links_preserve_identity_chart` passed in the unoptimized test profile (1 passed). It evaluated finite assignments under all three permutations and identity-chart assignments under the two new permutations. The runner rejected an unsupported order. The release cold and rank binaries have SHA-256 `23c30d8134569bf4c8d59b672e8e97a7e26334b457f01cf9987b7ce4d6ac3375` and `6fc9418d3fd8e6a281539b57d0974e6bb72e163de00574134ab8ab09e1f1df6e`; [manifest.tsv](evidence/local-20261129-0639/manifest.tsv) records them with CPU and source commit. All 50 archive files passed [SHA256SUMS](evidence/local-20261129-0639/SHA256SUMS) verification. [flow.tsv](evidence/local-20261129-0639/flow.tsv), [decision.json](evidence/local-20261129-0639/decision.json), and [rank.json](evidence/local-20261129-0639/rank.json) preserve the exits, gate decision, and skipped rank reason.

This was a local toy screen, not an independent holdout or EKS Spot performance study. The 250 ms cooperative budget and dense cap censor the solver, and the exact positives rely on fallback. A cold `p^{o(1)}` attempt would require a scalable relation-producing algorithm and complete setup, membership, extraction, and rank accounting across growing prime orders. This permutation sweep supplies no such bound.
