# Higher-cap projective PDP: finite F4 completion and rank

Producer screen and independent small-field replay, 2026-11-29. The 12 screen cells and conditional rank rule were frozen in [PROTOCOL.md](PROTOCOL.md) before runner changes or measurement. Raw archive: [evidence/local-20261129-0721](evidence/local-20261129-0721). Tracking PR #5565 merged before this result was ready. This is a public-toy local diagnostic, not an asymptotic PDP algorithm. [pcc:unverified]

## Result

At `p=769,t=3,m=4`, all three q-only projective free orders completed the positive cancellation F4 call with a 64M sparse/dense-entry cap and 10-second cooperative budget. The frozen selection rule chose `uuqq`. Its subsequent 64 cold rank targets all completed F4 without censoring. Twenty-seven had exact signed decompositions; independent replay found **rank 5/5 over `F_751` from those F4-uncensored rows**. The first 32 targets had 13 hits and rank 4/5. The other 37 rank targets were exact negative outcomes, refuted by F4 at degree six; positive rank targets reached degree seven. All 76 processes exited zero.

The 16M cap still censored five of six screen calls. Its one completed cell was the p769 `qquu` fixed-scalar negative control. The three p12289 positive controls were tested only at 16M and all stopped at that cap. No claim of completion at p12289 or at growing tower height follows.

## Frozen screen

Every screen outcome matched independent four-point group-law support, and every returned witness re-added to its target. `cancel` is a positive target; `scalar` is the fixed negative control. `cap` denotes an attempted dense reducer exceeding `max_nnz`; `complete` means no timeout, oversize, above-degree pair, or solver budget censor. `dense` is the stopped step's *attempted* dense entries, not completed elimination work. `ops` counts F4 field multiply-adds in billions; censored values are partial. Wall is full cold process time in seconds, including base construction, F4, extraction, and reference check.

| Cap | p | Order | Target | F4 | Degree | Dense | Ops B | Wall s |
| ---: | ---: | :--- | :--- | :--- | ---: | ---: | ---: | ---: |
| 16M | 769 | uuqq | cancel | cap | 6 | 28,272,477 | 0.282 | 3.335 |
| 16M | 769 | qquu | cancel | cap | 6 | 19,681,398 | 1.389 | 16.265 |
| 16M | 769 | uquq | cancel | cap | 6 | 60,847,396 | 0.283 | 3.203 |
| 64M | 769 | uuqq | cancel | complete | 7 | — | 11.086 | 5.381 |
| 64M | 769 | qquu | cancel | complete | 7 | — | 9.834 | 5.071 |
| 64M | 769 | uquq | cancel | complete | 7 | — | 11.154 | 5.707 |
| 16M | 769 | uuqq | scalar | cap | 6 | 23,818,260 | 0.204 | 2.885 |
| 16M | 12289 | uuqq | cancel | cap | 6 | 28,272,477 | 0.282 | 3.201 |
| 16M | 769 | qquu | scalar | complete | 6 | — | 9.360 | 2.942 |
| 16M | 12289 | qquu | cancel | cap | 6 | 19,681,398 | 1.391 | 15.832 |
| 16M | 769 | uquq | scalar | cap | 6 | 27,760,491 | 0.194 | 3.040 |
| 16M | 12289 | uquq | cancel | cap | 6 | 60,847,396 | 0.284 | 3.295 |

The selected 64M cancellation call used 11.086 billion F4 multiply-adds, 5.381 seconds full process wall, and 189 MiB peak RSS. Its F4 report recorded 41,713 maximum rows, 41,298 maximum columns, 8,488,358 maximum sparse nonzeros, degree reached seven, and no stop flag. Basis extraction visited 217 DFS nodes and logged 158,389 field multiplies outside the F4 elimination ledger. The raw JSON retains the other phase and extraction counters. A zero process exit in a capped cell is an exact outcome from the recorded extraction path, not F4 completion.

## Rank and cold costs

The [Rust rank replay](rank.rs) independently reconstructed every selected target coordinate and signed row from the factor base. It reports 64 valid records, 27 hits, 27 F4-uncensored hits, total and uncensored rank 5/5, zero rank-case censoring, and no replay failure. A separate [Python verifier](verify.py) implements the finite-field elliptic group law, enumerates the complete four-point support from the Kummer base, checks all 76 target truths and witness sums, and performs its own modular elimination. It also returns 27 rank hits and both ranks 5/5; [independent_replay.json](evidence/local-20261129-0721/independent_replay.json) preserves its output. This post-run self-check is independent code, not a held-out performance experiment.

For the 64 fresh rank processes, cold wall was 3.192–5.922 seconds (median 3.435; sum 259.765 seconds), F4 time 3.184–5.548 seconds (median 3.429), F4 work 10.470–12.583 billion multiply-adds (median 10.598 billion; sum 692.961 billion), and peak RSS 154–195 MiB (median 155 MiB). Median fixture, explicit factor-base, oracle preparation, and reference times were respectively 0.061, 0.018, 0.112, and 0.171 milliseconds. Basis extraction across the rank panel logged 11,811,840 field multiplies, 5,637 DFS nodes, and 26,396,718 copied basis terms outside the F4 elimination ledger. Those counters and wall times are complementary, not interchangeable work units. The explicit base had 10 signed points and five columns. The process times are local measurements, not EKS Spot or growing-family benchmarks.

## Reproduction and remaining objective

The frozen runner source commit is `cc710d375dfb20eb32c6b83d9d7f9a7ce325fd7`; the release cold and rank binary SHA-256 values are `7a2bfb343756b7ab298e3a9ddb038e5963a0b1218c2be54cf5fb9e426808eae2` and `3b258afccd1d0c9f4822c6b80014a7a561bd449083a43b7fcc8b13d2f7a168ea`. [manifest.tsv](evidence/local-20261129-0721/manifest.tsv) records them and the pinned CPU; [flow.tsv](evidence/local-20261129-0721/flow.tsv) has 76 zero exits; [decision.json](evidence/local-20261129-0721/decision.json) and [rank.json](evidence/local-20261129-0721/rank.json) bind the adaptive selection and rank. All 234 archive files passed [SHA256SUMS](evidence/local-20261129-0721/SHA256SUMS) verification. The Python verifier SHA-256 is `2f0854fe7efa3665b32823675abcf33e5847df48a5e087744afccb8cbb2363cf`. The q-only finite/identity-chart unit test passed in the preceding screen; the unchanged library source was rebuilt successfully here. Invalid cap and out-of-panel cell smoke checks returned structured errors.

This establishes finite uncensored relation rank under the stated p769 resource cap, **not** cold `p^{o(1)}` cost per attempt. The current `PrimeKummerBase::build` explicitly enumerates all `2^t` abscissas each cold call, which is `Ω(2^t)` work for this implementation. The F4 degree and matrix work are measured only at `t=3`, and no bound independent of growing `t` has been proved. The next test must replace explicit base setup with the verified implicit Kummer labels and measure F4 completion and uncensored rank across growing public families, accounting for extraction and every failed call. The present 64M toy cap and 10-second budget are finite resource choices, not a scaling law. [pcc:unverified]
