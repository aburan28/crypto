# Adaptive dense-cap screen for the q-only projective pair lift

Producer result, 2026-11-29. This screen was frozen after the 1M-cap q-only panel and is adaptive to its degree-five stop. It is a local finite diagnostic, not an asymptotic solver-cost result. [pcc:unverified]

The predeclared eight screen cells and conditional rank rule are in `PROTOCOL.md`. All cells used fresh processes, one CPU, 4 GiB address space, 30-second process deadline, p769 or p12289, `t=3,m=4`, the same exact factor-base and group-law controls, degree cap 12 and 250 ms cooperative F4 budget. The only varied parameter was `max_nnz` at 2M or 4M. Source SHA `b3313bed23d87b9ea6e9cd77458ef36d51ee47e6` and both release binary SHA-256 values are in `evidence/screen-20261129-v1/manifest.tsv`; its SHA-256 is `97c10557b9e09f10cc80798e04f70a6dea6131e9c86d896f7db62ee03d2ec294`. The archive's `SHA256SUMS` verifies, with SHA-256 `b66e4a0011cac217262c9682e88bab8c3a91f8f87da9f9f65120c97a91b3497f`. A separate cap-2M cancellation smoke is retained outside the screen. [pcc:unverified]

All eight processes exited 0. All eight oracle outcomes matched the independent group-law reachable set; each returned signed witness re-added to its target. All eight F4 calls were solver-censored by the dense reducer guard, with no cooperative timeout or process deadline. The operation counts below are *partial work before the guard*. Root extraction and cold setup are reported separately in the raw per-cell records. [pcc:unverified]

| cap | p | target | partial F4 multiply-adds | extraction field multiplies | stopped degree | attempted dense entries | full process ms |
|---:|---:|---|---:|---:|---:|---:|---:|
| 2M | 769 | cancellation | 43,256,156 | 4,721,073 | 6 | 4,584,160 | 497.5 |
| 2M | 769 | fixed scalar | 41,037,853 | 4,730,078 | 6 | 2,936,307 | 467.9 |
| 2M | 12,289 | cancellation | 43,284,032 | 4,751,559 | 6 | 4,584,160 | 471.0 |
| 2M | 12,289 | fixed scalar | 41,043,048 | 4,758,161 | 6 | 2,936,307 | 450.2 |
| 4M | 769 | cancellation | 43,256,156 | 4,721,073 | 6 | 4,584,160 | 448.8 |
| 4M | 769 | fixed scalar | 96,955,932 | 16,049,262 | 6 | 5,444,251 | 1,858.6 |
| 4M | 12,289 | cancellation | 43,284,032 | 4,751,559 | 6 | 4,584,160 | 522.2 |
| 4M | 12,289 | fixed scalar | 97,004,424 | 16,088,373 | 6 | 5,444,251 | 1,722.5 |

At the original 1M cap, the positive t3 q-lift calls stopped at degree five with 1,165,069 attempted dense entries. The 2M cap allowed further work, then the positive cancellation cells stopped at 4,584,160 attempted entries at degree six. Raising the cap to 4M did not advance those cells. The fixed-scalar cells advanced at 4M and then stopped at 5,444,251 attempted entries, after more than twice the partial elimination work at 2M. The process times are local diagnostics and are not completion times. [pcc:unverified]

`decision.json` records `chosen_cap=null`: neither p769 positive screen call met the frozen uncensored-completion condition. The predeclared 64-target rank stage was therefore **not run**; `rank.json` says `not_triggered`. The earlier 1M panel's rank 5/5 came entirely from solver-censored extraction, with uncensored F4 rank 0/5. This screen does not establish a completed t3 relation collector, the required uncensored relation rank, or `p^{o(1)}` cost per cold attempt. A larger finite cap could move the next guard, but these observations give no bound on the cost of completing F4. [pcc:unverified]
