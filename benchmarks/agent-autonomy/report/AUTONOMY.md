# Agent autonomy report (crypto.autonomy/v1)

Episodes: 61 ended since 2026-11-15. Generated 2026-11-28T21:00:10.787673Z. All figures are [pcc:unverified] until a pcc claim cites them.

## Unsupervised success

Rate = unsupervised successes / (successes + failures). Pending episodes are counted apart and left out of the rate. Interval: Wilson 95%.

| task class | episodes | unsupervised success | fail | pending | excluded | rate | 95% CI |
|:--|--:|--:|--:|--:|--:|--:|:--|
| all | 61 | 3 | 41 | 7 | 10 | 7% | 2-18% |
| ci-repair | 6 | 0 | 3 | 2 | 1 | 0% | 0-56% |
| docs-tooling | 7 | 3 | 2 | 2 | 0 | 60% | 23-88% |
| lean | 2 | 0 | 1 | 0 | 1 | 0% | 0-79% |
| measurement | 3 | 0 | 3 | 0 | 0 | 0% | 0-56% |
| research | 43 | 0 | 32 | 3 | 8 | 0% | 0-11% |

## Interventions and recovery

- Redirects per episode: mean 0.02, median 0
- Nudges per episode (agent stopped, human restarted it; counted against): mean 0.13, median 0
- Unblocks per episode: mean 0.02, median 0 (reported apart, not counted against)
- Hook messages: 3 (neutral)
- Self-recovery: 64/70 incidents fixed without a human message (91%, 95% CI 83-96%)
- Classifier accuracy on the human-audited sample: no audited messages yet

## Cost

No tokens or USD recorded.

## Weekly series (by week the episode ended, Monday start)

| week | episodes | unsupervised success | fail | pending | excluded | rate | 95% CI |
|:--|--:|--:|--:|--:|--:|--:|:--|
| 2026-11-09 | 9 | 3 | 2 | 2 | 2 | 60% | 23-88% |
| 2026-11-16 | 33 | 0 | 28 | 0 | 5 | 0% | 0-12% |
| 2026-11-23 | 19 | 0 | 11 | 5 | 3 | 0% | 0-26% |

## Episodes

| episode | state | reason |
|:--|:--|:--|
| E-03c8ebff3d50 | fail | CI not green at merge |
| E-084895121e13 | fail | CI not green at merge |
| E-0e0fea8c49b7 | excluded | record excluded (see check evidence) |
| E-11e95656eb81 | excluded | record excluded (see check evidence) |
| E-1a72459d6fec | fail | CI not green at merge |
| E-1e17f9bfe1c0 | unsupervised_success | all conditions met |
| E-262b7091da7f | fail | CI not green at merge |
| E-27eee3ca0ca3 | fail | CI not green at merge |
| E-28e07de291ae | pending | revert window not elapsed |
| E-2bfc2ebe9596 | fail | CI not green at merge |
| E-2f5e35131477 | pending | revert window not elapsed |
| E-3118e74931d1 | pending | revert window not elapsed |
| E-3afe530593fb | fail | partial and merged |
| E-40986cd4b796 | fail | CI not green at merge |
| E-42b034bdb377 | fail | CI not green at merge |
| E-43501fe13d30 | fail | CI not green at merge |
| E-4653a37264df | fail | nudge |
| E-5049c29c96d5 | fail | CI not green at merge |
| E-532c35d51511 | excluded | record excluded (see check evidence) |
| E-6a038dcffe52 | fail | nudge |
| E-74e7451485a4 | fail | partial and merged |
| E-784b9d24e07e | fail | CI not green at merge |
| E-7c630bf2d4f4 | fail | CI not green at merge |
| E-7d859bca1ec3 | fail | nudge |
| E-84230552feb3 | fail | CI not green at merge |
| E-851f0f1d1403 | fail | nudge |
| E-8a1dcd84022b | fail | CI not green at merge |
| E-8b80da778253 | fail | nudge |
| E-8df3f3cbad23 | excluded | record excluded (see check evidence) |
| E-94b1c9739f4d | pending | revert window not elapsed |
| E-96bdfe264fbe | fail | CI not green at merge |
| E-9ad1262e3c79 | fail | CI not green at merge |
| E-9d405946168c | excluded | record excluded (see check evidence) |
| E-9d563f7250a9 | fail | CI not green at merge |
| E-9e564213b742 | fail | CI not green at merge |
| E-a49eeb671cd3 | fail | CI not green at merge |
| E-b0ff5c66bef0 | unsupervised_success | all conditions met |
| E-bb0a5c6e4d3b | fail | CI not green at merge |
| E-c3640ca1ca45 | excluded | record excluded (see check evidence) |
| E-c54f33feab63 | pending | revert window not elapsed |
| E-c5916da48f23 | fail | CI not green at merge |
| E-c722c55f5d77 | unsupervised_success | all conditions met |
| E-c7d10a880e53 | fail | CI not green at merge |
| E-c7fadc8ae2a7 | fail | redirect |
| E-cc703d897baa | fail | partial and merged |
| E-cd7d3f0810c2 | pending | revert window not elapsed |
| E-ceb6a90921eb | excluded | record excluded (see check evidence) |
| E-d024d5de01cd | fail | CI not green at merge |
| E-d0c34e9d2422 | fail | CI not green at merge |
| E-d3e2e7e3a740 | fail | CI not green at merge |
| E-dd69689d4b09 | fail | nudge |
| E-de684eb46932 | fail | CI not green at merge |
| E-e224a6181c35 | excluded | record excluded (see check evidence) |
| E-e353fbdbd1ca | excluded | record excluded (see check evidence) |
| E-e45bfa70cf67 | pending | revert window not elapsed |
| E-e803d1d21ce1 | fail | CI not green at merge |
| E-eba70c32a41f | fail | partial and merged |
| E-ee2399dd5f72 | fail | CI not green at merge |
| E-f02f8e96ac5a | excluded | record excluded (see check evidence) |
| E-f0c2ebbcf8bb | fail | CI not green at merge |
| E-f5ede8f3ffdd | fail | CI not green at merge |
