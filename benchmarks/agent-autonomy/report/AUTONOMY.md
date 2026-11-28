# Agent autonomy report (crypto.autonomy/v1)

Episodes: 61 ended since 2026-11-15. Generated 2026-11-28T20:54:07.597390Z. All figures are [pcc:unverified] until a pcc claim cites them.

## Unsupervised success

Rate = unsupervised successes / (successes + failures). Pending episodes are counted apart and left out of the rate. Interval: Wilson 95%.

| task class | episodes | unsupervised success | fail | pending | rate | 95% CI |
|:--|--:|--:|--:|--:|--:|:--|
| all | 61 | 3 | 55 | 3 | 5% | 2-14% |
| ci-repair | 6 | 0 | 6 | 0 | 0% | 0-39% |
| docs-tooling | 7 | 3 | 3 | 1 | 50% | 19-81% |
| lean | 2 | 0 | 2 | 0 | 0% | 0-66% |
| measurement | 3 | 0 | 3 | 0 | 0% | 0-56% |
| research | 43 | 0 | 41 | 2 | 0% | 0-9% |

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

| week | episodes | unsupervised success | fail | pending | rate | 95% CI |
|:--|--:|--:|--:|--:|--:|:--|
| 2026-11-09 | 9 | 3 | 6 | 0 | 33% | 12-65% |
| 2026-11-16 | 33 | 0 | 33 | 0 | 0% | 0-10% |
| 2026-11-23 | 19 | 0 | 16 | 3 | 0% | 0-19% |

## Episodes

| episode | state | reason |
|:--|:--|:--|
| E-03c8ebff3d50 | fail | CI not green at merge |
| E-084895121e13 | fail | CI not green at merge |
| E-0e0fea8c49b7 | fail | CI not green at merge |
| E-11e95656eb81 | fail | CI not green at merge |
| E-1a72459d6fec | fail | CI not green at merge |
| E-1e17f9bfe1c0 | unsupervised_success | all conditions met |
| E-262b7091da7f | fail | CI not green at merge |
| E-27eee3ca0ca3 | fail | CI not green at merge |
| E-28e07de291ae | fail | CI not green at merge |
| E-2bfc2ebe9596 | fail | CI not green at merge |
| E-2f5e35131477 | pending | revert window not elapsed |
| E-3118e74931d1 | fail | CI not green at merge |
| E-3afe530593fb | fail | CI not green at merge |
| E-40986cd4b796 | fail | CI not green at merge |
| E-42b034bdb377 | fail | CI not green at merge |
| E-43501fe13d30 | fail | CI not green at merge |
| E-4653a37264df | fail | nudge |
| E-5049c29c96d5 | fail | CI not green at merge |
| E-532c35d51511 | fail | CI not green at merge |
| E-6a038dcffe52 | fail | nudge |
| E-74e7451485a4 | fail | CI not green at merge |
| E-784b9d24e07e | fail | CI not green at merge |
| E-7c630bf2d4f4 | fail | CI not green at merge |
| E-7d859bca1ec3 | fail | nudge |
| E-84230552feb3 | fail | CI not green at merge |
| E-851f0f1d1403 | fail | nudge |
| E-8a1dcd84022b | fail | CI not green at merge |
| E-8b80da778253 | fail | nudge |
| E-8df3f3cbad23 | fail | CI not green at merge |
| E-94b1c9739f4d | pending | revert window not elapsed |
| E-96bdfe264fbe | fail | CI not green at merge |
| E-9ad1262e3c79 | fail | CI not green at merge |
| E-9d405946168c | fail | CI not green at merge |
| E-9d563f7250a9 | fail | CI not green at merge |
| E-9e564213b742 | fail | CI not green at merge |
| E-a49eeb671cd3 | fail | CI not green at merge |
| E-b0ff5c66bef0 | unsupervised_success | all conditions met |
| E-bb0a5c6e4d3b | fail | CI not green at merge |
| E-c3640ca1ca45 | fail | CI not green at merge |
| E-c54f33feab63 | fail | CI not green at merge |
| E-c5916da48f23 | fail | CI not green at merge |
| E-c722c55f5d77 | unsupervised_success | all conditions met |
| E-c7d10a880e53 | fail | CI not green at merge |
| E-c7fadc8ae2a7 | fail | redirect |
| E-cc703d897baa | fail | CI not green at merge |
| E-cd7d3f0810c2 | fail | CI not green at merge |
| E-ceb6a90921eb | fail | CI not green at merge |
| E-d024d5de01cd | fail | CI not green at merge |
| E-d0c34e9d2422 | fail | CI not green at merge |
| E-d3e2e7e3a740 | fail | CI not green at merge |
| E-dd69689d4b09 | fail | nudge |
| E-de684eb46932 | fail | CI not green at merge |
| E-e224a6181c35 | fail | CI not green at merge |
| E-e353fbdbd1ca | fail | CI not green at merge |
| E-e45bfa70cf67 | pending | revert window not elapsed |
| E-e803d1d21ce1 | fail | CI not green at merge |
| E-eba70c32a41f | fail | CI not green at merge |
| E-ee2399dd5f72 | fail | CI not green at merge |
| E-f02f8e96ac5a | fail | CI not green at merge |
| E-f0c2ebbcf8bb | fail | CI not green at merge |
| E-f5ede8f3ffdd | fail | CI not green at merge |
