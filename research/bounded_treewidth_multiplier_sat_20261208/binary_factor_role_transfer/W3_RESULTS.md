# Width-three semantic-role transfer result

Verdict: **ADVANCE**. The registered `(row=1,column=1)` XOR association
survives the disclosed width-three replay, 4,096-restart audits under both
heuristics, exact integer contraction accounting, separator-rank checks,
determinism repeat, mutation control, and independent old-runner replay.

This opens only the protocol gate for a separately bound width-four holdout.
It is not a family or index-calculus complexity claim.

## Exact structural result

| Audit | Baseline | Candidate | Candidate change |
|---|---:|---:|---:|
| min-fill champion width | 8 | 8 | 0 |
| min-fill champion operations | 5,986 | 5,964 | -22 (-0.367524%) |
| min-degree champion width | 8 | 8 | 0 |
| min-degree champion operations | 7,234 | 6,380 | -854 (-11.805364%) |
| pooled champion operations | 5,986 | 5,964 | -22 (-0.367524%) |
| strict edges | 87 | 87 | 0 |
| strict maximum degree | 4 | 4 | 0 |
| live nonconstant gates | 21 | 22 | +1 |

Every one of the 4,096 restarts in each heuristic/arm produced a distinct
order. Candidate champions are nonworse for both registered heuristics, and
the pooled champion is strictly better under the frozen lexicographic score.

## Exact resource result

| Resource | Baseline | Candidate | Candidate change |
|---|---:|---:|---:|
| final exact count | 64 | 64 | 0 |
| scalar additions | 5,506 | 5,488 | -18 |
| scalar multiplications | 9,533 | 9,512 | -21 |
| maximum coefficient bits | 7 | 7 | 0 |
| peak live table entries | 481 | 477 | -4 |
| peak live payload bits | 474 | 389 | -85 |
| maximum canonical separator rank | 8 | 8 | 0 |
| best balanced rank at width-attaining steps | 2 | 2 | 0 |

No rank audit was censored and the resource-regression list is empty.

## Controls and custody

- Both authorized calls exited zero. Their baseline, candidate, mutation,
  report and stdout bytes are identical; both stderr files are empty.
- All 64 multiplication inputs pass, the local eight-row role truth table has
  zero failures, and the outer-AND mutation is caught at packed assignment 12.
- The sealed width-three candidate and order identities pass unchanged.
- The old runner's baseline and candidate reports exactly equal the new
  report's compatibility strict reports, including orders and canonical
  digests.
- The merged pre-call receipt is SHA-256
  `47038861149b1d926eaa9d8d28290ca184d0ccef96bc7f310d5a8dc6cd05ade5`;
  the release runner is SHA-256
  `25a7883b9af26b2035003c58e4388d803e40637f371fe73a9319d4fabddc02ca`.

The canonical machine summary is `W3_SUMMARY.json`; full rank certificates,
order histograms and seed-score digests are retained in both `report.json`
artifacts. Runs are local and evidence is stored in Git. S3 was not used.
[pcc:unverified]
