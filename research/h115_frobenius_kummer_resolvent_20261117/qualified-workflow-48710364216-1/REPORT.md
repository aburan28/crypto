# H115 GitHub custody result: censored by the frozen control cardinality

## Result

The sole frozen, first-attempt dispatch of H115 did not complete the planned
15-row candidate panel or its controls. GitHub Actions run
[`48710364216`](https://github.com/isogeny-labs/crypto/actions/runs/48710364216)
built the exact source and independent verifier closure, invoked the producer
exactly once, retained a 27-record prefix, and stopped when random-line
control replicate 4 could not be drawn for the first row.

The result is `CENSORED_FROZEN_RANDOM_LINE_CARDINALITY`, not a candidate win
or loss. The first row has subgroup order `r = 5`. A normalized nonzero line
identifier is an element of `(Z/5Z)^*`, so there are at most `r - 1 = 4`
distinct identifiers. The frozen protocol requested eight distinct
random-line controls. The retained prefix already contains all four IDs
`{1,2,3,4}`; therefore the fifth distinct draw is impossible even before the
non-eigen filter is considered.

![Frozen control-cardinality boundary](control-cardinality.svg)

## What ran

The admission receipt records one indexed dispatch, run attempt 1, exact main
revision `90b60356e8a357d05c6a0a209ff193e4d721d3d2`, and no cancelling
concurrency. The build job compiled producer revision
`6d8def547359e858e00377dddf6c688c1f1e254a` with Rust 1.100.0 and retained
the independently frozen verifier. Its source/binary manifests pass.

The run job invoked that producer once, with zero scientific retries and no
AWS credentials. It exited 1 and wrote:

```text
h115 producer error: failed to draw a distinct non-eigen control line
```

The terminal receipt binds the prefix as 13,161 bytes with SHA-256
`a755a9aac94370dfa30c7cffb36a09d08d1e380922b426be7a9cacaef2247dee`.
The workflow's verify and replay jobs were skipped after the producer failure.
A post-run invocation of the exact frozen verifier rejected the retained bytes
with `last record is not the summary`, as required for an incomplete packet.

## Candidate and controls

The prefix stops on curve `h115-fp7-a1-b1-r5-d4`, multiplier 1:

| observed arm | line ID | moments | independently recomputed best score | tied predicate IDs |
|:--|--:|--:|--:|--:|
| candidate | — | 4 | 2 / 4 | 67 |
| random-line replicate 0 | 4 | 4 | 2 / 4 | 73 |
| random-line replicate 1 | 3 | 4 | 2 / 4 | 73 |
| random-line replicate 2 | 1 | 4 | 2 / 4 | 73 |
| random-line replicate 3 | 2 | 4 | 2 / 4 | 73 |

The result-only native auditor is digest-bound to the retained prefix and
independently recomputes the frozen 648-predicate family from all 54 channel
values. It confirms every listed score, best-ID set, the candidate exact
bitmap, unique line IDs, and `4 < 8`. Two fail-closed tests cover the exact
prefix and a digest-breaking score mutation. This audit is deliberately
bounded: it does not invent missing rows or replace the terminal frozen
verifier. No PCC claim is minted: this custody audit has no coordinate-only
ECDLP evaluator and therefore does not satisfy the repository's PCC gate.

The following planned evidence is absent: 14 remaining candidate rows, 44
remaining random-line summaries, all 48 matched-label controls, 366
rational-line moments, 122 coordinate-isomorphism moments, decoder results,
the terminal summary, and all eight mutation replays.

## Artifact custody

| retained ZIP | GitHub ID | bytes | SHA-256 |
|:--|--:|--:|:--|
| admission | `16485891089` | 611 | `73b60f4d6419da2c03376e422ccf80fb0c726ccb08f2433f92120a96df9e2183` |
| exact build closure | `16486140164` | 5,131,067 | `d037d68bb5d3f81a8fb8bf48e9318ee4d6c8cca67aac39d00566fdd1d421ae6d` |
| producer evidence | `16485172481` | 15,758 | `79c9e535729f192ebcb9879b4e7274b4548b9483d269284e9f1ed66a001d0eb4` |

`ARTIFACTS.json` records every retained member and job-log digest. The small
admission, run, manifest, stderr, exit, and JSONL bytes are committed here;
the large exact build closure remains in GitHub under the 30-day retention
policy.

## Decision and next experiment

The frozen protocol permits neither rerun nor a fitted replacement. None was
issued. The original outcome remains censored.

A prospective successor may preserve eight random controls by sampling with
replacement, or set the number of distinct normalized lines to
`min(8, r - 1)` and freeze the changed estimand before dispatch. It must be a
new protocol and should add a preflight assertion that each row's requested
distinct-control count does not exceed the available normalized line space.
That is a repair proposal, not a reinterpretation of this run.

No performance metric or graph is admitted. Nothing here supports a speed,
subexponential, scalar-recovery, complete-ECDLP, or generic-curve claim.
