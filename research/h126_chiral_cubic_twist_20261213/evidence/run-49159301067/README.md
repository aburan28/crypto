# H126 normalized marked cubic phase: run 49159301067

This directory imports the minimal scientific evidence from the sole admitted
credential-free custody run. The frozen candidate passes its derivation-corpus
admission rule. `[pcc:unverified]`

## Fixed identities

- GitHub run: [`49159301067`](https://github.com/isogeny-labs/crypto/actions/runs/49159301067), attempt 1.
- Workflow revision: `524bac26469d9cff05e0b95b89bf5b0db0448251`.
- Scientific source revision:
  `51e5cdf742fd88cd1586bc17f959414864bc8e25`.
- Frozen protocol: `H126-NORMALIZED-MARKED-CUBIC-PHASE-DERIVATION-001`.
- Domain: all 150 nonidentity points (75 target-negation pairs) on the public
  toy curve `y^2 = x^3 + x + 4` over `F_157`, of prime order 151.

## Frozen result

| Observable | Result |
|---|---:|
| target rows | 150 |
| unique normalized eight-marker vectors | 146 |
| target-negation pairs distinguished on a marker regular for both | 75/75 |
| regular marker entries compared | 584 |
| complete vectors distinguished | 75/75 |
| branch / pole symbols | 8 / 8 |
| raw rows changed under the scale controls | 150/150 |
| normalized scale failures | 0 |
| admitted by the frozen rule | yes |

The closed alternating-trace control remains null: 0/75 ordered trace
differences and 0/150 nonzero Vandermonde rows. The two separately frozen
coordinate-scale controls, `u=2` and `u=3`, satisfy the exact raw laws and
produce the same normalized phase vector in every row. No candidate was
fitted after observing this result. `[pcc:unverified]`

The admission is structural: this run contains no scalar labels, digit
classifier, target-scalar decoder, complexity fit or timing claim. The
protocol permits a separately frozen fresh-panel test; it does not promote
this derivation corpus into that panel. `[pcc:unverified]`

## Exact semantic cost

| Stream | add/sub | mul | inv | pow mul | group add | group double | marker evals | class evals |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| primary | 12,484 | 61,206 | 2,265 | 50,784 | 156 | 151 | 1,200 | 2,368 |
| both scale controls | 37,484 | 156,628 | 6,616 | 128,632 | 2,100 | 600 | 2,400 | 4,736 |

These counters are part of the independently recomputed stream. Workflow wall
time is transport diagnostics only and is not used as a scientific
measurement. `[pcc:unverified]`

## Custody and replay

All four workflow jobs succeeded. The build, evidence and separate-replay ZIP
identities are recorded in `custody.json`; all internal manifests pass. Three
producer executions are byte-identical, three native verifier executions pass,
and both five-mutation suites reject changes to the phase, special symbol,
coordinate, cost and trace streams. After download, the retained static
verifier was executed once more against `phases.tsv`, `summary.json`,
`costs.tsv` and the retained H125 input and passed. `[pcc:unverified]`

The first two custody runs remain separate zero-scientific-attempt records:
`49154824138` stopped at the OIDC subject gate and `49156706180` stopped at AWS
role assumption. Neither produced panel output.

## Imported files

- `phases.tsv`, `summary.json`, and `costs.tsv`: raw primary scientific stream.
- `run.json`, `replay.json`, and `build-info.json`: workflow and replay records.
- `mutation-rejections.tsv` and `replay-mutation-rejections.tsv`: both
  corruption suites.
- `verifier.stdout`, `replay-verifier.stdout`, `third-verifier.stdout`, and
  `off-artifact-verifier.stdout`: verifier receipts.
- `custody.json`: immutable GitHub job and artifact identities.
- `SHA256SUMS`: hashes of every imported file except itself.

The complete downloadable artifacts remain attached to the GitHub run under
the IDs and ZIP hashes in `custody.json`.
