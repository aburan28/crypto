# H123 structural panel receipt

This receipt freezes the structural output before any H123 candidate-jet
implementation or scalar-labelled evaluation. It is not a scientific outcome.
[pcc:unverified]

The selector and the independently structured checker were compiled with
`rustc 1.100.0 (0ef1bc386 2026-11-09)`, edition 2021, `-O -D warnings`.
The selector's two unit tests passed. Two selector executions were
byte-identical, and the checker independently repeated the full prime/model
scan and required exact equality with all six retained rows. It also checked
the schema, source-token separation, curve nonsingularity, prime field and
group orders, trace, `j`, least affine generator, `[r]G=O`, distinct
`p/r/trace/j`, model exclusions, and the target and pair totals.

The model exclusion list covers the exact H116 admitted and H117 coordinate
models within the scan interval; H118--H120 use primes above 251, and the four
H122 models use primes below 71. Repository search found no exact H116--H122
match for a retained `(p,A,B,r,j)` row.

```text
46996c78795f3b5459aaeb1c268212eecd71b6d48f5491d37a722005b0e9eae6  h123_structural_panel.rs
1c7336e8e0022251bb9f5cb7ba8e6ef8df7b6b43a744dc74d9975d9d68b49716  h123_structural_panel_check.rs
51dbd0f92a2535f124339cf46cbea69f3cad7bab92d44d9ffdc84bdcbb4bcffc  PANEL.json
```

The locked panel has 566 nonidentity targets and 283 negation pairs. Candidate
source must consume this exact panel hash; it must not rerun or alter panel
selection.
