# H117 quadratic trace-fiber source erratum

Protocol: `H117-QUADRATIC-TRACE-FIBER-RELATIVE-HOLONOMY-OOS-001`.

The first post-gate run is retained as unqualified. Its candidate, controls,
scores and operation totals reconstructed, but two result-contract omissions
prevent qualification:

1. the curve field named `selector_bit_agreement` actually counted candidate
   bit agreement and did not serialize the transformed selected point needed
   to verify selector-point agreement; and
2. shuffle/score work was deterministic but had no separate statistics-cost
   bucket, contrary to the protocol's cost partition.

No candidate tuple order, character, curve, target, seed, control, tie break,
mutation or decision rule changes. The source-only repair serializes each
scaled selected tuple, reports selector-point and candidate-bit agreement
under distinct names, and adds exact counts of label comparisons, polarity
comparisons, shuffle swaps and seed derivations. [pcc:unverified]

## Corrected source hashes

```text
1686b2f614a0941dd23ea710e5261b9f80b3841a57a6db8b400b1b628eba8e70  h117_quadratic_trace_holonomy.rs
2935b9c233fa039d9818c6c7e6893bc0959a2514fe095d35546f162b15086c45  h117_quadratic_trace_holonomy_verify.rs
```

Every other frozen hash in the source gate remains unchanged. Both corrected
sources compile under the same Rust 1.100.0 command with warnings denied, and
both unchanged label-free self-tests pass. The corrected scored entry points
have not executed. [pcc:unverified]

## Replacement rule

After this erratum is committed and pushed, rerun two producers and two
verifiers from scratch. The corrected result may differ from the unqualified
result only by the additional scaled-selector coordinates, the corrected
field name/agreement count and the new statistics ledger. All previously
serialized candidate/control values, scientific scores, seed receipt and
arithmetic operation counts must remain identical. Then run the same three
frozen mutation classes against the corrected bytes.
