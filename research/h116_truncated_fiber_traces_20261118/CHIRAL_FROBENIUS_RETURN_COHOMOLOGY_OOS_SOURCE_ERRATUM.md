# H116 rational-subgroup return-cohomology source erratum

Protocol: `H116-CHIRAL-FROBENIUS-RETURN-COHOMOLOGY-OOS-007`

Erratum ID: `H116-RETURN-COHOMOLOGY-SOURCE-ERRATUM-001`

Filed after preserving the first source-frozen output and its two passing
independent replays, but before qualifying that output or executing any
mutation control. [pcc:unverified]

## Retained unqualified output

The first pushed producer ran twice byte-identically:

```text
34fbd64ceff6eebfc4152bb604e15f5c3e68b216a1f5dabf819723637844c296
```

Both verifier runs passed with `4,396,352` repeated-addition steps. The
scientific candidate and control counts reproduced, but the output is not the
qualified experiment result because the source audit found two protocol
implementation defects:

1. constructing the frozen coordinate inputs from the known enumeration
   scalar was charged inside the `coordinate_evaluator` cost bucket; and
2. the producer serialized each input and preimage into its coordinate digest
   but did not locally parse those strings back before accepting the cell.

## Exact correction

The corrected producer:

- adds `input_generation` as a separate cost bucket and moves only the
  known-scalar target construction there; and
- parses the exact serialized point text for every input and preimage and
  rejects unless it round-trips to the same point before hashing the row.

No curve, target, level, inverse, candidate, control, decoder, theorem,
acceptance rule, verifier source or coordinate-digest format changes. The
rerun must reproduce every non-cost field and every coordinate digest. Its
`producer_total` must equal the former total; only the cost partition and
result-file hash may change.

## Corrected source hash and receipt

```text
2fc233b7b035c34aed620f3adf7668aba015b49e878929e5595a13fba86f34b2  h116_return_cohomology_oos.rs
8c74be6233cb4a33a7ccfda5ac64fb14fa45ff2924ad79baa78c35cb0eec1ba2  h116_return_cohomology_oos_verify.rs
```

The corrected producer compiles under the pinned Rust 1.100 compiler with
`-D warnings -C opt-level=2`; only its self-test was executed before this
erratum was committed:

```text
h116 return-cohomology OOS selftest: pass points=9 closure_checks=81
```

After this erratum and the corrected source are pushed, run the exact original
launch contract twice, verify both outputs twice, compare every scientific
field to the retained unqualified output, and then execute the three frozen
mutations. [pcc:unverified]
