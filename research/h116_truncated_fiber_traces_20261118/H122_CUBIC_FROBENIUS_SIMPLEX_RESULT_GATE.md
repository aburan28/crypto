# H122 cubic Frobenius simplex result gate

Protocol: `H122-CUBIC-TRACE-TORSOR-FROBENIUS-SIMPLEX-001`

Qualified workflow run: `49090073943`, attempt `1`, workflow run number `2`,
at revision `55514e83e5ebdfba5ae85dccb1ebcde26f96921a`.

Frozen outcome: **`CALIBRATED_NONEXACT`** [pcc:unverified]

| arm | matches / 248 | polarity | qualified p |
|---|---:|---:|---:|
| primary | 124 | 0 | `4097/4097` |
| seeded | 142 | 1 | not retained |
| second field | 132 | 0 | not retained |
| scaled model | 134 | 1 | not retained |
| pair rotation | 124 | 0 | not retained |
| rational zero | 124 | descriptive | inapplicable |
| planted | 248 | 0 | positive control |

No replacement was fit. Both hosted artifact ZIPs match their Actions upload
digests and every internal manifest passes. Two producer triples and two
verifier receipts agree byte for byte; five rebound mutations are refused.
[pcc:unverified]

The result hash is
`f51baef6ca851a9a53cd68b54f1a9a2eb2808688c4a8f0c9d8356ad5bd8576e2`.
The decoded ledger and seed hashes are
`4b111f8a096e2f311012a8520a2722ee131aa0e70ce8dc21d09073dd9bf3eac3`
and
`62f2470d25af74da06a87e0e5667658916f3e276f735171aacad2cdabbf32efa`.

The protocol-completeness gate is **partial**: separate control-null
calibrations were omitted from the qualified producer, and the qualified
verifier does not independently bind every reported control score or rebuild
the placebo/rational controls. The deterministic frozen-data audit records
this rather than silently promoting the run to full protocol conformance.

This is no scalar decoder, generic ECDLP algorithm, subexponential result or
speed claim. [pcc:unverified]
