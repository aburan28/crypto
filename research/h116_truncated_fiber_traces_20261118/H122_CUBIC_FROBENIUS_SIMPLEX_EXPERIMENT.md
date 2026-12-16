# H122 cubic Frobenius simplex experiment

Scientific protocol: `H122-CUBIC-TRACE-TORSOR-FROBENIUS-SIMPLEX-001`

Custody protocol: `H122-CUBIC-FROBENIUS-SIMPLEX-CUSTODY-REPAIR-002`

Qualified run: GitHub Actions `49090073943`, attempt 1, workflow run number 2

Merged-main revision: `55514e83e5ebdfba5ae85dccb1ebcde26f96921a`

Frozen outcome: **`CALIBRATED_NONEXACT`**

Evidence status: `[pcc:unverified]`

## Frozen observation

The coordinate-minimum cubic trace-torsor section did not produce exact
scalar parity on the unchanged four-curve, 248-target panel. The frozen
primary selected polarity 0 and matched 124/248 targets. All 4,096 frozen
pair-orientation null statistics met or exceeded the observed statistic, so
the plus-one empirical value is `4097/4097 = 1`.

| arm | better-polarity matches | polarity | qualified calibration |
|---|---:|---:|---:|
| coordinate-minimum primary | 124/248 | 0 | `4097/4097` |
| seeded exact-orbit section | 142/248 | 1 | not retained by frozen producer |
| second cubic presentation | 132/248 | 0 | not retained by frozen producer |
| lambda-four square model | 134/248 | 1 | not retained by frozen producer |
| pair-rotation placebo | 124/248 | 0 | not retained by frozen producer |
| rational zero section | 124/248 | descriptive | complement-pair null inapplicable |
| planted scorer | 248/248 | 0 | positive control |

No alternate character, tuple order, exception, curve, decoder, or
replacement arm was fit.

## Per-curve frozen observations

| curve | primary | seeded | second field | scaled model |
|---|---:|---:|---:|---:|
| `p=43, r=47` | 24 | 26 | 24 | 32 |
| `p=47, r=59` | 34 | 34 | 30 | 36 |
| `p=59, r=67` | 36 | 34 | 36 | 34 |
| `p=67, r=79` | 40 | 48 | 44 | 46 |

These per-curve rows use independently selected best polarities and therefore
are descriptive; they are not components of the single frozen global test.

## Costs retained by the producer

Across setup, all four section arms, statistics and output construction, the
producer counted:

| operation | count |
|---|---:|
| base-field additions | 7,435,298,949 |
| base-field multiplications | 7,781,406,858 |
| cubic-field additions | 28,730,824 |
| cubic-field multiplications | 432,300,381 |
| cubic-field inversions | 4,092,120 |
| exponent bits | 284,105,092 |
| Frobenius applications | 27,389,736 |
| point additions | 4,122,214 |
| point doublings | 770 |
| enumerated field x-values | 2,068,416 |
| enumerated points / trace evaluations | 2,061,348 |
| Legendre calls | 992 |
| seed derivations | 4,472 |
| label comparisons | 1,018,040 |

The qualified producer wall times were 27.32 and 27.37 seconds with peak RSS
59,416 and 59,524 KiB. The independent verifier wall times were 14.18 and
14.06 seconds with peak RSS 169,444 and 169,316 KiB. These are diagnostic
GitHub-hosted timings, not a speed comparison. The retained result does not
partition the aggregate counters into every setup/query/statistics bucket or
report the promised cold-single-target and amortized-lookup derived values;
those protocol obligations remain unmet.

## Custody and replay

The exact scientific run followed the retained failed run `49087268497`; it
was a new protocol-002 dispatch rather than a GitHub rerun. Every job passed:

```text
151004371261  contract  success
151004419358  build     success
151004524253  run       success
```

The connector-downloaded hosted ZIP bytes match the Actions upload digests:

```text
16665778869  h122-build-49090073943-1     b0e251009dec7e5f82b2d50931b18d9360e76c4e5d58aca0bd41077af499cde7
16666470651  h122-evidence-49090073943-1  c5529f1c69da47e12b7335866b108fa35843b304a21ce9cb7d1e2885591c7c54
```

Both internal manifests pass. Two result/ledger/seed triples are byte
identical. Two separately invoked verifier receipts are byte identical and
report 992 reconstructed section rows. The verifier refused all five rebound
mutations with exit 1: selected point (`off-curve row`), determinant
(`determinant mismatch`), bit (`bit mismatch`), pair (`trace mismatch`) and
seed (`seed mismatch`). [pcc:unverified]

Key retained hashes are:

```text
f51baef6ca851a9a53cd68b54f1a9a2eb2808688c4a8f0c9d8356ad5bd8576e2  result.json
4b111f8a096e2f311012a8520a2722ee131aa0e70ce8dc21d09073dd9bf3eac3  decoded ledger.tsv
62f2470d25af74da06a87e0e5667658916f3e276f735171aacad2cdabbf32efa  decoded seed-streams.tsv
352c6f7f338dab2763196938a94c1ce809b0dd2f50f1f1bae48a2af752443afe  custody.json
c6246e7e92851ad414b059898d248ae7079c26e84f2b2ad8c2c971976d811885  original evidence SHA256SUMS
00c80d0d5e5839494ace4228a92e6898fd95f76c0a429153c6de5607687f53ce  original build SHA256SUMS
```

## Protocol-completeness audit

Hosted custody passed, but the frozen implementation did not satisfy every
reporting/verification obligation:

1. it retained null calibration only for the primary although the protocol
   requested separate calibration for every control;
2. the verifier reconstructed the primary, seeded, second and scaled section
   rows and bound the primary score, but did not independently bind every
   reported control score; and
3. it did not reconstruct the pair-rotation or rational controls.

The deterministic retrospective audit applies the already-frozen statistic
and seed stream to the already-frozen complementary-pair rows. It reproduces
the qualified primary and reports seeded `540/4097`, second field
`2124/4097`, scaled model `1671/4097`, pair-rotation `4097/4097`, and planted
`1/4097`. The rational constant-zero control does not obey
`b(-Q)=1-b(Q)`, so the complement-pair null is inapplicable. These are
**nonqualified protocol-audit values**, not a replacement frozen result.
[pcc:unverified]

## Formal boundary and interpretation

The pre-outcome Lean receipt remains unchanged: 3,093 jobs, six audited
declarations, zero failing declarations and zero trusted `native_decide`.
It proves trace-fiber/kernel translation and determinant cyclic/sign laws; it
does not prove anything about the coordinate-minimum section. [pcc:unverified]

This experiment closes only the named small-curve section rule as nonexact on
this panel. It does not establish scalar recovery, a generic prime-field
ECDLP algorithm, subexponential runtime, or a speed improvement. The
`Theta(p^3)` exhaustive map construction remains explicit. [pcc:unverified]
