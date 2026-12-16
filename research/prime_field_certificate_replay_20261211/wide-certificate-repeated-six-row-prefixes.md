# Rotating templates with repeated six-row prefixes

PR #172 distinguishes many repeated leading pairs with an additional exact pair at row four. The fixtures here repeat all three early pairs at each anchor. A separating row at index six provides a later exact discriminator.

The two templates share period 257 or 263 and begin with 36 seven-row blocks. A block contains the common six-row prefix followed by one unique separating row. The two templates have disjoint separators and suffixes. The 16-record schedule uses A,A,A,B twice and then A,B four times. Record `i` rotates by `7 * (35 * i % 36)`. The second record's phase is 245, after 35 matching six-row prefixes. The two variants change row 13 and either `period + 13` or `period + 16`.

## Independent baseline

A separate build of the PR #172 reader at `131a7d8` used GCC 14.2.0 and CPython 3.12.14. Each observation was the median of 15 groups of eight decisions on warm files on CPU 2. The table gives ranges in microseconds per stream across seeds 133–135.

| Period | Other changed row | Bits | Uncapped | 12,378 bytes | 18,558 bytes |
| --- | --- | ---: | ---: | ---: | ---: |
| 257 | period + 16 | 61 | 61.717–64.972 | 68.112–71.414 | 67.500–67.787 |
| 257 | period + 16 | 62 | 61.933–65.477 | 67.034–70.055 | 65.472–69.579 |
| 257 | period + 16 | 63 | 64.898–67.247 | 71.071–72.173 | 64.006–68.626 |
| 257 | period + 13 | 61 | 64.125–65.386 | 69.037–69.551 | 65.759–69.590 |
| 257 | period + 13 | 62 | 61.422–69.985 | 68.800–69.934 | 66.893–72.535 |
| 257 | period + 13 | 63 | 60.115–66.530 | 69.207–77.104 | 67.983–73.889 |
| 263 | period + 16 | 61 | 34.674–34.962 | 36.576–36.835 | 35.261–36.932 |
| 263 | period + 16 | 62 | 34.467–35.158 | 36.696–37.819 | 34.962–38.474 |
| 263 | period + 16 | 63 | 34.476–38.415 | 36.599–39.304 | 34.908–38.027 |
| 263 | period + 13 | 61 | 34.750–36.961 | 36.761–39.336 | 35.220–36.282 |
| 263 | period + 13 | 62 | 34.800–36.771 | 36.908–38.708 | 35.407–38.412 |
| 263 | period + 13 | 63 | 34.239–34.553 | 36.450–38.334 | 35.061–35.218 |

The separate UBSan build agreed with affine replay on complete and short valid streams, an invalid sum, a partial header, and a partial body at all caps and field widths. The verifier sources at fixture checkpoint `88789e0` are identical to `131a7d8`. Run `wide-certificate-streaming.py` with `--read-ahead --timing-chunk-cap CAP` and select `six257-*` and `six263-*` to reproduce these workloads.

## Matched verification results

The matched run alternated binaries within each of 15 groups of 24 decisions per observation. The source at `131a7d8` and the candidate used the same flags and warm files on CPU 2. The independent builds alternated library load order across passes. One pooled field and workload cell contains 15 paired observations across three seeds and five passes in separate processes. Each timing includes open, hashing, membership, framing, reads, and replay.

| Read mode | Shared period | Changed rows | #172, µs | Separating-row recovery, µs | Throughput ratio |
| --- | ---: | --- | ---: | ---: | ---: |
| Uncapped | 257 | 13 and period + 13 | 63.666–65.601 | 27.431–27.493 | 2.326–2.401× |
| Uncapped | 257 | 13 and period + 16 | 63.647–67.365 | 27.361–28.286 | 2.359–2.374× |
| Uncapped | 263 | 13 and period + 13 | 37.028–38.933 | 26.170–27.101 | 1.395–1.440× |
| Uncapped | 263 | 13 and period + 16 | 36.027–38.628 | 25.399–27.373 | 1.395–1.449× |
| 12,378 bytes | 257 | 13 and period + 13 | 69.899–71.483 | 24.946–26.602 | 2.719–2.826× |
| 12,378 bytes | 257 | 13 and period + 16 | 69.536–70.936 | 25.392–25.795 | 2.719–2.809× |
| 12,378 bytes | 263 | 13 and period + 13 | 39.601–40.575 | 25.264–26.185 | 1.534–1.585× |
| 12,378 bytes | 263 | 13 and period + 16 | 39.178–40.068 | 25.100–25.932 | 1.506–1.564× |
| 18,558 bytes | 257 | 13 and period + 13 | 67.816–68.241 | 24.971–25.563 | 2.687–2.705× |
| 18,558 bytes | 257 | 13 and period + 16 | 67.684–68.113 | 24.837–25.613 | 2.663–2.704× |
| 18,558 bytes | 263 | 13 and period + 13 | 37.373–38.162 | 25.082–25.225 | 1.453–1.490× |
| 18,558 bytes | 263 | 13 and period + 16 | 36.670–37.649 | 25.155–25.633 | 1.464–1.483× |

All 36 target cells reached **1.395–2.826×** pooled throughput against PR #172. Each pooled ratio is the median of paired baseline-to-candidate, per-batch timings. The lowest individual control median was 0.889×. Individual control medians below 0.95× totaled 24.

| Control suite | Field and workload cells | Lowest pooled ratio vs. #172 |
| --- | ---: | ---: |
| Uncapped workloads | 315 | 0.979× |
| 12,378-byte capped controls | 96 | 0.983× |
| 18,558-byte capped controls | 96 | 0.986× |

## Search bounds and exact verification

When the prefix and third-pair searches nominate the same failed phase, the cold retry first compares row six at that phase. A match there rules out a different unique match. Otherwise the retry scans at most one period for a complete match to row six. A unique match can nominate a different phase. Equal or ambiguous results yield no duplicate proof. The reader still makes at most two sparse proof attempts per retained slot.

Same-period admission checks the leading pair, the pair at row four, and row six before counting a full rotated seed comparison. An exact duplicate agrees at all three positions. Admission still declines an exact duplicate or exhaustion of 32 full comparisons. The seed and complete record proofs, the one-attempt-per-refill rule, and the 24,720-byte staging array are unchanged.

The earlier inlined scan moved the linked uncapped entry by 224 bytes even though the entry object was byte-identical. Instrumentation confirmed the unique-row controls never entered long continuation or the retry. Compiling the scan out of line corrected those controls in the focused comparison. Adding the failed-phase row check avoids a scan on the separate paired long control that remained below the limit in that earlier build.

The instrumented UBSan probe recovered offset 245 after both early searches returned the same phase, and it exercised both retained slots. Repeated separating rows produced no unique proposal. A repeated seven-row prefix exhausted the admission comparison budget without replacing either slot. The probe also checked exact rotated duplicates, invalid sums, rejected hints, preserved staged bytes and cursors, overlap, short records, and partial pipe reads at all caps and field widths. All 53 unit tests and all three full affine and UBSan suites passed. Run the full checks with `--read-ahead --sanitize --checks-only --timing-chunk-cap CAP`.

## Next checkpoint

The selected row can itself recur even when the template has other distinguishing rows. Test whether a bounded neighboring-row check can preserve useful phases without spending extra full proofs on ambiguous offsets.
