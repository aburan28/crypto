# Conflicting period witnesses

The `conflict257` and `conflict263` fixtures use distinct long templates in opposite first-template orders. The 16-record schedules retain the fixed phases and shared early six-row motif. Tail rows are disjoint across the templates.

Both candidate periods match the four-row windows at rows four, twelve, 124, and 245. The periodic seed also copies the rows at the first witness, row 186, to the locations reached by the rival period. Each record replaces row zero and either `period + 186` or `period + 188` with valid ordinary rows. The changed row masks the true period at the first witness and leaves the rival's match intact. The separate four-row window starting at row 217 matches only the true period.

The grid has 36 cells across both orders, both changed-row patterns, 61–63-bit fields, and the uncapped, 12,378-byte, and 18,558-byte modes. Seed timings use seeds 133–135. PR #178 supplies the independent baseline.

## Independent baseline

The unchanged PR #178 verifier and bindings at `6efcdb7` were built separately with GCC 14.2.0. The read-ahead reader used reciprocal arithmetic, membership, exceptional-case reciprocals, tangent caching, and the segment row policy. Timings are microseconds per 16-record stream on warm files pinned to CPU 2. Each seed observation is the median of 15 groups of eight decisions. The table gives the ranges over the three seeds.

| First period | Second changed row | Bits | Uncapped | 12,378 bytes | 18,558 bytes |
| ---: | --- | ---: | ---: | ---: | ---: |
| 257 | period + 186 | 61 | 60.580–69.225 | 72.445–83.001 | 71.603–76.768 |
| 257 | period + 186 | 62 | 59.729–61.250 | 74.800–75.835 | 71.599–77.026 |
| 257 | period + 186 | 63 | 59.201–60.992 | 73.057–74.788 | 71.384–74.024 |
| 257 | period + 188 | 61 | 57.618–66.659 | 73.103–76.090 | 72.269–73.252 |
| 257 | period + 188 | 62 | 60.078–66.686 | 71.986–74.297 | 70.389–76.721 |
| 257 | period + 188 | 63 | 60.231–77.208 | 75.490–83.304 | 71.471–76.721 |
| 263 | period + 186 | 61 | 57.538–68.007 | 71.061–75.804 | 72.222–81.614 |
| 263 | period + 186 | 62 | 61.025–65.751 | 72.013–78.042 | 72.829–76.076 |
| 263 | period + 186 | 63 | 59.891–68.100 | 77.453–80.205 | 69.693–79.618 |
| 263 | period + 188 | 61 | 59.642–62.365 | 72.367–74.912 | 70.711–78.434 |
| 263 | period + 188 | 62 | 59.347–60.317 | 72.444–75.045 | 70.106–74.252 |
| 263 | period + 188 | 63 | 59.610–68.129 | 69.766–81.444 | 69.271–72.040 |

Exact checks confirmed the four ties, the single rival match at row 186, the single true-period match at row 217, and both intended changed rows for every record. Tail rows were disjoint across the templates. The separate UBSan build agreed with affine replay at all caps, fields, and seeds on complete valid streams, a short valid first record, an invalid sum at the separating window, a partial header, and a partial body.

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Fresh processes alternated library load order across passes. Passes one through three and five were pinned to CPU 2. The fourth pass was pinned to CPU 0. The pooled ratio is the median of 15 paired baseline-to-candidate ratios across three seeds and 5 passes. Timing includes opening the file, hashing, membership, reads, framing, and replay. The host was a five-vCPU x86-64 KVM guest on an Intel Xeon Platinum 8573C with GCC 14.2.0 and Python 3.12.14.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `6efcdb7` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, later-separator, overlapping-period, tied-later-window, and masked-witness cases. The uncapped grid uses all earlier workloads.

| Read mode | First period | Second changed row | #178, µs | Conflicting-witness selection, µs | Throughput ratio |
| --- | ---: | --- | ---: | ---: | ---: |
| Uncapped | 257 | period + 186 | 61.516–63.213 | 27.031–28.518 | 2.226–2.279× |
| Uncapped | 257 | period + 188 | 60.805–62.561 | 26.630–28.112 | 2.244–2.283× |
| Uncapped | 263 | period + 186 | 61.802–62.329 | 26.927–27.344 | 2.254–2.277× |
| Uncapped | 263 | period + 188 | 59.976–61.739 | 26.940–28.015 | 2.215–2.256× |
| 12,378 bytes | 257 | period + 186 | 73.415–74.697 | 22.445–22.472 | 3.245–3.288× |
| 12,378 bytes | 257 | period + 188 | 73.347–75.934 | 22.203–22.739 | 3.297–3.328× |
| 12,378 bytes | 263 | period + 186 | 74.024–74.569 | 22.467–22.483 | 3.242–3.291× |
| 12,378 bytes | 263 | period + 188 | 73.099–74.299 | 22.314–22.833 | 3.216–3.293× |
| 18,558 bytes | 257 | period + 186 | 72.950–75.483 | 22.498–23.291 | 3.170–3.238× |
| 18,558 bytes | 257 | period + 188 | 72.773–73.933 | 22.365–22.779 | 3.193–3.230× |
| 18,558 bytes | 263 | period + 186 | 72.261–75.160 | 22.560–23.250 | 3.197–3.231× |
| 18,558 bytes | 263 | period + 188 | 72.942–74.995 | 22.755–23.068 | 3.200–3.243× |

All 36 target cells reached **2.215–3.328×** pooled throughput. The lowest pooled control was 0.963×. The lowest individual control median was 0.727×. Of 3,795 individual control medians, 93 fell below 0.95×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #178 |
| --- | ---: | ---: |
| Uncapped | 399 | 0.963× |
| 12,378 bytes | 180 | 0.972× |
| 18,558 bytes | 180 | 0.970× |

## Witness selection and complete proof

The later window can replace a unique first nomination with another uniquely supported period. When both windows agree on the first nomination, the verifier keeps it after one exact four-row comparison. A first-witness tie keeps the original preference. If the first witness has zero matches, the previous rescue applies. Zero or multiple later matches retain the first nomination when one exists and otherwise retain the original preference. The selected candidate still goes through complete seed and record verification.

The later window remains at seven eighths of the common overlap, row 217 in the 512-row target records. Each window considers at most seven long-period candidates from the existing bounded scan. The existing probe geometry and preference for a valid shorter recurrence are preserved. The first and later checks stay in the separate executable section with the tie selection.

The instrumented UBSan probe checked conflicts, absent and ambiguous later matches, agrees-with-first cases, valid shorter recurrences, rejected hints, the two retained periods, overlapping bytes, and short and partial pipe reads. It confirmed one full proof attempt per actual refill, unchanged staged bytes after rejection, and the original 24,720-byte staging array. Six sampled prior workloads across three seeds retained identical proof and staging counters. Previously tied records exercised the agreement fast path. In the three-pass interim pool, the 61-bit interleaved 97-row start control at the 18,558-byte cap fell to 0.938×. All three instrumented seeds for that control had identical counters and never entered witness selection. The final gate uses all five predeclared passes. All three full affine and UBSan suites and 53 unit tests passed. Run the exact suites with `--read-ahead --sanitize --checks-only --timing-chunk-cap CAP`.

## Next checkpoint

Keep the four initial windows tied and reverse the conflict so that the first witness supports the true period and the later one supports the rival. Test one additional exact comparison only on disagreement and preserve complete verification when it leaves the conflict unresolved.
