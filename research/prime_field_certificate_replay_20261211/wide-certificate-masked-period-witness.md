# Masked period witness

The `masked257` and `masked263` fixtures use distinct long templates in opposite first-template orders. The 16-record schedules keep the fixed phases from the tied-window fixtures. The two templates share the early six-row motif and have disjoint tail rows.

Both candidate periods match the four-row windows at rows four, twelve, 124, and 245. Each record replaces row zero and either `period + 186` or `period + 188` with valid ordinary rows. The second replacement breaks the match at the true period in the four-row witness starting at row 186. The other period also fails that witness. The separate four-row window starting at row 217 matches only at the true period.

The target grid has 36 cells across both orders, both changed-row patterns, 61–63-bit fields, and the uncapped, 12,378-byte, and 18,558-byte read modes. Seed timings use seeds 133–135. PR #177 supplies the independent baseline.

## Independent baseline

The unchanged PR #177 verifier and bindings at `a550992` were built separately with GCC 14.2.0. The read-ahead reader used reciprocal arithmetic, membership, exceptional-case reciprocals, tangent caching, and the segment row policy. Timings are microseconds per 16-record stream on warm files pinned to CPU 2. Each seed observation is the median of 15 groups of eight decisions. The table gives the ranges over the three seeds.

| First period | Second changed row | Bits | Uncapped | 12,378 bytes | 18,558 bytes |
| ---: | --- | ---: | ---: | ---: | ---: |
| 257 | period + 186 | 61 | 41.978–43.887 | 45.850–46.612 | 42.108–44.510 |
| 257 | period + 186 | 62 | 41.703–43.533 | 45.286–45.860 | 42.035–43.585 |
| 257 | period + 186 | 63 | 43.606–43.803 | 44.173–46.003 | 42.158–45.122 |
| 257 | period + 188 | 61 | 41.609–42.009 | 43.639–43.909 | 42.369–44.383 |
| 257 | period + 188 | 62 | 41.603–43.825 | 43.668–46.586 | 42.085–44.393 |
| 257 | period + 188 | 63 | 41.430–41.755 | 43.666–47.765 | 42.343–45.056 |
| 263 | period + 186 | 61 | 51.381–53.643 | 70.996–72.599 | 54.201–54.718 |
| 263 | period + 186 | 62 | 52.912–55.049 | 70.797–75.116 | 54.158–55.469 |
| 263 | period + 186 | 63 | 53.316–57.300 | 70.342–71.687 | 52.761–64.087 |
| 263 | period + 188 | 61 | 51.254–53.215 | 70.353–78.160 | 54.155–55.164 |
| 263 | period + 188 | 62 | 53.075–54.151 | 70.832–71.743 | 52.275–55.321 |
| 263 | period + 188 | 63 | 53.837–55.422 | 71.355–72.218 | 53.048–55.465 |

Exact checks confirmed the four ties, both failed witness comparisons, the unique match at row 217, and both intended changed rows for every record. Tail rows were disjoint across the templates. The separate UBSan build agreed with affine replay at all caps, fields, and seeds on complete valid streams, a short valid first record, an invalid sum at the separating window, a partial header, and a partial body.

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Fresh processes alternated library load order across passes. Passes one through three and five were pinned to CPU 2. The fourth pass was pinned to CPU 0. The pooled ratio is the median of 15 paired baseline-to-candidate ratios across three seeds and 5 passes. Timing includes opening the file, hashing, membership, reads, framing, and replay.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `a550992` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, later-separator, overlapping-period, and tied-later-window cases. The uncapped grid uses all earlier workloads.

| Read mode | First period | Second changed row | #177, µs | Rescue selection, µs | Throughput ratio |
| --- | ---: | --- | ---: | ---: | ---: |
| Uncapped | 257 | period + 186 | 43.246–44.101 | 26.952–27.187 | 1.609–1.630× |
| Uncapped | 257 | period + 188 | 44.144–44.264 | 26.960–27.309 | 1.599–1.620× |
| Uncapped | 263 | period + 186 | 52.506–54.013 | 26.902–27.446 | 1.938–2.013× |
| Uncapped | 263 | period + 188 | 54.134–54.366 | 27.026–27.484 | 1.982–2.002× |
| 12,378 bytes | 257 | period + 186 | 46.320–46.692 | 22.127–22.517 | 2.053–2.099× |
| 12,378 bytes | 257 | period + 188 | 45.715–46.351 | 22.059–22.265 | 2.044–2.094× |
| 12,378 bytes | 263 | period + 186 | 73.203–74.709 | 22.354–22.442 | 3.251–3.271× |
| 12,378 bytes | 263 | period + 188 | 72.579–73.523 | 22.213–22.287 | 3.244–3.306× |
| 18,558 bytes | 257 | period + 186 | 44.733–44.945 | 22.083–22.430 | 1.975–2.005× |
| 18,558 bytes | 257 | period + 188 | 44.070–45.568 | 22.121–22.396 | 1.986–2.005× |
| 18,558 bytes | 263 | period + 186 | 55.017–55.571 | 22.396–22.593 | 2.428–2.473× |
| 18,558 bytes | 263 | period + 188 | 54.864–55.373 | 22.159–22.470 | 2.447–2.470× |

All 36 target cells reached **1.599–3.306×** pooled throughput. The lowest pooled control was 0.981×. The lowest individual control median was 0.836×. Of 3,615 individual control medians, 25 fell below 0.95×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #177 |
| --- | ---: | ---: |
| Uncapped | 387 | 0.981× |
| 12,378 bytes | 168 | 0.984× |
| 18,558 bytes | 168 | 0.982× |

## Rescue selection and exact proof

The verifier makes the extra comparison only if every candidate that survived the existing late windows fails the first witness. A unique match or a tie at the first witness keeps its previous behavior. The rescue uses one more four-row window at seven eighths of the common overlap, which starts at row 217 in these 512-row records. The guard keeps the rescue and the final four-row window disjoint. A unique rescue match nominates one long period for the existing complete proof. With zero or multiple rescue matches, the reader retains the prior preference and exact fallback. Valid shorter recurrences keep precedence.

The first witness and rescue share the exact window comparison in the separate executable section. The linked read-ahead entry was at `0x53470` in both baseline and candidate builds on the stated toolchain. Six sampled prior control cells retained identical proof, staging, and first-witness counters over three seeds and had no rescue calls.

The instrumented UBSan probe checked both successful rescues and unresolved rescues, including zero and multiple final matches. It also checked valid shorter recurrences, rejected hints, the two retained periods, unchanged staged bytes after rejection, overlapping input, and partial pipe reads. Instrumentation confirmed one proof attempt per actual refill and the original 24,720-byte staging array. All three full affine and UBSan suites and 53 unit tests passed. Run the exact suites with `--read-ahead --sanitize --checks-only --timing-chunk-cap CAP`.

## Next checkpoint

Predeclare records whose first witness matches only the rival period because a valid changed row masks the true one. A separate window should still match the true period. Test how exact conflicting witnesses can nominate one candidate within the existing proof budget.
