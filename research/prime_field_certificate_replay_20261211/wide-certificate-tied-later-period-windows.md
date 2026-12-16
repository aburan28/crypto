# Ties at the later period windows

The `tie257` and `tie263` fixtures use the existing 16-record schedules with fixed phases and opposite first-template orders. The two templates share the six-row motif and have disjoint tail rows. Each record changes row zero and either `period + 17` or `period + 22`.

The early four-row windows at rows four and twelve match at distances 257 and 263. For each template, the fixture also copies the four rows at each of indices 124 and 245 to the positions reached by the other candidate period, modulo the true period. These copies are in the complete periodic seed. Both late windows then match at both distances. A separate four-row window at index 186 is in the disjoint tail and matches only at the true period.

The predeclared grid has 36 cells across both orders, both changed-row patterns, 61–63-bit fields, and the uncapped, 12,378-byte, and 18,558-byte modes. Seed timings use seeds 133–135. PR #176 supplies the independent baseline.

## Independent baseline

The unchanged PR #176 verifier and bindings at `521825f` were built separately with GCC 14.2.0. The read-ahead reader used reciprocal arithmetic, membership, exceptional-case reciprocals, tangent caching, and the segment row policy. Timings are microseconds per 16-record stream on warm files pinned to CPU 2. Each seed observation is the median of 15 groups of eight decisions. The table gives the ranges over the three seeds.

| First period | Second changed row | Bits | Uncapped | 12,378 bytes | 18,558 bytes |
| ---: | --- | ---: | ---: | ---: | ---: |
| 257 | period + 17 | 61 | 44.261–46.388 | 45.461–48.551 | 43.878–49.707 |
| 257 | period + 17 | 62 | 44.984–47.897 | 45.189–48.233 | 45.730–46.643 |
| 257 | period + 17 | 63 | 44.998–47.178 | 47.097–48.776 | 44.146–46.092 |
| 257 | period + 22 | 61 | 43.750–44.318 | 46.346–47.033 | 44.011–47.140 |
| 257 | period + 22 | 62 | 43.032–49.999 | 47.227–49.061 | 46.062–79.848 |
| 257 | period + 22 | 63 | 44.968–45.432 | 44.911–48.332 | 45.545–47.014 |
| 263 | period + 17 | 61 | 54.599–60.333 | 66.013–72.363 | 54.831–55.965 |
| 263 | period + 17 | 62 | 59.359–64.547 | 68.728–77.091 | 56.980–60.550 |
| 263 | period + 17 | 63 | 54.257–55.925 | 66.832–91.518 | 54.409–57.076 |
| 263 | period + 22 | 61 | 54.089–54.956 | 64.103–68.762 | 52.740–55.034 |
| 263 | period + 22 | 62 | 58.410–98.631 | 67.573–79.196 | 58.280–60.186 |
| 263 | period + 22 | 63 | 53.876–56.434 | 65.844–69.461 | 54.508–55.931 |

Exact checks confirmed all four tied windows and the separating window at row 186 for every record. They also confirmed both changed rows and disjoint tail rows. The separate UBSan build agreed with affine replay at all caps, fields, and seeds on complete valid streams, a short valid first record, an invalid sum at the separating window, a partial header, and a partial body.

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Fresh processes alternated library load order across passes. Passes one through three and five were pinned to CPU 2. The fourth pass was pinned to CPU 0. The pooled ratio is the median of 15 paired baseline-to-candidate ratios across three seeds and 5 passes. Timing includes opening the file, hashing, membership, reads, framing, and replay.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `521825f` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, later-separator, and overlapping-period cases. The uncapped grid uses all earlier workloads.

| Read mode | First period | Second changed row | #176, µs | Extra-witness selection, µs | Throughput ratio |
| --- | ---: | --- | ---: | ---: | ---: |
| Uncapped | 257 | period + 17 | 46.093–46.609 | 26.965–27.367 | 1.686–1.720× |
| Uncapped | 257 | period + 22 | 45.632–46.758 | 26.905–27.348 | 1.697–1.715× |
| Uncapped | 263 | period + 17 | 56.068–56.660 | 27.202–27.558 | 2.033–2.045× |
| Uncapped | 263 | period + 22 | 55.573–56.831 | 27.654–28.211 | 2.019–2.040× |
| 12,378 bytes | 257 | period + 17 | 48.024–48.538 | 21.934–22.157 | 2.158–2.183× |
| 12,378 bytes | 257 | period + 22 | 48.612–49.611 | 22.083–22.378 | 2.119–2.218× |
| 12,378 bytes | 263 | period + 17 | 68.149–69.534 | 21.998–22.441 | 3.083–3.088× |
| 12,378 bytes | 263 | period + 22 | 68.411–69.481 | 22.226–22.605 | 3.023–3.090× |
| 18,558 bytes | 257 | period + 17 | 46.104–47.386 | 22.404–22.835 | 2.049–2.089× |
| 18,558 bytes | 257 | period + 22 | 46.989–47.185 | 22.158–22.323 | 2.085–2.094× |
| 18,558 bytes | 263 | period + 17 | 56.505–57.149 | 22.530–22.894 | 2.517–2.531× |
| 18,558 bytes | 263 | period + 22 | 55.421–56.768 | 22.207–22.473 | 2.451–2.519× |

All 36 target cells reached **1.686–3.090×** pooled throughput. The lowest pooled control was 0.980×. The lowest individual control median was 0.905×. Of 3,435 individual control medians, 35 fell below 0.95×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #176 |
| --- | ---: | ---: |
| Uncapped | 375 | 0.980× |
| 12,378 bytes | 156 | 0.980× |
| 18,558 bytes | 156 | 0.981× |

## Candidate selection and exact proof

The extra witness runs only after at least two long candidates pass both existing late windows. It starts three quarters of the way through the common overlap. It compares four complete rows within that overlap, between the existing midpoint and end windows. At 512 rows that starts at row 186. Remaining candidates must also satisfy the previous late checks. A unique survivor nominates one period. If zero or multiple candidates match the new window, the reader retains the original preference for the existing proof and fallback. A shorter period with the previous late checks still takes precedence.

The nominated period uses the existing complete seed and record verification. The instrumented probe confirmed the 24,720-byte staging array, one proof attempt per actual refill, exact overlap handling, and preservation of staged bytes after rejection. It also confirmed exclusion of extra witness checks on former alias cases, selection after several rivals survive both previous late windows, and exact fallback when the extra witness fails to separate them. The pipe checks completed at every cap and field width. Six sampled prior control cells had identical proof and staging counters over three seeds and made no extra witness calls. The full affine and UBSan suites and 53 unit tests passed. Run the exact suites with `--read-ahead --sanitize --checks-only --timing-chunk-cap CAP`.

An early build moved the read-ahead entry address 272 bytes and slowed the uncapped unique control in repeated pilots. Placing the infrequent tie helper in its own executable section reduced the displacement to 48 bytes and restored the unique pilot control close to parity. That five-pass build reached 1.670–3.087× on the targets and bottomed out at 0.936× on the unrelated period-128 controls. Computing the window bounds inside the tie helper reduced its argument count and the read-ahead entry displacement to 32 bytes. The matched results above use that revision on the stated compiler and machine.

## Next checkpoint

Use synthetic records where a valid changed row masks the extra witness while the original windows still tie. Test a bounded rescue comparison when the current witness eliminates both candidates. Preserve exact fallback when that rescue also finds no unique survivor.
