# Rotating templates with repeated separator rows

PR #173 uses row six to distinguish a phase after the three early pairs repeat. The fixtures here repeat row six as part of the anchor and give each occurrence a distinct neighboring row at index seven.

The two templates share period 257 or 263 and start with 32 eight-row blocks. Each block contains the same seven anchor rows followed by one unique neighbor. The two templates have disjoint neighbors and suffixes. The 16-record schedule uses A,A,A,B twice and then A,B four times. Record `i` rotates by `8 * (31 * i % 32)`. The second record's valid phase is 248 and follows 31 matching seven-row anchors. The two variants change row 15 and either `period + 15` or `period + 17`.

## Independent baseline

A separate build of the PR #173 reader at `58d7d62` used GCC 14.2.0 and CPython 3.12.14. Each observation was the median of 15 groups of eight decisions on warm files on CPU 2. The table gives ranges in microseconds per stream across seeds 133–135.

| Period | Other changed row | Bits | Uncapped | 12,378 bytes | 18,558 bytes |
| --- | --- | ---: | ---: | ---: | ---: |
| 257 | period + 17 | 61 | 42.093–52.339 | 45.934–67.851 | 42.194–55.868 |
| 257 | period + 17 | 62 | 40.334–43.640 | 44.730–53.440 | 41.603–49.671 |
| 257 | period + 17 | 63 | 39.964–46.630 | 43.767–49.890 | 41.303–44.065 |
| 257 | period + 15 | 61 | 42.525–44.565 | 46.323–50.031 | 44.621–51.687 |
| 257 | period + 15 | 62 | 40.276–43.238 | 44.621–45.527 | 43.660–51.199 |
| 257 | period + 15 | 63 | 39.818–42.930 | 44.620–51.838 | 41.307–43.205 |
| 263 | period + 17 | 61 | 45.686–54.205 | 48.588–64.930 | 42.898–52.626 |
| 263 | period + 17 | 62 | 44.658–46.238 | 44.383–49.761 | 42.386–48.638 |
| 263 | period + 17 | 63 | 43.123–45.284 | 43.877–46.577 | 42.491–45.157 |
| 263 | period + 15 | 61 | 45.301–48.032 | 46.608–56.630 | 48.055–48.609 |
| 263 | period + 15 | 62 | 44.836–48.847 | 44.023–46.488 | 42.547–47.852 |
| 263 | period + 15 | 63 | 43.092–45.788 | 46.359–48.190 | 42.622–45.288 |

The separate UBSan build agreed with affine replay on complete and short valid streams, an invalid sum, a partial header, and a partial body at all caps and field widths. The verifier sources at fixture checkpoint `f4ac3db` are identical to `58d7d62`. Run `wide-certificate-streaming.py` with `--read-ahead --timing-chunk-cap CAP` and select `neighbor257-*` and `neighbor263-*` to reproduce these workloads.

## Matched verification results

The matched run alternated binaries within each of 15 groups of 24 decisions per observation. The source at `58d7d62` and the candidate used the same flags and warm files on CPU 2. The independent builds alternated library load order across passes. One pooled field and workload cell contains 15 paired observations across three seeds and five passes in separate processes. Each timing includes open, hashing, membership, framing, reads, and replay.

| Read mode | Shared period | Changed rows | #173, µs | Neighbor-pair recovery, µs | Throughput ratio |
| --- | ---: | --- | ---: | ---: | ---: |
| Uncapped | 257 | 15 and period + 15 | 43.056–45.048 | 26.007–27.109 | 1.631–1.670× |
| Uncapped | 257 | 15 and period + 17 | 43.904–44.291 | 26.094–26.748 | 1.660–1.703× |
| Uncapped | 263 | 15 and period + 15 | 45.792–47.742 | 26.325–27.469 | 1.725–1.820× |
| Uncapped | 263 | 15 and period + 17 | 47.305–47.745 | 26.425–28.114 | 1.752–1.784× |
| 12,378 bytes | 257 | 15 and period + 15 | 46.688–46.955 | 25.656–25.898 | 1.824–1.845× |
| 12,378 bytes | 257 | 15 and period + 17 | 46.411–47.733 | 26.083–27.429 | 1.798–1.833× |
| 12,378 bytes | 263 | 15 and period + 15 | 47.750–48.754 | 25.549–26.582 | 1.835–1.887× |
| 12,378 bytes | 263 | 15 and period + 17 | 47.367–49.695 | 26.244–27.188 | 1.831–1.853× |
| 18,558 bytes | 257 | 15 and period + 15 | 44.861–45.753 | 25.262–25.709 | 1.755–1.774× |
| 18,558 bytes | 257 | 15 and period + 17 | 45.359–46.059 | 25.199–25.515 | 1.775–1.814× |
| 18,558 bytes | 263 | 15 and period + 15 | 45.834–47.010 | 25.897–26.099 | 1.774–1.796× |
| 18,558 bytes | 263 | 15 and period + 17 | 46.255–46.851 | 25.878–27.102 | 1.738–1.803× |

All 36 target cells reached **1.631–1.887×** pooled throughput against PR #173. Each pooled ratio is the median of paired baseline-to-candidate, per-batch timings. The lowest individual control median was 0.750×. Individual control medians below 0.95× totaled 82.

| Control suite | Field and workload cells | Lowest pooled ratio vs. #173 |
| --- | ---: | ---: |
| Uncapped workloads | 327 | 0.960× |
| 12,378-byte capped controls | 108 | 0.961× |
| 18,558-byte capped controls | 108 | 0.958× |

## Search bounds and exact verification

The cold retry examines the separator and its neighbor as an exact two-row pair. A match at the failed phase rules out a different unique match. Otherwise the retry scans at most one retained period, filters on a word of the separator, and compares the entire pair across the period boundary when necessary. A unique match can nominate one different phase. The reader still makes at most two sparse proof attempts per retained slot.

Same-period admission checks the leading pair, the pair at row four, and the separator. It tests the first such phase directly. After the first unsuccessful full comparison, later candidates must also match the neighboring row before spending another full comparison. The reader declines an exact duplicate or exhaustion of 32 unresolved comparisons. The 24,720-byte staging array holds the retained templates and unread input. Each actual refill allows one discovery attempt, and a new template enters a slot only after the complete seed and record proofs pass.

The initial version compared the final pair on every candidate. The repeated-row controls showed a slowdown even though the instrumented proof and retained-hit counts were the same. The measured revision introduces the neighbor check only after the first plausible seed rotation and filters replay on the separator before comparing the pair.

The instrumented UBSan probe recovered phase 248 and exercised both retained slots. It also tested the pair with one row on either side of the period boundary, equal phases, ambiguous neighbors, and both outcomes at full comparison 32. A duplicate was declined at the limit, and a distinct seed that exhausted the limit left both slots and unread bytes intact. Rejected hints, invalid sums, short records, and partial pipe reads agreed with the affine oracle. All 53 unit tests and all three full affine and UBSan suites passed. Run the full checks with `--read-ahead --sanitize --checks-only --timing-chunk-cap CAP`.

## Next checkpoint

The neighboring row can itself be shared by multiple phase candidates. Test how a later disjoint row can distinguish those candidates within the existing proof budget, with exact fallback when the later rows are also ambiguous.
