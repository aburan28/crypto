# Longer evidence against a misleading short-window majority

Use 16-record streams with distinct templates at periods 257 and 263 and disjoint tails. The shared six-row motif makes the comparisons at rows four and twelve tie. The windows at rows 124, 245, 202, and 171 also tie. Row 186 supports only the true period. Changes at row zero and either `period + 217` or `period + 219` leave row 217 supporting only the rival.

The scan starts at rows 136, 148, and 160. The `wide136`, `wide148`, and `wide160` series preserve an eight-row true-period match at the named location. The other two locations copy four rows to the positions reached by the rival. Each of those locations then changes one valid row in the true period's copy, at the start of the window or two rows later. The rival's two four-row matches fail to extend to eight rows, so only the named location gives an exact eight-row match.

## Baseline and acceptance criteria

Build the verifier and bindings from PR #183 at `b026b1c` separately. Check both window lengths and every changed-row location before measuring. Compare complete, short, invalid, and truncated streams against affine replay and UBSan.

The 108 target cells cross three clean locations, both template orders, both changed-row patterns, 61–63-bit fields, and the uncapped, 12,378-byte, and 18,558-byte read modes. Use seeds 133–135. Each target must reach at least 1.25× pooled throughput and each earlier control must retain at least 95% of baseline throughput. Test a bounded extension of the exclusive votes only when the short tally favors the later nomination two to one. Preserve complete seed and record verification, one full proof attempt per actual refill, and the 24,720-byte staging array.

## Independent baseline

Built PR #183's verifier and bindings separately using GCC 14.2.0, read-ahead, the segment row policy, reciprocal arithmetic, point membership, exceptional-case reciprocals, and tangent caching. Timed warm files on CPU 2. Each seed observation is the median of 15 groups of eight decisions. The table gives seed ranges in microseconds per 16-record stream.

| Clean row | First period | Changed-row pattern | Bits | Uncapped | 12,378 bytes | 18,558 bytes |
| ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 136 | 257 | start | 61 | 57.523–59.847 | 70.116–73.094 | 68.739–72.956 |
| 136 | 257 | start | 62 | 59.621–61.217 | 67.486–72.556 | 67.878–69.362 |
| 136 | 257 | start | 63 | 59.522–62.431 | 69.156–75.493 | 68.046–75.660 |
| 136 | 257 | offset | 61 | 57.923–63.986 | 71.081–76.024 | 68.099–70.177 |
| 136 | 257 | offset | 62 | 59.103–62.323 | 70.332–75.940 | 67.631–73.019 |
| 136 | 257 | offset | 63 | 57.664–60.304 | 71.514–72.710 | 65.710–73.121 |
| 136 | 263 | start | 61 | 57.354–59.379 | 70.339–76.872 | 70.906–77.400 |
| 136 | 263 | start | 62 | 57.663–59.515 | 70.081–76.740 | 69.228–72.192 |
| 136 | 263 | start | 63 | 58.096–65.547 | 69.113–72.261 | 69.389–76.370 |
| 136 | 263 | offset | 61 | 57.726–61.205 | 69.121–73.245 | 69.914–70.915 |
| 136 | 263 | offset | 62 | 59.136–64.745 | 70.113–72.015 | 68.108–71.133 |
| 136 | 263 | offset | 63 | 61.614–64.787 | 70.292–71.095 | 68.451–73.587 |
| 148 | 257 | start | 61 | 57.579–61.453 | 70.390–73.026 | 71.486–76.843 |
| 148 | 257 | start | 62 | 59.102–59.571 | 69.472–72.879 | 67.736–74.017 |
| 148 | 257 | start | 63 | 59.300–62.196 | 70.073–72.314 | 68.488–72.531 |
| 148 | 257 | offset | 61 | 59.309–60.972 | 69.435–73.770 | 67.679–70.800 |
| 148 | 257 | offset | 62 | 58.898–67.670 | 69.135–75.661 | 67.737–69.101 |
| 148 | 257 | offset | 63 | 57.464–59.140 | 69.152–74.477 | 69.017–72.842 |
| 148 | 263 | start | 61 | 59.673–60.262 | 69.397–72.178 | 68.377–70.601 |
| 148 | 263 | start | 62 | 57.853–63.362 | 70.504–71.506 | 68.212–70.393 |
| 148 | 263 | start | 63 | 59.402–61.611 | 68.509–69.585 | 69.527–70.572 |
| 148 | 263 | offset | 61 | 57.368–65.273 | 70.374–71.283 | 67.783–72.302 |
| 148 | 263 | offset | 62 | 57.482–66.805 | 70.688–71.746 | 71.311–72.250 |
| 148 | 263 | offset | 63 | 59.278–64.540 | 69.654–71.960 | 70.329–72.333 |
| 160 | 257 | start | 61 | 57.731–61.701 | 71.753–73.859 | 68.872–71.655 |
| 160 | 257 | start | 62 | 59.272–59.579 | 68.845–70.180 | 68.149–72.149 |
| 160 | 257 | start | 63 | 57.618–60.000 | 69.332–70.009 | 70.422–72.265 |
| 160 | 257 | offset | 61 | 57.364–63.228 | 70.625–78.393 | 68.632–71.817 |
| 160 | 257 | offset | 62 | 57.387–59.468 | 70.160–71.253 | 68.610–69.831 |
| 160 | 257 | offset | 63 | 59.402–61.711 | 69.272–73.710 | 66.729–73.837 |
| 160 | 263 | start | 61 | 59.024–60.140 | 70.199–72.277 | 68.954–69.307 |
| 160 | 263 | start | 62 | 57.777–61.364 | 71.031–74.464 | 67.807–70.805 |
| 160 | 263 | start | 63 | 57.380–63.997 | 69.451–71.291 | 67.934–71.528 |
| 160 | 263 | offset | 61 | 57.256–59.528 | 69.517–72.529 | 68.446–71.745 |
| 160 | 263 | offset | 62 | 57.610–61.798 | 70.235–77.214 | 68.754–74.561 |
| 160 | 263 | offset | 63 | 57.537–68.010 | 72.520–77.768 | 69.233–71.821 |

The 108 cell medians ranged from 57.550 to 74.054 µs. Every record matched the four-row and eight-row geometry, the earlier comparisons, and all declared changed rows across all three fields and seeds. The two templates had disjoint tails. All 468 sampled prior fixture streams were identical to their PR #183 versions. The separate UBSan build agreed with affine replay at every cap on complete valid streams, a short valid first record, an invalid sum at the end of the eight-row match, a partial header, and a partial body.

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Fresh processes varied library load order across passes. Passes a, b, and c ran on CPU 2. Passes d and e ran on CPU 1 after the uncapped exact suite finished. The five-vCPU host had a four-CPU cgroup budget. The two capped exact suites shared CPU 3 while timing workers occupied their own pinned cores. The pooled ratio is the median of 15 paired baseline-to-candidate ratios across three seeds and 5 passes. Timing includes opening the file, hashing, membership, reads, framing, and replay. GCC 14.2.0 and Python 3.12.14 ran on an x86-64 KVM guest with an Intel Xeon Platinum 8573C.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `b026b1c` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, later-separator, overlapping-period, tied-later-window, masked-witness, misleading-first-witness, misleading-later-witness, unresolved-third-window, moving-witness, and misleading-scan cases. The uncapped grid uses all earlier workloads.

| Read mode | Clean row | First period | Changed-row pattern | #183, µs | Bounded extension, µs | Throughput ratio |
| --- | --- | ---: | --- | ---: | ---: | ---: |
| Uncapped | 136 | 257 | start | 108.939–110.020 | 45.638–46.187 | 2.370–2.396× |
| Uncapped | 136 | 257 | offset | 109.407–110.142 | 45.635–46.266 | 2.381–2.391× |
| Uncapped | 136 | 263 | start | 108.846–109.384 | 45.638–45.889 | 2.367–2.385× |
| Uncapped | 136 | 263 | offset | 108.990–110.188 | 45.646–46.067 | 2.365–2.390× |
| Uncapped | 148 | 257 | start | 108.901–109.798 | 45.518–45.897 | 2.381–2.388× |
| Uncapped | 148 | 257 | offset | 108.670–109.657 | 45.554–45.837 | 2.374–2.397× |
| Uncapped | 148 | 263 | start | 109.143–109.323 | 45.638–45.951 | 2.369–2.396× |
| Uncapped | 148 | 263 | offset | 108.607–109.549 | 45.419–46.010 | 2.369–2.390× |
| Uncapped | 160 | 257 | start | 108.598–109.767 | 45.512–45.926 | 2.377–2.391× |
| Uncapped | 160 | 257 | offset | 108.650–109.129 | 45.627–45.860 | 2.367–2.379× |
| Uncapped | 160 | 263 | start | 108.753–109.882 | 45.558–45.842 | 2.373–2.391× |
| Uncapped | 160 | 263 | offset | 108.639–109.718 | 45.487–45.755 | 2.385–2.389× |
| 12,378 bytes | 136 | 257 | start | 121.129–123.453 | 36.639–37.041 | 3.296–3.326× |
| 12,378 bytes | 136 | 257 | offset | 120.933–122.445 | 36.698–36.769 | 3.286–3.296× |
| 12,378 bytes | 136 | 263 | start | 121.325–122.631 | 36.704–36.922 | 3.298–3.338× |
| 12,378 bytes | 136 | 263 | offset | 121.486–122.101 | 36.645–36.808 | 3.303–3.303× |
| 12,378 bytes | 148 | 257 | start | 121.099–122.329 | 36.548–37.109 | 3.288–3.298× |
| 12,378 bytes | 148 | 257 | offset | 121.034–122.390 | 36.444–36.751 | 3.262–3.341× |
| 12,378 bytes | 148 | 263 | start | 121.627–121.796 | 36.559–36.826 | 3.303–3.315× |
| 12,378 bytes | 148 | 263 | offset | 121.806–122.064 | 36.654–36.886 | 3.291–3.301× |
| 12,378 bytes | 160 | 257 | start | 121.105–122.874 | 36.532–36.813 | 3.280–3.312× |
| 12,378 bytes | 160 | 257 | offset | 120.841–122.436 | 36.521–36.856 | 3.306–3.316× |
| 12,378 bytes | 160 | 263 | start | 121.379–122.767 | 36.711–37.082 | 3.299–3.306× |
| 12,378 bytes | 160 | 263 | offset | 121.164–122.207 | 36.675–36.757 | 3.292–3.325× |
| 18,558 bytes | 136 | 257 | start | 116.818–117.692 | 36.637–37.111 | 3.148–3.175× |
| 18,558 bytes | 136 | 257 | offset | 116.838–117.762 | 36.873–37.144 | 3.150–3.155× |
| 18,558 bytes | 136 | 263 | start | 117.117–117.534 | 36.987–37.186 | 3.151–3.160× |
| 18,558 bytes | 136 | 263 | offset | 117.424–117.904 | 36.898–37.003 | 3.151–3.166× |
| 18,558 bytes | 148 | 257 | start | 117.185–118.397 | 36.721–37.010 | 3.178–3.193× |
| 18,558 bytes | 148 | 257 | offset | 117.495–118.058 | 36.689–37.103 | 3.174–3.199× |
| 18,558 bytes | 148 | 263 | start | 116.933–117.504 | 36.708–36.985 | 3.142–3.190× |
| 18,558 bytes | 148 | 263 | offset | 116.909–117.630 | 36.802–37.148 | 3.148–3.171× |
| 18,558 bytes | 160 | 257 | start | 117.194–118.570 | 36.877–37.128 | 3.156–3.191× |
| 18,558 bytes | 160 | 257 | offset | 117.175–118.475 | 36.820–36.918 | 3.166–3.197× |
| 18,558 bytes | 160 | 263 | start | 117.205–117.928 | 36.910–37.179 | 3.162–3.170× |
| 18,558 bytes | 160 | 263 | offset | 117.301–117.867 | 37.029–37.062 | 3.138–3.179× |

All 108 target cells reached **2.365–3.341×** pooled throughput. The lowest pooled control was 0.954×. The lowest individual control median was 0.910×. Of 5,595 individual control medians, 17 fell below 0.95×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #183 |
| --- | ---: | ---: |
| Uncapped | 519 | 0.976× |
| 12,378 bytes | 300 | 0.965× |
| 18,558 bytes | 300 | 0.954× |

## Conditional extension and retained replay

The short scan records its tally and the positions of the earlier nomination's matches. Only a two-to-one tally for the later nomination with three exclusive votes can enter the extension. The guard checks that all extended windows end before the fourth witness. Each vote then checks the following four rows against its existing nominee. Only strictly more surviving votes for the earlier period change the nomination. A tie, an empty tally, or an unavailable interval keeps the previous choice.

The extension-only pilot identified the correct period but reached only 1.014–1.090× on the uncapped targets. A record's first period can prove its own recurrence with four changed rows. Against a seed retained from a different record, the first occurrence of row zero can also differ, making five differences. All 216 matched template pairs had exactly four differences within one record and five across records. Aligned long-period replay in the repartitioned continuation now checks up to five changed rows exactly. The full seed proof still checks at most four, and the staging array is still 24,720 bytes.

The instrumented checks covered all 384 combinations of the three short matches across both orders and three widths, with exactly 18 eligible extensions. A further 48 suffix patterns covered complete, tied, absent, and misleading extended evidence. The 18 valid five-row replay streams passed. All 18 streams with an invalid sum in the fifth changed row were rejected. Rejected seed proofs preserved staged bytes and cursors. The probe also checked one complete seed proof attempt per refill, both retained templates, overlapping unread bytes, valid shorter recurrences, and short and partial pipe reads.

All 1,296 sampled prior streams matched PR #183's proof, staging, and short-window counters. None entered the extension or used the fifth sparse change. Twelve follow-up samples from weak interim control cells also kept the baseline's exact-path counters.

A negative fixture's suffix edit initially affected a neighboring short vote. The fixed fixture edits one suffix row and explicitly restores the fourth-window tie where the shifted suffix touches it. The full affine and UBSan suites passed at all three caps, and the final negative-fixture version was also exercised against the packed and stream verifiers with UBSan at caps 0, 37, 12378, and 18558. All 53 unit tests passed. Reproduce the full checks with `--read-ahead --sanitize --checks-only --timing-chunk-cap CAP`.

## Next checkpoint

Keep the four-row majority misleading and let exactly one rival match survive the eight-row extension, tying the true extended match. Test one bounded continuation per surviving vote before the same exact proof.
