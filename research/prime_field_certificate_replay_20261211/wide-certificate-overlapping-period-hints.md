# Overlapping long-period hints

The two 16-record schedules begin with periods 257 and 263 in opposite orders. In each schedule, the first template is A and the second is B. The schedule uses A,A,A,B twice, then A,B four times.

Each template begins with 16 copies of the same six-row motif. The remaining ordinary rows are disjoint across templates. A has fixed phase 18 and B has fixed phase 36. Each record changes row zero and either `period + 17` or `period + 22`, using disjoint replacement rows. Rows are numbered from zero.

The four-row windows at indices four and twelve match at both candidate distances on every record. The exact row at index 112 matches its repeat at the true period. The other candidate lands on a distinct row in the tail. The fixed phases isolate candidate period selection from the phase-recovery cases in PR #175.

The matched target grid has 36 cells across two orders, two changed-row patterns, three field widths, and the uncapped, 12,378-byte, and 18,558-byte modes. Seed timings use seeds 133–135. The baseline uses the unchanged reader from PR #175.

## Independent baseline

The verifier and bindings from PR #175 at `dbf89a9` were built separately using GCC 14.2.0. The final read-ahead reader used reciprocal arithmetic, membership, exceptional-case reciprocals, tangent caching, and the segment row policy. The table gives microseconds per 16-record stream on warm files pinned to CPU 2, as ranges across the three seeds. Each seed observation is the median of 15 groups of eight decisions.

| First period | Second changed row | Bits | Uncapped | 12,378 bytes | 18,558 bytes |
| ---: | --- | ---: | ---: | ---: | ---: |
| 257 | period + 17 | 61 | 41.337–48.114 | 45.242–49.142 | 42.301–50.541 |
| 257 | period + 17 | 62 | 41.388–50.570 | 42.922–53.014 | 42.500–49.722 |
| 257 | period + 17 | 63 | 49.878–55.282 | 47.537–59.924 | 44.738–52.425 |
| 257 | period + 22 | 61 | 43.711–45.053 | 42.991–47.914 | 41.685–43.571 |
| 257 | period + 22 | 62 | 41.300–50.627 | 43.487–49.069 | 41.444–46.293 |
| 257 | period + 22 | 63 | 44.408–47.787 | 45.015–46.220 | 43.403–49.831 |
| 263 | period + 17 | 61 | 53.332–57.024 | 65.385–75.452 | 50.226–52.470 |
| 263 | period + 17 | 62 | 50.860–55.563 | 65.908–74.592 | 51.730–58.018 |
| 263 | period + 17 | 63 | 59.848–62.999 | 64.289–76.382 | 50.355–56.214 |
| 263 | period + 22 | 61 | 52.751–63.098 | 69.745–78.121 | 56.495–65.374 |
| 263 | period + 22 | 62 | 56.278–68.017 | 66.483–70.448 | 52.715–56.057 |
| 263 | period + 22 | 63 | 51.704–54.924 | 69.258–72.285 | 50.410–59.136 |

For every record, exact fixture checks confirmed both early matches, the unique tail witness at row 112, the two intended changed rows, and disjoint tail rows. Across all seeds, fields, and caps, the separate UBSan build agreed with affine replay on complete valid streams, a short valid first record, an invalid sum at the tail witness, a partial header, and a partial body.

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Fresh processes alternated library load order across passes. Passes one through three and five were pinned to CPU 2. The fourth pass was pinned to CPU 0. The pooled ratio is the median of 15 paired baseline-to-candidate ratios across three seeds and 5 passes. Timing includes opening the file, hashing, membership, reads, framing, and replay.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `dbf89a9` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, and later-separator cases. The uncapped grid uses all earlier workloads.

| Read mode | First period | Second changed row | #175, µs | Later-window selection, µs | Throughput ratio |
| --- | ---: | --- | ---: | ---: | ---: |
| Uncapped | 257 | period + 17 | 43.553–44.981 | 26.815–27.451 | 1.603–1.628× |
| Uncapped | 257 | period + 22 | 43.151–44.029 | 27.172–27.497 | 1.583–1.595× |
| Uncapped | 263 | period + 17 | 53.195–54.587 | 27.415–27.527 | 1.959–1.983× |
| Uncapped | 263 | period + 22 | 53.501–54.526 | 26.988–27.055 | 1.968–2.008× |
| 12,378 bytes | 257 | period + 17 | 45.200–46.137 | 21.709–21.829 | 2.056–2.118× |
| 12,378 bytes | 257 | period + 22 | 45.738–45.945 | 21.753–21.907 | 2.080–2.092× |
| 12,378 bytes | 263 | period + 17 | 67.311–67.723 | 21.898–22.224 | 3.043–3.087× |
| 12,378 bytes | 263 | period + 22 | 67.300–68.399 | 21.962–22.256 | 3.037–3.111× |
| 18,558 bytes | 257 | period + 17 | 43.440–44.243 | 21.879–22.088 | 1.964–1.993× |
| 18,558 bytes | 257 | period + 22 | 43.834–44.026 | 21.883–21.918 | 1.958–2.010× |
| 18,558 bytes | 263 | period + 17 | 52.223–53.019 | 22.050–22.196 | 2.379–2.430× |
| 18,558 bytes | 263 | period + 22 | 52.373–53.053 | 22.024–22.148 | 2.357–2.400× |

All 36 target cells reached **1.583–3.111×** pooled throughput. The lowest pooled control was 0.963×. The lowest individual control median was 0.906×. Of 3,255 individual control medians, 50 fell below 0.95×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #175 |
| --- | ---: | ---: |
| Uncapped | 363 | 0.963× |
| 12,378 bytes | 144 | 0.974× |
| 18,558 bytes | 144 | 0.967× |

## Candidate selection and exact proof

The entry reader runs its existing scan for a four-row recurrence at row four. The entry checks for a competing candidate only after the scan finds a period below the maximum of 263. A first nomination of 263 proceeds directly to the existing proof routine. Refresh can also compare a competing period when its ordinary short hint and the held long period both match early windows. Any second candidate must match a complete four-row window before the reader samples the later windows.

At most seven long strides are possible. The two later four-row windows start halfway through and at the end of their common overlap. A candidate must match both windows to win. On the 512-row fixtures the windows start at rows 124 and 245. In refresh, an ordinary short hint that matches both later windows keeps priority. A tie, unavailable windows, or zero matching candidates preserves the incoming preference. One selected period reaches the existing proof routine, and acceptance still requires the complete seed and record verification. The staging array is 24,720 bytes, with one discovery attempt per actual refill.

The focused instrumented UBSan run confirmed both selected periods and retained slots, bounded selection on short records, preservation of a period-128 recurrence, exact fallback when later windows tie, and no second proof on a refill. Rejected proofs kept the unread bytes, retained template bytes, and cursors intact. Uncapped and 18,558-byte reads exercised overlapping unread input. Pipe writes with short chunks exercised complete and truncated framing at every cap and field width. The full affine and UBSan suites passed in all three read modes. The baseline and candidate installed the same number of templates on six sampled prior controls over three seeds. All 53 unit tests passed. Run the exact checks with `--read-ahead --sanitize --checks-only --timing-chunk-cap CAP`.

The earlier wrapper revision (`11fa86f`) reached 1.589–3.059× across the targets in the original five-pass pool. Two complete additional passes retained the same weakest pooled control at 0.945×. The measured final revision places candidate selection before the direct proof call and skips it when the original scan has already exhausted the allowable range.

## Next checkpoint

Use synthetic records where both candidates also agree at the midpoint and end windows. Test whether one additional bounded comparison recovers an unambiguous candidate while still falling back exactly when that evidence also ties.
