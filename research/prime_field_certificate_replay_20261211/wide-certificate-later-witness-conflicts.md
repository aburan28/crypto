# A misleading later period witness

The `reverse257` and `reverse263` fixtures use distinct long templates at periods 257 and 263, with both first-template orders. Each stream has 16 records with the fixed phases and the shared early six-row motif. Tail rows are disjoint across the templates.

Both periods match the four-row windows starting at rows four, twelve, 124, and 245. Row 186 matches only the true period. The fixture copies the four-row seed window starting at row 217 to the positions reached by the rival period. Each record changes row zero and either `period + 217` or `period + 219` to valid rows. This breaks the true period's match at row 217 while preserving the rival's match. The independent four-row window starts at 13/16 of the common overlap, row 202. The initial row 233 check landed in a repeated motif for one template and failed before collecting any timings.

## Baseline and acceptance criteria

Use the exact replay verifier and bindings from PR #179 at `08bbc40` as the independent baseline. Confirm the window matches on every record before measuring. Check valid streams, a short record, a wrong sum at the independent window, a partial header, and a partial body against affine replay and UBSan.

The 36 target cells cross both template orders, both changed rows, 61–63-bit fields, and the uncapped, 12,378-byte, and 18,558-byte modes. Use seeds 133–135. Measure at least 1.25× pooled throughput in each target cell and at most 5% pooled loss on earlier controls. Keep complete seed and record verification, one discovery attempt per actual refill, and the 24,720-byte staging array. Test the extra window only when the two witnesses nominate different periods.

## Independent baseline

Built the verifier and bindings from PR #179 separately using GCC 14.2.0 and the segment row policy, reciprocal arithmetic, membership, exceptional-case reciprocals, tangent caching, and read-ahead. The benchmark used warm files on CPU 2. Each seed observation is the median of 15 groups of eight decisions. The table gives the seed ranges in microseconds per 16-record stream.

| First period | Second changed row | Bits | Uncapped | 12,378 bytes | 18,558 bytes |
| ---: | --- | ---: | ---: | ---: | ---: |
| 257 | period + 217 | 61 | 58.714–67.622 | 74.577–76.864 | 77.349–80.633 |
| 257 | period + 217 | 62 | 66.033–71.613 | 74.153–83.779 | 67.712–82.958 |
| 257 | period + 217 | 63 | 62.893–72.897 | 74.882–81.572 | 70.954–73.213 |
| 257 | period + 219 | 61 | 65.028–70.472 | 74.881–89.640 | 72.132–88.410 |
| 257 | period + 219 | 62 | 57.754–62.381 | 75.271–76.576 | 72.552–77.836 |
| 257 | period + 219 | 63 | 60.998–65.577 | 72.285–80.046 | 72.098–79.704 |
| 263 | period + 217 | 61 | 59.546–70.868 | 69.286–84.891 | 71.354–81.322 |
| 263 | period + 217 | 62 | 59.703–69.586 | 71.868–84.598 | 69.684–93.583 |
| 263 | period + 217 | 63 | 60.431–65.657 | 72.051–81.468 | 75.319–77.000 |
| 263 | period + 219 | 61 | 60.314–69.508 | 70.435–82.374 | 71.409–82.670 |
| 263 | period + 219 | 62 | 60.082–61.175 | 68.603–84.753 | 68.535–76.011 |
| 263 | period + 219 | 63 | 58.343–69.217 | 78.846–84.388 | 73.279–86.791 |

The 36 cell medians ranged from 60.940 to 83.790 µs. Both builds confirmed the window geometry and the two intended changed rows on every record. The separate UBSan build agreed with affine replay for all caps, seeds, and fields on the complete valid stream, the short valid first record, an invalid sum at the independent window, a partial header, and a partial body.

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Fresh processes varied library load order across passes. The five controlled passes used CPU 2 for b, c, and e and CPU 1 for f and g. The two early overlapping passes, a and d, used CPUs 2 and 1 respectively. The pooled ratio is the median of 15 paired baseline-to-candidate ratios across three seeds and 5 passes. Timing includes opening the file, hashing, membership, reads, framing, and replay. GCC 14.2.0 and Python 3.12.14 ran on an x86-64 KVM guest with an Intel Xeon Platinum 8573C.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `08bbc40` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, later-separator, overlapping-period, tied-later-window, masked-witness, and misleading-first-witness cases. The uncapped grid uses all earlier workloads.

| Read mode | First period | Second changed row | #179, µs | Additional-window selection, µs | Throughput ratio |
| --- | ---: | --- | ---: | ---: | ---: |
| Uncapped | 257 | period + 217 | 65.493–73.565 | 29.613–30.543 | 2.315–2.393× |
| Uncapped | 257 | period + 219 | 64.511–71.908 | 29.862–31.712 | 2.267–2.344× |
| Uncapped | 263 | period + 217 | 64.258–72.844 | 29.146–31.895 | 2.369–2.392× |
| Uncapped | 263 | period + 219 | 64.896–67.547 | 29.226–31.941 | 2.274–2.317× |
| 12,378 bytes | 257 | period + 217 | 78.351–84.066 | 24.224–25.737 | 3.254–3.433× |
| 12,378 bytes | 257 | period + 219 | 80.574–95.294 | 24.434–25.862 | 3.276–3.366× |
| 12,378 bytes | 263 | period + 217 | 78.880–85.614 | 24.516–26.301 | 3.242–3.455× |
| 12,378 bytes | 263 | period + 219 | 80.500–85.328 | 24.539–28.359 | 3.300–3.418× |
| 18,558 bytes | 257 | period + 217 | 78.197–83.049 | 24.523–27.244 | 3.243–3.273× |
| 18,558 bytes | 257 | period + 219 | 78.477–86.192 | 24.086–24.790 | 3.247–3.345× |
| 18,558 bytes | 263 | period + 217 | 77.439–82.814 | 24.802–26.725 | 3.266–3.320× |
| 18,558 bytes | 263 | period + 219 | 76.583–84.627 | 24.579–26.165 | 3.270–3.284× |

All 36 target cells reached **2.267–3.455×** pooled throughput. The lowest pooled control was 0.957×. The lowest individual control median was 0.786×. Of 3,975 individual control medians, 183 fell below 0.95×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #179 |
| --- | ---: | ---: |
| Uncapped | 411 | 0.957× |
| 12,378 bytes | 192 | 0.966× |
| 18,558 bytes | 192 | 0.969× |

## Exact disagreement check

A unique first nomination that also matches the later window still returns immediately. An absent first nomination follows the existing later-window rescue. When two different periods are nominated, the verifier compares them directly at 13/16 of their common overlap. The earlier nomination replaces the later one only when the earlier period matches and the later period does not. A tie, no match, or an unavailable disjoint window keeps the previous selection.

This comparison changes the candidate presented to the existing full proof. It adds no candidate enumeration, seed slot, or bytes to the staging array. Complete proof and record verification remain authoritative.

Instrumented UBSan replay at all three widths checked unique, tied, absent, and later-only independent evidence, the shorter recurrence, both retained templates, rejected hints, overlapping bytes, and short and partial pipe reads. It confirmed one full proof attempt per actual refill, unchanged staged bytes after rejection, and the original 24,720-byte staging array. All 324 sampled prior streams matched PR #179's proof, staging, and first two witness counters. The extra window ran on all 108 previous conflicting-witness streams and on none of the 216 tied or masked controls.

Eight weak interim control cells, sampled at all three seeds, had identical counters and never entered the extra comparison. The matched libraries had byte-identical ordinary `.text` and the same verifier entry address. The host exposed five vCPUs and a four-CPU cgroup budget. The two overlapping timing passes shared that budget with the exact suites, and the aggregate throttling counter rose during that interval.

The three full affine and UBSan suites and 53 unit tests passed. Reproduce the exact suites using `--read-ahead --sanitize --checks-only --timing-chunk-cap CAP` with each cap specified in the table.

## Sensitivity to the timing environment

| Timing pool | Target throughput range | Lowest pooled control |
| --- | ---: | ---: |
| Original five complete passes | 2.274–3.589× | 0.954× |
| Five passes within the CPU budget | 2.267–3.455× | 0.957× |
| All seven complete passes | 2.350–3.463× | 0.971× |

The host throttled while the two original timing passes overlapped three exact suites. The two complete supplemental passes were committed to before the original full grid finished. The five-pass controlled result replaces those two overlapping passes with the supplemental passes. The all-seven pool retains every observation.

## Next checkpoint

Make the independent window at row 202 ambiguous or absent while the first two witnesses still nominate distinct periods. Predeclare both cases at both template orders and verify a separate exact window before comparing a bounded conditional refinement against this verifier.
