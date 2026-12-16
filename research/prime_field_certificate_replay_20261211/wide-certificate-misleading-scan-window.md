# A misleading period in one scan window

The fixtures contain 16 records with distinct recurrent templates at periods 257 and 263. They share the early six-row motif and have disjoint tails. The original comparisons at rows four, twelve, 124, and 245 tie. Row 186 supports only the true period and row 217 supports only the rival. Rows 202 and 171 both tie.

The scan covers rows 136, 148, and 160. The `vote136`, `vote148`, and `vote160` series select one of those locations. The fixture copies that seed window to the positions reached by the rival, then changes the true period's copy at the selected row or two rows later. The selected window supports only the rival. The other two scan windows each support only the true period. Each record also retains the valid changes at row zero and either `period + 217` or `period + 219`.

## Baseline and acceptance criteria

Use a separately built verifier and bindings from PR #182 at `c3e60ea`. Check every window and changed row across all records before measuring. Verify valid, short, invalid, and truncated inputs against affine replay and UBSan.

The 108 target cells cross three misleading locations, both first-template orders, both changed-row patterns, 61–63-bit fields, and the uncapped, 12,378-byte, and 18,558-byte read modes. Use seeds 133–135. Require at least 1.25× pooled throughput in every target and at least 95% of baseline throughput on every previous control. Evaluate exact tallying within the same three-window scan budget, preserve the prior choice when the exclusive matches tie or are absent, and preserve complete seed and record verification, one full proof attempt per actual refill, and the 24,720-byte staging array.

## Independent baseline

Built PR #182's verifier and bindings independently using GCC 14.2.0, read-ahead, the segment row policy, reciprocal arithmetic, point membership, exceptional-case reciprocals, and tangent caching. Timed warm files on CPU 2. Each seed observation is the median of 15 groups of eight decisions. The table gives seed ranges in microseconds per 16-record stream.

| Misleading row | First period | Changed-row pattern | Bits | Uncapped | 12,378 bytes | 18,558 bytes |
| ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 136 | 257 | start | 61 | 60.251–65.538 | 74.664–75.176 | 68.788–72.920 |
| 136 | 257 | start | 62 | 59.758–65.396 | 70.552–76.261 | 69.838–71.067 |
| 136 | 257 | start | 63 | 62.580–65.496 | 70.784–74.756 | 68.384–72.105 |
| 136 | 257 | offset | 61 | 59.328–68.491 | 71.658–88.073 | 68.795–83.784 |
| 136 | 257 | offset | 62 | 58.450–62.783 | 69.628–75.258 | 72.131–77.533 |
| 136 | 257 | offset | 63 | 57.623–60.221 | 68.991–73.059 | 71.364–72.349 |
| 136 | 263 | start | 61 | 57.498–59.835 | 71.905–73.751 | 69.429–72.455 |
| 136 | 263 | start | 62 | 58.015–62.327 | 70.211–74.279 | 68.878–73.304 |
| 136 | 263 | start | 63 | 57.463–61.786 | 71.794–73.396 | 68.893–71.197 |
| 136 | 263 | offset | 61 | 57.455–62.863 | 72.145–72.523 | 72.558–78.812 |
| 136 | 263 | offset | 62 | 57.501–60.255 | 71.404–78.276 | 70.076–76.597 |
| 136 | 263 | offset | 63 | 57.633–63.122 | 71.424–72.726 | 69.179–74.440 |
| 148 | 257 | start | 61 | 57.516–65.255 | 69.496–71.723 | 70.221–72.287 |
| 148 | 257 | start | 62 | 57.909–60.580 | 70.272–77.510 | 70.387–73.783 |
| 148 | 257 | start | 63 | 57.690–59.916 | 71.233–71.468 | 71.826–73.286 |
| 148 | 257 | offset | 61 | 59.791–63.516 | 69.736–79.846 | 68.553–73.942 |
| 148 | 257 | offset | 62 | 59.257–62.861 | 70.239–76.243 | 69.041–71.953 |
| 148 | 257 | offset | 63 | 59.278–62.069 | 70.961–74.805 | 69.902–73.859 |
| 148 | 263 | start | 61 | 57.623–64.298 | 69.802–75.014 | 68.921–71.632 |
| 148 | 263 | start | 62 | 57.909–60.080 | 71.415–71.756 | 69.278–72.849 |
| 148 | 263 | start | 63 | 61.596–66.922 | 70.477–77.730 | 73.502–77.160 |
| 148 | 263 | offset | 61 | 57.392–63.477 | 69.825–74.353 | 68.852–71.524 |
| 148 | 263 | offset | 62 | 63.584–65.413 | 71.262–76.147 | 69.211–74.551 |
| 148 | 263 | offset | 63 | 57.652–60.353 | 70.912–73.663 | 72.186–72.863 |
| 160 | 257 | start | 61 | 60.044–64.674 | 71.987–74.581 | 70.861–76.041 |
| 160 | 257 | start | 62 | 59.639–70.271 | 71.780–77.168 | 71.089–75.685 |
| 160 | 257 | start | 63 | 59.786–60.550 | 70.510–73.915 | 71.980–75.352 |
| 160 | 257 | offset | 61 | 59.172–60.440 | 72.787–75.447 | 70.054–72.652 |
| 160 | 257 | offset | 62 | 59.778–62.907 | 70.443–74.714 | 68.196–73.359 |
| 160 | 257 | offset | 63 | 59.816–61.115 | 74.216–78.540 | 70.444–74.522 |
| 160 | 263 | start | 61 | 57.474–59.597 | 69.445–77.397 | 69.841–71.991 |
| 160 | 263 | start | 62 | 59.556–60.019 | 72.102–76.348 | 68.972–70.279 |
| 160 | 263 | start | 63 | 59.470–62.325 | 70.284–72.272 | 69.228–76.253 |
| 160 | 263 | offset | 61 | 57.264–59.931 | 70.348–72.505 | 68.044–73.555 |
| 160 | 263 | offset | 62 | 59.654–65.056 | 71.894–80.355 | 71.830–73.188 |
| 160 | 263 | offset | 63 | 59.526–59.629 | 68.934–72.086 | 69.063–71.211 |

The 108 cell medians ranged from 57.461 to 77.015 µs. The exact checks confirmed two true-only scan windows and one rival-only window on every record. The declared earlier comparisons, three changed rows, and disjoint template tails also held across all widths and seeds. The separate UBSan build agreed with affine replay at every cap on complete valid streams, a short valid record, an invalid sum at the misleading location, a partial header, and a partial body.

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Fresh processes varied library load order across passes. Passes a, b, and c ran on CPU 2. Passes d and e ran on CPU 1 after the uncapped exact suite finished. The five-vCPU host had a four-CPU cgroup budget. The two capped exact suites shared one core while both timing series were active, and the capped suites returned to separate cores after pass c. The pooled ratio is the median of 15 paired baseline-to-candidate ratios across three seeds and 5 passes. Timing includes opening the file, hashing, membership, reads, framing, and replay. GCC 14.2.0 and Python 3.12.14 ran on an x86-64 KVM guest with an Intel Xeon Platinum 8573C.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `c3e60ea` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, later-separator, overlapping-period, tied-later-window, masked-witness, misleading-first-witness, misleading-later-witness, unresolved-third-window, and moving-witness cases. The uncapped grid uses all earlier workloads.

| Read mode | Misleading row | First period | Changed-row pattern | #182, µs | Exact tally, µs | Throughput ratio |
| --- | --- | ---: | --- | ---: | ---: | ---: |
| Uncapped | 136 | 257 | start | 109.006–111.867 | 45.019–45.290 | 2.356–2.423× |
| Uncapped | 136 | 257 | offset | 108.758–109.389 | 44.390–45.470 | 2.316–2.378× |
| Uncapped | 136 | 263 | start | 107.081–110.016 | 44.014–45.229 | 2.359–2.379× |
| Uncapped | 136 | 263 | offset | 63.282–110.316 | 28.180–45.230 | 2.321–2.406× |
| Uncapped | 148 | 257 | start | 64.138–110.609 | 29.015–45.676 | 2.325–2.382× |
| Uncapped | 148 | 257 | offset | 63.523–110.732 | 29.255–45.406 | 2.248–2.417× |
| Uncapped | 148 | 263 | start | 61.246–109.913 | 29.911–45.413 | 2.247–2.398× |
| Uncapped | 148 | 263 | offset | 62.655–109.651 | 28.165–45.074 | 2.297–2.413× |
| Uncapped | 160 | 257 | start | 61.090–110.368 | 28.627–45.409 | 2.256–2.399× |
| Uncapped | 160 | 257 | offset | 62.044–110.258 | 27.956–45.551 | 2.246–2.412× |
| Uncapped | 160 | 263 | start | 70.184–109.273 | 33.518–45.332 | 2.287–2.414× |
| Uncapped | 160 | 263 | offset | 62.055–110.653 | 28.537–45.780 | 2.247–2.403× |
| 12,378 bytes | 136 | 257 | start | 122.880–125.977 | 35.444–35.492 | 3.363–3.440× |
| 12,378 bytes | 136 | 257 | offset | 122.757–124.481 | 35.615–36.757 | 3.321–3.374× |
| 12,378 bytes | 136 | 263 | start | 124.053–125.729 | 35.802–36.307 | 3.307–3.483× |
| 12,378 bytes | 136 | 263 | offset | 123.101–123.291 | 35.595–36.436 | 3.276–3.361× |
| 12,378 bytes | 148 | 257 | start | 122.979–124.776 | 35.561–36.147 | 3.393–3.435× |
| 12,378 bytes | 148 | 257 | offset | 123.270–123.532 | 35.704–36.161 | 3.269–3.360× |
| 12,378 bytes | 148 | 263 | start | 122.917–125.631 | 35.507–35.635 | 3.288–3.343× |
| 12,378 bytes | 148 | 263 | offset | 122.333–124.772 | 35.838–36.396 | 3.275–3.395× |
| 12,378 bytes | 160 | 257 | start | 122.519–127.148 | 35.507–36.259 | 3.295–3.375× |
| 12,378 bytes | 160 | 257 | offset | 122.928–125.285 | 35.562–36.152 | 3.288–3.357× |
| 12,378 bytes | 160 | 263 | start | 123.053–125.102 | 35.888–36.346 | 3.310–3.403× |
| 12,378 bytes | 160 | 263 | offset | 122.775–123.863 | 35.765–36.105 | 3.378–3.409× |
| 18,558 bytes | 136 | 257 | start | 117.439–119.356 | 35.859–35.923 | 3.197–3.253× |
| 18,558 bytes | 136 | 257 | offset | 118.419–120.048 | 35.449–35.854 | 3.269–3.274× |
| 18,558 bytes | 136 | 263 | start | 118.500–120.648 | 35.926–36.615 | 3.225–3.304× |
| 18,558 bytes | 136 | 263 | offset | 118.712–119.782 | 35.377–35.632 | 3.238–3.282× |
| 18,558 bytes | 148 | 257 | start | 118.422–120.029 | 35.681–36.314 | 3.163–3.278× |
| 18,558 bytes | 148 | 257 | offset | 118.342–119.786 | 35.617–36.166 | 3.207–3.275× |
| 18,558 bytes | 148 | 263 | start | 117.855–119.318 | 35.734–36.026 | 3.217–3.270× |
| 18,558 bytes | 148 | 263 | offset | 118.577–119.671 | 35.831–36.041 | 3.247–3.257× |
| 18,558 bytes | 160 | 257 | start | 117.697–120.227 | 35.731–35.895 | 3.260–3.297× |
| 18,558 bytes | 160 | 257 | offset | 118.589–120.171 | 35.655–36.138 | 3.194–3.249× |
| 18,558 bytes | 160 | 263 | start | 119.490–120.496 | 35.365–36.112 | 3.302–3.311× |
| 18,558 bytes | 160 | 263 | offset | 118.864–119.634 | 35.547–36.039 | 3.189–3.322× |

All 108 target cells reached **2.246–3.483×** pooled throughput. The lowest pooled control was 0.975×. The lowest individual control median was 0.880×. Of 5,055 individual control medians, 28 fell below 0.95×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #182 |
| --- | ---: | ---: |
| Uncapped | 483 | 0.980× |
| 12,378 bytes | 264 | 0.975× |
| 18,558 bytes | 264 | 0.976× |

## Exact tally and proof invariants

Every scan window contributes one vote to its exclusive match. Shared matches and shared misses contribute zero. The first nomination replaces the later choice only when it receives more votes. The scan still visits at most three windows and makes at most six four-row comparisons. Earlier guard and selection rules retain their precedence.

For three windows the tally differs from the previous rule only when two windows support the first nomination exclusively and one supports the later nomination exclusively. The instrumented check enumerated all 64 possible match patterns in both first-template orders at all three widths. It found exactly the 18 expected changes across 384 direct selections.

Instrumented UBSan replay checked both orders, every misleading location, tied tallies, empty tallies, and false majorities. It confirmed one complete proof attempt per actual refill, both retained templates, overlap, and the original 24,720-byte staging array. A rejected proof kept unread bytes, retained bytes, and cursors. Short and partial pipe reads and valid shorter recurrences agreed with affine replay.

All 972 sampled prior streams matched PR #182's proof, staging, and window counters. The previous moving-witness streams used all three scan windows in both builds. The other sampled streams did not reach the scan. The matched libraries had byte-identical ordinary `.text` and the same verifier entry address.

All three full affine and UBSan suites and 53 unit tests passed. Reproduce the suites with `--read-ahead --sanitize --checks-only --timing-chunk-cap CAP` at each cap.

## Next checkpoint

Use two short misleading matches that disappear when extended and one true match that persists. Test a bounded extension of the exclusive votes only when the short tally favors the later nomination two to one.
