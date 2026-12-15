# Rotating templates with repeated complete pairs

PR #171 finds phases past repeated complete rows. Both replay and admission can still face repeated complete pairs. In replay, an early pair match can propose the wrong phase and then fail exact sparse replay. In admission, more than 32 pair matches can exhaust the full-rotation budget.

Two distinct templates of period 257 or 263 share four anchor rows. Each template begins with 40 six-row blocks. A block contains the four anchor rows followed by two unique separating rows. The suffix is unique, and the two templates have disjoint separating rows and suffixes. The 16-record schedule uses A,A,A,B twice and then A,B four times. Record `i` rotates by `6 * (37 * i % 40)`. The second record's true phase follows 37 matches of the leading pair. The variants change row 8 and either row `period + 8` or `period + 11`, leaving the aligned recurrence probe at rows 4–7 intact.

## Independent baseline

A separate build of the PR #171 reader at `ee27534` used GCC 14.2.0 and CPython 3.12.14. Each observation was the median of 15 groups of eight decisions on warm files on CPU 2. The table gives ranges in microseconds per stream across seeds 133–135.

| Period | Other changed row | Bits | Uncapped | 12,378 bytes | 18,558 bytes |
| --- | --- | ---: | ---: | ---: | ---: |
| 257 | period + 11 | 61 | 59.707–66.266 | 62.897–68.311 | 60.564–66.903 |
| 257 | period + 11 | 62 | 61.120–68.366 | 62.505–69.023 | 62.130–66.492 |
| 257 | period + 11 | 63 | 59.171–69.231 | 61.784–68.303 | 60.502–63.805 |
| 257 | period + 8 | 61 | 59.681–62.900 | 62.430–69.090 | 61.523–67.017 |
| 257 | period + 8 | 62 | 59.978–68.729 | 60.331–67.277 | 62.333–67.155 |
| 257 | period + 8 | 63 | 59.159–65.975 | 61.717–67.506 | 60.712–68.537 |
| 263 | period + 11 | 61 | 64.672–69.425 | 63.583–69.381 | 67.911–70.669 |
| 263 | period + 11 | 62 | 59.267–62.160 | 62.511–69.286 | 60.839–70.828 |
| 263 | period + 11 | 63 | 58.953–72.806 | 62.440–70.847 | 61.039–64.241 |
| 263 | period + 8 | 61 | 59.487–64.366 | 62.757–69.443 | 60.698–68.754 |
| 263 | period + 8 | 62 | 59.151–63.755 | 62.775–70.844 | 61.359–65.984 |
| 263 | period + 8 | 63 | 58.883–67.147 | 62.258–63.599 | 60.696–66.101 |

The separate UBSan build agreed with affine replay on complete and short valid streams, an invalid sum, a partial header, and a partial body at all caps and field widths. The verifier sources at fixture checkpoint `c59a981` are identical to `ee27534`. Run `wide-certificate-streaming.py` with `--read-ahead --timing-chunk-cap CAP` and select `pair257-*` and `pair263-*` to reproduce these workloads.

## Matched verification results

The matched run alternated binaries within each of 15 groups of 24 decisions per observation. The source at `ee27534` and the candidate used the same flags and warm files on CPU 2. One pooled field and workload cell contains nine paired observations across three seeds and three passes. Each timing includes open, hashing, membership, framing, reads, and replay.

| Read mode | Shared period | Changed rows | #171, µs | Disjoint-pair recovery, µs | Throughput ratio |
| --- | ---: | --- | ---: | ---: | ---: |
| Uncapped | 257 | 8 and period + 8 | 59.300–61.456 | 27.591–28.866 | 2.094–2.216× |
| Uncapped | 257 | 8 and period + 11 | 60.538–62.123 | 27.613–29.150 | 2.160–2.208× |
| Uncapped | 263 | 8 and period + 8 | 60.886–62.202 | 28.534–28.585 | 2.143–2.195× |
| Uncapped | 263 | 8 and period + 11 | 60.390–61.497 | 27.811–28.706 | 2.162–2.184× |
| 12,378 bytes | 257 | 8 and period + 8 | 63.511–64.896 | 24.565–26.111 | 2.571–2.586× |
| 12,378 bytes | 257 | 8 and period + 11 | 63.983–64.759 | 24.737–25.901 | 2.576–2.622× |
| 12,378 bytes | 263 | 8 and period + 8 | 64.069–65.321 | 25.111–25.970 | 2.558–2.595× |
| 12,378 bytes | 263 | 8 and period + 11 | 63.698–64.983 | 25.042–25.535 | 2.540–2.579× |
| 18,558 bytes | 257 | 8 and period + 8 | 62.069–62.947 | 24.575–24.716 | 2.509–2.561× |
| 18,558 bytes | 257 | 8 and period + 11 | 61.614–62.803 | 24.460–24.569 | 2.522–2.564× |
| 18,558 bytes | 263 | 8 and period + 8 | 61.368–63.433 | 25.095–25.533 | 2.423–2.467× |
| 18,558 bytes | 263 | 8 and period + 11 | 61.321–62.408 | 25.119–25.227 | 2.458–2.475× |

All 36 target cells reached **2.094–2.622×** pooled throughput against PR #171. Each pooled ratio is the median of paired baseline-to-candidate, per-batch timings. The lowest individual control median was 0.892×. Individual control medians below 0.95× totaled 17.

| Control suite | Field and workload cells | Lowest pooled ratio vs. #171 |
| --- | ---: | ---: |
| Uncapped workloads | 303 | 0.958× |
| 12,378-byte capped controls | 84 | 0.976× |
| 18,558-byte capped controls | 84 | 0.972× |

The initial inlined retry pooled at 0.936× on the uncapped 61-bit `cycle97-two-prefix-inner` control. The measurements above use `0d9f91e`, which moves the alternate proof into a separate cold function.

## Search bounds and exact verification

Same-period admission checks both the leading pair and the pair at row four before counting a full rotation comparison. The two comparisons wrap inside the retained period. Every exact duplicate matches both pairs at its real phase. A matching pair combination only permits the full comparison, and 32 unresolved full comparisons still decline admission.

Retained replay first uses its existing prefix phase. If a long template fails exact sparse replay, the pair at row four may propose one different phase. If both searches return the same phase, the reader skips a duplicate replay attempt. If no proof succeeds, the record follows ordinary verification. Each slot gets at most two full replay attempts. Discovery still has one attempt per actual refill, and retained placement still requires complete seed and record verification within the 24,720-byte staging array.

The instrumented UBSan probe found the correct phase at offset 222 and recorded successful disjoint-pair retries. It verified zero duplicate replay attempts when the two phase selections were equal. Both verified slots replayed independently, and the probe checked rotated duplicates, invalid sums, over-budget candidates, overlap, and short pipe reads. When both admission pairs repeated more than 32 times, the full-comparison budget declined admission and preserved staged bytes and cursors. The focused affine and UBSan cases passed at all caps and field widths, and all 53 unit tests passed. The full affine and UBSan suites passed at each of the three caps. Run them with `--read-ahead --sanitize --checks-only --timing-chunk-cap CAP`.

## Next checkpoint

A stream can repeat all three early pairs while separating the templates with rows just beyond them. Test a further exact discriminator when the prefix and disjoint pair agree on the same wrong phase. Use the full proof to decide acceptance and preserve the existing bounded fallback.
