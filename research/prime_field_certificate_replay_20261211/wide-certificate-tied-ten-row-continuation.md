# An exact overlap check after a tied ten-row continuation

Use 16-record streams with distinct templates at periods 257 and 263. The templates share the early six-row motif and have disjoint tails. Rows four, twelve, 124, 245, 202, and 171 tie. Row 186 supports only the true period. Valid changes at row zero and either `period + 217` or `period + 219` leave row 217 supporting only the rival.

The `full136`, `full148`, and `full160` series preserve a true-period match through ten rows at the named location. Of the other two locations, the earlier preserves a four-row rival match and the later preserves a ten-row rival match. The longer rival match uses an overlapping repeated sequence. When the true period is 263, the valid changed row falls inside the rival window and is set to the row required by that rival match.

Require exactly four differing rows between the complete record overlap and its copy at the true period. Require more than four differences at the rival period. This is the boundary used by the existing aligned long-seed proof. That proof uses the first period as the reference and replays all changed rows after comparing the rest of the record exactly. A mismatch prefilter would select a nominee for the same full proof.

## Baseline and acceptance criteria

Build the verifier and bindings from PR #185 at `29b5f0f` separately. Check the overlapping windows, all changed rows, and both complete-overlap mismatch counts before timing. Compare complete, short, invalid, and truncated streams against affine replay and UBSan.

The 108 target cells cross three clean locations, both first-template orders, both changed-row patterns, 61–63-bit fields, and the uncapped, 12,378-byte, and 18,558-byte modes. Use seeds 133–135. Require at least 1.25× pooled target throughput and at least 95% of baseline throughput on prior controls. Test the filter only when the continuation ties, stop at the fifth exact mismatch per nominee, and keep the previous selection when both nominees or neither nominee meet the bound. Preserve complete seed and record verification, at most one full proof attempt per refill, and the 24,720-byte staging array.

## Independent baseline

Built PR #185's verifier and bindings separately with GCC 14.2.0, read-ahead, the segment row policy, reciprocal arithmetic, point membership, exceptional-case reciprocals, and tangent caching. Timed warm files on CPU 2. Each seed observation is the median of 15 groups of eight decisions. The table gives seed ranges in microseconds per 16-record stream.

| Clean row | First period | Changed-row pattern | Bits | Uncapped | 12,378 bytes | 18,558 bytes |
| ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 136 | 257 | start | 61 | 59.656–65.622 | 69.203–71.189 | 64.118–70.498 |
| 136 | 257 | start | 62 | 59.450–69.831 | 65.767–67.756 | 63.891–67.138 |
| 136 | 257 | start | 63 | 59.466–67.147 | 65.841–78.361 | 65.007–74.481 |
| 136 | 257 | offset | 61 | 59.489–73.132 | 65.701–81.750 | 63.808–78.458 |
| 136 | 257 | offset | 62 | 60.069–66.174 | 67.299–72.248 | 64.639–65.701 |
| 136 | 257 | offset | 63 | 59.725–66.450 | 65.987–75.077 | 62.505–71.022 |
| 136 | 263 | start | 61 | 59.939–61.287 | 66.194–67.035 | 63.982–65.424 |
| 136 | 263 | start | 62 | 59.563–63.447 | 66.032–68.737 | 62.041–69.354 |
| 136 | 263 | start | 63 | 59.297–63.091 | 66.499–67.298 | 64.303–64.713 |
| 136 | 263 | offset | 61 | 62.423–66.069 | 69.006–71.187 | 67.640–69.516 |
| 136 | 263 | offset | 62 | 59.509–59.744 | 65.889–66.790 | 64.398–64.497 |
| 136 | 263 | offset | 63 | 57.796–71.592 | 67.186–73.407 | 64.020–71.904 |
| 148 | 257 | start | 61 | 59.781–61.574 | 66.014–69.051 | 65.546–69.579 |
| 148 | 257 | start | 62 | 59.331–60.066 | 65.391–68.737 | 63.453–65.725 |
| 148 | 257 | start | 63 | 59.471–61.914 | 65.654–68.787 | 64.084–67.780 |
| 148 | 257 | offset | 61 | 59.203–61.755 | 65.868–67.798 | 65.122–66.390 |
| 148 | 257 | offset | 62 | 59.720–60.510 | 66.854–69.251 | 67.376–69.744 |
| 148 | 257 | offset | 63 | 59.408–62.326 | 66.364–73.486 | 65.203–66.899 |
| 148 | 263 | start | 61 | 66.346–68.536 | 67.231–75.070 | 64.576–68.037 |
| 148 | 263 | start | 62 | 60.022–66.528 | 65.914–67.270 | 65.093–71.095 |
| 148 | 263 | start | 63 | 59.257–66.700 | 65.658–68.314 | 65.156–65.453 |
| 148 | 263 | offset | 61 | 59.017–61.704 | 66.111–67.004 | 64.202–68.156 |
| 148 | 263 | offset | 62 | 59.686–66.309 | 66.337–75.194 | 66.205–67.711 |
| 148 | 263 | offset | 63 | 58.999–63.447 | 66.238–72.499 | 66.418–68.959 |
| 160 | 257 | start | 61 | 59.313–59.409 | 65.621–66.020 | 64.055–64.717 |
| 160 | 257 | start | 62 | 59.364–60.735 | 65.858–74.334 | 63.672–66.003 |
| 160 | 257 | start | 63 | 60.026–64.048 | 65.664–72.277 | 63.496–66.751 |
| 160 | 257 | offset | 61 | 61.269–64.954 | 67.014–72.495 | 64.101–70.879 |
| 160 | 257 | offset | 62 | 59.650–62.426 | 63.876–67.003 | 64.290–74.880 |
| 160 | 257 | offset | 63 | 60.905–62.126 | 67.187–73.355 | 64.260–66.564 |
| 160 | 263 | start | 61 | 59.196–61.425 | 66.777–67.647 | 64.337–64.622 |
| 160 | 263 | start | 62 | 61.094–67.667 | 65.843–69.252 | 62.659–64.734 |
| 160 | 263 | start | 63 | 58.381–66.419 | 66.737–73.989 | 64.125–71.025 |
| 160 | 263 | offset | 61 | 61.077–63.456 | 66.932–72.115 | 64.884–66.751 |
| 160 | 263 | offset | 62 | 59.322–70.061 | 66.883–72.593 | 63.932–70.114 |
| 160 | 263 | offset | 63 | 59.641–60.880 | 66.703–69.729 | 63.942–64.610 |

The 108 cell medians ranged from 59.290 to 72.606 µs. All 1,728 records matched the declared earlier comparisons, short votes, eight-row and ten-row ties, changed rows, and disjoint template tails. Every true overlap had exactly four mismatches and every rival overlap had more than four. The separate UBSan build agreed with affine replay at every cap on complete valid streams, a short valid first record, an invalid sum at the end of the ten-row match, a partial header, and a partial body.

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Fresh processes varied library load order across passes. Passes a, b, and c ran on CPU 2. Passes d and e ran on CPU 1 after the instrumented checks finished. The five-vCPU host had a four-CPU cgroup budget. The capped exact suites and the earlier-path comparison initially shared CPU 3. The 18,558-byte exact suite moved to CPU 0 after the uncapped exact suite finished. The pooled ratio is the median of 15 paired baseline-to-candidate ratios across three seeds and 5 passes. Timing includes opening the file, hashing, membership, reads, framing, and replay. GCC 14.2.0 and Python 3.12.14 ran on an x86-64 KVM guest with an Intel Xeon Platinum 8573C.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `29b5f0f` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, later-separator, overlapping-period, tied-later-window, masked-witness, misleading-first-witness, misleading-later-witness, unresolved-third-window, moving-witness, misleading-scan, short-window-majority, and tied-eight-row cases. The uncapped grid uses all earlier workloads.

| Read mode | Clean row | First period | Changed-row pattern | #185, µs | Bounded overlap filter, µs | Throughput ratio |
| --- | --- | ---: | --- | ---: | ---: | ---: |
| Uncapped | 136 | 257 | start | 109.946–112.096 | 47.008–47.691 | 2.319–2.361× |
| Uncapped | 136 | 257 | offset | 110.672–111.464 | 47.015–48.131 | 2.349–2.359× |
| Uncapped | 136 | 263 | start | 109.573–111.093 | 47.184–47.590 | 2.321–2.351× |
| Uncapped | 136 | 263 | offset | 110.084–111.398 | 47.141–47.389 | 2.332–2.335× |
| Uncapped | 148 | 257 | start | 109.656–111.246 | 47.005–47.273 | 2.323–2.353× |
| Uncapped | 148 | 257 | offset | 109.379–110.425 | 47.195–47.714 | 2.335–2.347× |
| Uncapped | 148 | 263 | start | 109.857–111.629 | 46.987–47.657 | 2.305–2.340× |
| Uncapped | 148 | 263 | offset | 110.028–110.938 | 47.096–47.504 | 2.321–2.331× |
| Uncapped | 160 | 257 | start | 109.576–113.126 | 46.739–47.497 | 2.328–2.354× |
| Uncapped | 160 | 257 | offset | 110.167–111.777 | 46.606–47.909 | 2.342–2.371× |
| Uncapped | 160 | 263 | start | 110.059–110.719 | 46.869–47.474 | 2.330–2.346× |
| Uncapped | 160 | 263 | offset | 109.172–111.299 | 46.994–47.426 | 2.325–2.349× |
| 12,378 bytes | 136 | 257 | start | 121.969–122.656 | 37.764–37.944 | 3.228–3.279× |
| 12,378 bytes | 136 | 257 | offset | 121.522–122.364 | 37.509–37.906 | 3.218–3.261× |
| 12,378 bytes | 136 | 263 | start | 121.868–124.024 | 37.708–37.900 | 3.215–3.239× |
| 12,378 bytes | 136 | 263 | offset | 121.618–123.339 | 37.585–37.927 | 3.216–3.236× |
| 12,378 bytes | 148 | 257 | start | 121.668–122.759 | 37.333–37.916 | 3.218–3.241× |
| 12,378 bytes | 148 | 257 | offset | 121.846–122.154 | 37.570–37.912 | 3.234–3.269× |
| 12,378 bytes | 148 | 263 | start | 121.981–125.368 | 37.537–37.976 | 3.221–3.271× |
| 12,378 bytes | 148 | 263 | offset | 122.672–124.139 | 37.181–39.003 | 3.195–3.264× |
| 12,378 bytes | 160 | 257 | start | 122.192–123.863 | 37.577–38.276 | 3.218–3.245× |
| 12,378 bytes | 160 | 257 | offset | 121.348–122.975 | 37.332–38.336 | 3.197–3.235× |
| 12,378 bytes | 160 | 263 | start | 122.446–124.150 | 37.477–38.270 | 3.209–3.250× |
| 12,378 bytes | 160 | 263 | offset | 122.231–122.596 | 37.562–37.784 | 3.228–3.255× |
| 18,558 bytes | 136 | 257 | start | 117.634–118.621 | 37.691–38.070 | 3.087–3.126× |
| 18,558 bytes | 136 | 257 | offset | 118.358–118.788 | 37.709–37.925 | 3.123–3.134× |
| 18,558 bytes | 136 | 263 | start | 117.669–118.551 | 37.556–37.957 | 3.108–3.123× |
| 18,558 bytes | 136 | 263 | offset | 117.969–118.345 | 37.577–37.799 | 3.106–3.111× |
| 18,558 bytes | 148 | 257 | start | 117.990–118.669 | 37.799–38.075 | 3.099–3.135× |
| 18,558 bytes | 148 | 257 | offset | 117.961–118.994 | 37.607–37.748 | 3.094–3.152× |
| 18,558 bytes | 148 | 263 | start | 117.910–118.941 | 37.605–37.970 | 3.096–3.122× |
| 18,558 bytes | 148 | 263 | offset | 117.691–118.571 | 37.749–37.903 | 3.101–3.143× |
| 18,558 bytes | 160 | 257 | start | 116.976–117.963 | 37.691–38.179 | 3.088–3.121× |
| 18,558 bytes | 160 | 257 | offset | 117.692–118.299 | 37.666–38.046 | 3.081–3.138× |
| 18,558 bytes | 160 | 263 | start | 117.381–118.564 | 37.743–37.842 | 3.082–3.130× |
| 18,558 bytes | 160 | 263 | offset | 118.025–118.926 | 37.822–38.099 | 3.102–3.117× |

All 108 target cells reached **2.305–3.279×** pooled throughput. The lowest pooled control was 0.978×. The lowest individual control median was 0.914×. Of 6,675 individual control medians, 10 fell below 0.95×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #185 | Workload at the minimum |
| --- | ---: | ---: | --- |
| Uncapped | 591 | 0.981× | `within97-all-leading-periods-offset`, 61 bits |
| 12,378 bytes | 372 | 0.978× | `repeat263-all-leading-periods-offset`, 61 bits |
| 18,558 bytes | 372 | 0.988× | `paired257first128-all-leading-periods-offset`, 62 bits |

## Why the bound is exact

For a packed long nominee (d ge 257), a record of at most 512 rows contains one complete (d)-row seed and a suffix of at most 255 rows. The aligned proof sets its reference to the first row and its phase to zero. The first (d) comparisons therefore compare the seed with itself. The remaining comparisons pair row (i) with row (i+d) for (0 le i < n-d). The proof admits at most four differing row pairs, so the complete overlap is precisely the comparison that determines whether the aligned proof meets its mismatch budget.

The filter runs only after one vote from each nominee survives ten rows. It compares the remaining overlap exactly. A differing suffix establishes a fifth mismatch once four have been located. At that point the filter rejects the nominee immediately. If only the earlier nominee meets the budget, it replaces the later nominee. The previous selection also applies when both pass or both fail. The normal proof checks the full seed and replays the changed rows. A fixture with four mismatches and an invalid changed row exercises the arithmetic check after the filter.

## Exact controls and limits

The UBSan streaming suites cross uncapped, 12,378-byte, and 18,558-byte read requests. Affine replay independently determines acceptance for complete and truncated records, a partial header, shorter recurrences, incompatible periods, invalid changed rows, and rejected hints. The targeted streaming controls also check a 37-byte cap. Run the three exact suites with the capped and uncapped settings below.

```sh
for cap in 0 12378 18558; do
    python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py \
        --read-ahead --sanitize --checks-only --timing-chunk-cap "$cap"
done
```

One control creates both compatible periods by assigning a distinct valid row to each component of the two strides' equality paths. A separate control adds a fifth valid change to the true period while preserving both ten-row matches.

Instrumented runs checked the previous selection on both-compatible and both-incompatible inputs, the four-mismatch boundary and fifth-mismatch rejection, at most one complete proof per refill, both retained slots, and unchanged unread bytes during overlapping compaction in the uncapped and 18,558-byte modes. They checked that failed proof attempts preserve the read cursor and retained data. The staging array remains 24,720 bytes. In 1,944 schedule, cap, width, and seed combinations from the earlier witness workloads, the old and new builds took the same instrumented paths through all earlier selection and proof stages.

The measurements cover synthetic, length-512 records and the workloads in this experiment. Close calls depend on both candidate search and read boundaries. The overlap comparison improves nomination within the existing exact verifier.

## Next checkpoint

Measure the case where all three four-row votes disappear at eight rows. Move the leading valid change into the clean window's fifth row and keep the earlier witnesses and four-mismatch true overlap. Use a separately built PR #186 baseline and the same matched acceptance thresholds before considering a new gate for the overlap check.
