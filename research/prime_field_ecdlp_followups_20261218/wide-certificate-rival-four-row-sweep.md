# Exact retention when the rival wins all three four-row votes

Start from the overlapping eight-row fixture. Add a four-row rival copy at the formerly clean scan location and preserve the two existing rival eight-row copies. The copy intervals use the six-row period difference and include the earlier tied window at row 171. Move the three valid changes into the true period's opposing scan copies at offset 2 or 3. After the six-row displacement, each change falls outside every counted rival window. Use the fourth change at the later witness.

The earlier two witnesses still disagree and the subsequent tied windows still match both nominees. The three four-row scan windows vote exclusively for the rival. The full true overlap has exactly four differences and the rival has more than four.

## Baseline and acceptance criteria

Verify 1,728 generated records before modifying selection. The 108 timing cells cover all three scan locations, both period orders, both changed-row patterns, 61–63-bit fields, and read caps 0, 12,378, and 18,558. Independently build PR #201 and record the baseline first. Require at least 1.25× pooled throughput per target and 0.95× per prior control. Preserve the full proof, one proof attempt per refill, two retained slots, and the 24,720-byte staging array.

## Baseline observations

All 1,728 records matched the declared vote counts, the earlier witnesses, and the exact overlap counts. The two templates in each stream shared only the six-row leading motif. The instrumented PR #201 selector chose the rival after the three four-row votes in all 432 direct probes. The eight- and ten-row extensions and the full-overlap comparison were skipped on these paths.

Affine replay and the independent UBSan reader agreed at all three caps on valid streams, an invalid changed suffix result, a shorter first record, a partial final header, and a partial final body.

Build the PR #201 sources at `6d9e3b0` separately. Use the last reader returned by `compile_checks` with reciprocal division and membership, exceptional reciprocal checks, tangent caching, segment policy, streaming, and read-ahead. Encode this branch's fixtures once per seed, and pass the same file to each reader with caps 0, 12,378, and 18,558. Use the existing `measure` function with its 15 groups of eight decisions and rotating method order. Each cell shows the median of the three seed medians. Timing ran on CPU 2 with GCC 14.2.0 and Python 3.12.14 on an Intel Xeon Platinum 8573C.

The 108 baseline cell medians ranged from 44.976 to 66.393 µs per 16-record stream.

| Family | Read cap | Clean row | First period | Changed-row pattern | 61 bits, µs | 62 bits, µs | 63 bits, µs |
| --- | --- | ---: | ---: | --- | ---: | ---: | ---: |
| `sweep` | Uncapped | 136 | 257 | start | 47.930 | 47.337 | 50.669 |
| `sweep` | Uncapped | 136 | 257 | offset | 51.200 | 48.428 | 50.843 |
| `sweep` | Uncapped | 136 | 263 | start | 49.094 | 55.179 | 50.744 |
| `sweep` | Uncapped | 136 | 263 | offset | 47.287 | 49.627 | 47.377 |
| `sweep` | Uncapped | 148 | 257 | start | 48.162 | 49.356 | 55.146 |
| `sweep` | Uncapped | 148 | 257 | offset | 46.718 | 48.752 | 53.480 |
| `sweep` | Uncapped | 148 | 263 | start | 46.861 | 47.215 | 47.743 |
| `sweep` | Uncapped | 148 | 263 | offset | 45.602 | 50.196 | 46.195 |
| `sweep` | Uncapped | 160 | 257 | start | 47.670 | 53.333 | 46.871 |
| `sweep` | Uncapped | 160 | 257 | offset | 59.710 | 58.346 | 52.386 |
| `sweep` | Uncapped | 160 | 263 | start | 44.976 | 49.638 | 54.191 |
| `sweep` | Uncapped | 160 | 263 | offset | 46.311 | 47.596 | 46.951 |
| `sweep` | 12,378 bytes | 136 | 257 | start | 53.954 | 53.577 | 58.161 |
| `sweep` | 12,378 bytes | 136 | 257 | offset | 66.393 | 52.126 | 54.333 |
| `sweep` | 12,378 bytes | 136 | 263 | start | 57.807 | 57.232 | 55.618 |
| `sweep` | 12,378 bytes | 136 | 263 | offset | 52.476 | 57.407 | 53.136 |
| `sweep` | 12,378 bytes | 148 | 257 | start | 51.424 | 52.126 | 55.374 |
| `sweep` | 12,378 bytes | 148 | 257 | offset | 53.510 | 54.848 | 59.370 |
| `sweep` | 12,378 bytes | 148 | 263 | start | 50.879 | 53.921 | 57.825 |
| `sweep` | 12,378 bytes | 148 | 263 | offset | 50.375 | 51.604 | 51.122 |
| `sweep` | 12,378 bytes | 160 | 257 | start | 57.696 | 51.648 | 55.837 |
| `sweep` | 12,378 bytes | 160 | 257 | offset | 61.556 | 54.750 | 56.514 |
| `sweep` | 12,378 bytes | 160 | 263 | start | 50.211 | 53.218 | 54.199 |
| `sweep` | 12,378 bytes | 160 | 263 | offset | 50.425 | 52.324 | 53.946 |
| `sweep` | 18,558 bytes | 136 | 257 | start | 49.196 | 49.816 | 53.862 |
| `sweep` | 18,558 bytes | 136 | 257 | offset | 50.590 | 47.987 | 49.389 |
| `sweep` | 18,558 bytes | 136 | 263 | start | 49.492 | 57.058 | 50.456 |
| `sweep` | 18,558 bytes | 136 | 263 | offset | 49.128 | 53.536 | 49.025 |
| `sweep` | 18,558 bytes | 148 | 257 | start | 49.151 | 49.986 | 55.040 |
| `sweep` | 18,558 bytes | 148 | 257 | offset | 50.419 | 51.154 | 56.579 |
| `sweep` | 18,558 bytes | 148 | 263 | start | 49.138 | 49.341 | 58.037 |
| `sweep` | 18,558 bytes | 148 | 263 | offset | 48.184 | 49.488 | 49.385 |
| `sweep` | 18,558 bytes | 160 | 257 | start | 49.306 | 49.904 | 52.016 |
| `sweep` | 18,558 bytes | 160 | 257 | offset | 64.530 | 54.443 | 59.639 |
| `sweep` | 18,558 bytes | 160 | 263 | start | 49.875 | 56.801 | 51.929 |
| `sweep` | 18,558 bytes | 160 | 263 | offset | 48.828 | 48.342 | 51.810 |

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Encoded fixtures were reused across read modes in each pass. Fresh processes varied library load order across passes. Passes a and b ran on CPU 1. Passes d and e ran on CPU 2. Passes c, f, and g ran on CPU 3. The five-vCPU host had a four-CPU cgroup budget, and the parallel exact suites initially shared CPU 0. Each pooled throughput ratio is the median of 21 baseline-to-candidate ratios across three seeds and seven matched passes. Timing includes opening the file, hashing, membership, reads, framing, and replay. GCC 14.2.0 and Python 3.12.14 ran on an x86-64 KVM guest with an Intel Xeon Platinum 8573C.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `6d9e3b0` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, later-separator, overlapping-period, tied-later-window, masked-witness, misleading-first-witness, misleading-later-witness, unresolved-third-window, moving-witness, misleading-scan, short-window-majority, tied-eight-row, tied-ten-row, empty-eight-row, empty-ten-row, sole-rival ten-row, and one- or two-vote eight-row deficit cases. The uncapped grid uses all earlier workloads.

| Read mode | Clean row | First period | Changed-row pattern | #201, µs | Bounded overlap filter, µs | 61-bit ratio | 62-bit ratio | 63-bit ratio |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 136 | 257 | start | 85.962–90.045 | 46.636–48.756 | 1.799× | 1.797× | 1.792× |
| Uncapped | 136 | 257 | offset | 86.001–88.141 | 48.020–48.415 | 1.791× | 1.791× | 1.783× |
| Uncapped | 136 | 263 | start | 90.064–91.063 | 47.461–47.925 | 1.797× | 1.795× | 1.835× |
| Uncapped | 136 | 263 | offset | 87.789–94.020 | 46.147–49.252 | 1.818× | 1.753× | 1.731× |
| Uncapped | 148 | 257 | start | 86.279–89.974 | 46.761–47.878 | 1.803× | 1.741× | 1.756× |
| Uncapped | 148 | 257 | offset | 87.692–92.950 | 46.343–47.467 | 1.772× | 1.769× | 1.819× |
| Uncapped | 148 | 263 | start | 87.903–88.615 | 47.343–48.920 | 1.810× | 1.833× | 1.787× |
| Uncapped | 148 | 263 | offset | 82.092–92.241 | 45.034–48.913 | 1.797× | 1.764× | 1.770× |
| Uncapped | 160 | 257 | start | 85.025–90.842 | 47.070–48.122 | 1.788× | 1.726× | 1.776× |
| Uncapped | 160 | 257 | offset | 85.505–88.171 | 46.463–47.747 | 1.799× | 1.787× | 1.813× |
| Uncapped | 160 | 263 | start | 89.913–92.199 | 47.670–48.184 | 1.809× | 1.812× | 1.735× |
| Uncapped | 160 | 263 | offset | 88.982–94.123 | 48.002–48.673 | 1.754× | 1.822× | 1.810× |
| 12,378 bytes | 136 | 257 | start | 98.843–101.427 | 39.660–40.839 | 2.366× | 2.358× | 2.256× |
| 12,378 bytes | 136 | 257 | offset | 97.518–101.692 | 39.634–40.753 | 2.391× | 2.320× | 2.399× |
| 12,378 bytes | 136 | 263 | start | 98.263–105.938 | 40.264–41.205 | 2.478× | 2.378× | 2.387× |
| 12,378 bytes | 136 | 263 | offset | 102.594–104.477 | 41.199–42.417 | 2.357× | 2.245× | 2.397× |
| 12,378 bytes | 148 | 257 | start | 101.215–105.330 | 40.323–41.577 | 2.410× | 2.335× | 2.328× |
| 12,378 bytes | 148 | 257 | offset | 96.038–102.776 | 40.204–41.344 | 2.400× | 2.262× | 2.346× |
| 12,378 bytes | 148 | 263 | start | 100.057–103.363 | 39.272–41.771 | 2.415× | 2.379× | 2.296× |
| 12,378 bytes | 148 | 263 | offset | 97.112–101.734 | 40.883–41.560 | 2.326× | 2.341× | 2.383× |
| 12,378 bytes | 160 | 257 | start | 100.733–104.564 | 39.977–41.804 | 2.455× | 2.282× | 2.314× |
| 12,378 bytes | 160 | 257 | offset | 99.348–105.616 | 39.888–42.329 | 2.401× | 2.277× | 2.349× |
| 12,378 bytes | 160 | 263 | start | 99.675–103.630 | 39.653–40.300 | 2.402× | 2.367× | 2.342× |
| 12,378 bytes | 160 | 263 | offset | 98.682–102.277 | 40.298–41.930 | 2.375× | 2.336× | 2.311× |
| 18,558 bytes | 136 | 257 | start | 90.958–95.166 | 38.612–40.481 | 2.218× | 2.157× | 2.172× |
| 18,558 bytes | 136 | 257 | offset | 92.289–96.334 | 39.190–42.887 | 2.277× | 2.186× | 2.208× |
| 18,558 bytes | 136 | 263 | start | 93.343–98.767 | 39.937–41.570 | 2.213× | 2.276× | 2.214× |
| 18,558 bytes | 136 | 263 | offset | 92.955–95.481 | 38.982–41.283 | 2.210× | 2.205× | 2.167× |
| 18,558 bytes | 148 | 257 | start | 86.817–96.905 | 38.156–40.671 | 2.285× | 2.215× | 2.118× |
| 18,558 bytes | 148 | 257 | offset | 90.805–93.624 | 39.758–41.675 | 2.245× | 2.195× | 2.207× |
| 18,558 bytes | 148 | 263 | start | 86.934–97.104 | 39.337–42.644 | 2.231× | 2.222× | 2.161× |
| 18,558 bytes | 148 | 263 | offset | 92.755–94.593 | 39.234–40.222 | 2.178× | 2.179× | 2.137× |
| 18,558 bytes | 160 | 257 | start | 89.189–97.311 | 38.251–41.627 | 2.297× | 2.142× | 2.194× |
| 18,558 bytes | 160 | 257 | offset | 92.490–95.192 | 40.205–41.181 | 2.179× | 2.120× | 2.195× |
| 18,558 bytes | 160 | 263 | start | 94.513–96.915 | 40.036–43.074 | 2.170× | 2.239× | 2.169× |
| 18,558 bytes | 160 | 263 | offset | 92.906–98.048 | 40.096–42.310 | 2.246× | 2.177× | 2.258× |

All 108 target cells reached **1.726–2.478×** pooled throughput. The lowest pooled control was 0.958×. The lowest individual control median was 0.694×. Of 14,637 individual control medians, 949 fell below 0.95×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #201 | Workload at the minimum |
| --- | ---: | ---: | --- |
| Uncapped | 843 | 0.958× | `within97-all-leading-periods-offset`, 62 bits |
| 12,378 bytes | 624 | 0.960× | `interleaved97-all-leading-periods-start`, 63 bits |
| 18,558 bytes | 624 | 0.968× | `dual148257-all-leading-periods-start`, 63 bits |

## Selection and proof

Each of the three four-row windows contributes −1, 0, or 1. A margin of −3 means the rival wins every window exclusively. With the earlier and later witnesses still in disagreement, the selector compares the complete overlaps against the existing four-mismatch budget. The earlier period replaces the rival only when its overlap alone fits. Both filter ties retain the previous nomination. The comparison examines at most five suffixes and locates at most four mismatches per nominee.

The selected period still needs the full seed and changed rows to pass replay. The both-fit controls assign one distinct valid row per component of the two-stride equality graph after omitting four edges per candidate. The neither-fit controls add a fifth true mismatch. The bad seed control corrupts row 30 in both aligned copies, preserving the four true mismatches and all three short votes. The bad suffix control changes the result at an existing mismatch. Both reject during exact replay.

## Verification and limits

The full uncapped streaming regression suite agreed with affine replay under UBSan. The focused four-cap checks and 2,592 exact target stream decisions covered each seed and both period orders. Instrumentation checked both filter ties, rejected hints, shorter recurrences, partial headers and bodies, pipe reads, and overlapping preservation of unread bytes. It verified one proof attempt per refill, both retained slots, and the 24,720-byte staging array. All 6,273 prior timing-control combinations matched the PR #201 verifier's results and probe counters. None reached the new branch. All 53 unit tests passed.

To reproduce the broad uncapped suite, run:

```sh
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py \
    --read-ahead --sanitize --checks-only
```

The compiled ordinary `.text` section was byte-identical across the matched builds. The cold period-selection section grew by 10 bytes.

These timings cover synthetic 512-row streams and the tested read boundaries.

## Next checkpoint

Test a two-vote deficit at four rows when the third window matches both nominees or misses both. Preserve the earlier witnesses and the four-mismatch true overlap. Verify the generated geometry and independently measure the baseline before changing nomination.
