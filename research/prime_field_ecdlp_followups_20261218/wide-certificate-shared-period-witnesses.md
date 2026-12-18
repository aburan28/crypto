# Exact retention when both period witnesses are shared

For each of rows 186 and 217, either both periods match the witness or both miss. The deciding and extra windows match both periods. The intended period has four exact overlap differences and the rival has more than four.

## Baseline and acceptance criteria

Independently verify 2,304 records and capture the PR #209 baseline before changing the selector. The 144 timing cells cover four witness patterns, both orders of periods 257 and 263, both changed-row patterns, 61–63-bit fields, and request caps of 0, 12,378, and 18,558 bytes. Require 1.25× pooled throughput per target and 0.95× per prior control. The prior controls include all 144 misleading intervening-witness cells from PR #209. Preserve the existing nomination on both overlap ties, exact seed and changed-row proof, both retained slots, one proof attempt per refill, and 24,720 staging bytes.

## Baseline observations

All 2,304 records matched the shared earlier and later witnesses, the intervening windows, and exact overlap bounds. Every stream passed affine replay. Comparing distinct records of one template found four, five, and six retained replay differences for zero, one, and two shared misses.

All 576 direct PR #209 probes kept the preferred period, including 432 rival nominations. The independent UBSan build matched affine replay on 2,160 decisions across all three caps.

Build the PR #209 verifier at `763c66a` separately using the final reader from `compile_checks` with reciprocal division and membership, exceptional reciprocal checks, tangent caching, segment policy, streaming, and read-ahead. Use seeds 133–135 and this branch's fixtures. Cell medians pool the three seed medians from 15 groups of eight decisions with rotating reader order. Timing used CPU 2, GCC 14.2.0, and Python 3.12.14 on an Intel Xeon Platinum 8573C.

The 144 cell medians ranged from 45.847 to 68.915 µs per 16-record stream.

| Shared outcomes at 186 and 217 | Read cap | First period | Changed-row pattern | 61 bits, µs | 62 bits, µs | 63 bits, µs |
| --- | --- | ---: | --- | ---: | ---: | ---: |
| match, match | Uncapped | 257 | start | 49.291 | 49.577 | 45.847 |
| match, match | Uncapped | 257 | offset | 49.425 | 48.050 | 46.769 |
| match, match | Uncapped | 263 | start | 55.948 | 48.252 | 51.795 |
| match, match | Uncapped | 263 | offset | 47.775 | 55.422 | 51.556 |
| match, match | 12,378 bytes | 257 | start | 48.788 | 50.056 | 50.449 |
| match, match | 12,378 bytes | 257 | offset | 49.580 | 49.602 | 53.575 |
| match, match | 12,378 bytes | 263 | start | 63.700 | 57.488 | 55.129 |
| match, match | 12,378 bytes | 263 | offset | 54.164 | 63.057 | 53.012 |
| match, match | 18,558 bytes | 257 | start | 47.684 | 49.499 | 46.791 |
| match, match | 18,558 bytes | 257 | offset | 48.817 | 47.381 | 47.523 |
| match, match | 18,558 bytes | 263 | start | 55.437 | 55.708 | 52.114 |
| match, match | 18,558 bytes | 263 | offset | 54.333 | 60.207 | 56.311 |
| match, miss | Uncapped | 257 | start | 47.244 | 46.668 | 51.971 |
| match, miss | Uncapped | 257 | offset | 46.121 | 46.117 | 54.538 |
| match, miss | Uncapped | 263 | start | 50.393 | 50.715 | 56.097 |
| match, miss | Uncapped | 263 | offset | 48.937 | 53.367 | 49.958 |
| match, miss | 12,378 bytes | 257 | start | 50.528 | 52.748 | 49.468 |
| match, miss | 12,378 bytes | 257 | offset | 49.222 | 53.266 | 57.535 |
| match, miss | 12,378 bytes | 263 | start | 62.877 | 59.676 | 58.193 |
| match, miss | 12,378 bytes | 263 | offset | 60.898 | 60.791 | 54.622 |
| match, miss | 18,558 bytes | 257 | start | 47.048 | 48.891 | 46.290 |
| match, miss | 18,558 bytes | 257 | offset | 48.293 | 50.387 | 55.297 |
| match, miss | 18,558 bytes | 263 | start | 58.708 | 58.809 | 59.149 |
| match, miss | 18,558 bytes | 263 | offset | 57.667 | 55.393 | 56.279 |
| miss, match | Uncapped | 257 | start | 49.862 | 46.358 | 51.002 |
| miss, match | Uncapped | 257 | offset | 46.011 | 49.155 | 50.133 |
| miss, match | Uncapped | 263 | start | 52.779 | 50.052 | 48.541 |
| miss, match | Uncapped | 263 | offset | 49.388 | 51.245 | 55.708 |
| miss, match | 12,378 bytes | 257 | start | 54.588 | 58.570 | 51.876 |
| miss, match | 12,378 bytes | 257 | offset | 50.246 | 48.925 | 50.487 |
| miss, match | 12,378 bytes | 263 | start | 58.834 | 55.194 | 54.590 |
| miss, match | 12,378 bytes | 263 | offset | 55.258 | 55.316 | 68.915 |
| miss, match | 18,558 bytes | 257 | start | 48.976 | 50.912 | 47.559 |
| miss, match | 18,558 bytes | 257 | offset | 51.467 | 49.510 | 48.969 |
| miss, match | 18,558 bytes | 263 | start | 55.717 | 56.873 | 53.006 |
| miss, match | 18,558 bytes | 263 | offset | 57.062 | 55.166 | 56.934 |
| miss, miss | Uncapped | 257 | start | 49.459 | 55.349 | 50.425 |
| miss, miss | Uncapped | 257 | offset | 50.920 | 51.985 | 47.886 |
| miss, miss | Uncapped | 263 | start | 48.602 | 52.218 | 47.722 |
| miss, miss | Uncapped | 263 | offset | 47.464 | 52.240 | 56.510 |
| miss, miss | 12,378 bytes | 257 | start | 55.493 | 53.520 | 52.742 |
| miss, miss | 12,378 bytes | 257 | offset | 55.736 | 54.248 | 52.297 |
| miss, miss | 12,378 bytes | 263 | start | 54.457 | 59.962 | 53.865 |
| miss, miss | 12,378 bytes | 263 | offset | 55.291 | 56.887 | 59.705 |
| miss, miss | 18,558 bytes | 257 | start | 48.934 | 52.311 | 57.316 |
| miss, miss | 18,558 bytes | 257 | offset | 51.832 | 49.494 | 47.121 |
| miss, miss | 18,558 bytes | 263 | start | 55.893 | 60.177 | 57.094 |
| miss, miss | 18,558 bytes | 263 | offset | 52.849 | 57.941 | 60.319 |

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Encoded fixtures were reused across read modes in each pass. Fresh processes varied library load order across passes. Passes a and b ran on CPU 1. Passes d and e ran on CPU 2. Passes f and g ran on CPU 3. Pass c ran on CPU 1. The five-vCPU host had a four-CPU cgroup budget, and the parallel exact suites initially shared CPU 0. The pooled ratio is the median of the baseline-to-candidate ratios across three seeds and all complete passes for that cap. Timing includes opening the file, hashing, membership, reads, framing, and replay. GCC 14.2.0 and Python 3.12.14 ran on an x86-64 KVM guest with an Intel Xeon Platinum 8573C.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `763c66a` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, later-separator, overlapping-period, tied-later-window, masked-witness, misleading-first-witness, misleading-later-witness, unresolved-third-window, moving-witness, misleading-scan, short-window-majority, tied-eight-row, tied-ten-row, empty-eight-row, empty-ten-row, sole-rival ten-row, one- or two-vote eight-row deficit, the one-, two-, and three-vote four-row deficit cases, the split four-row votes, the neutral four-row patterns, the positive four-row patterns, the shared later-witness patterns, and the misleading intervening-witness patterns. The uncapped grid uses all earlier workloads.

| Shared outcomes at 186 and 217 | Read mode | First period | Changed-row pattern | #209, µs | Bounded overlap filter, µs | 61-bit ratio | 62-bit ratio | 63-bit ratio |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| match, match | Uncapped | 257 | start | 80.124–82.989 | 47.272–48.963 | 1.724× | 1.712× | 1.709× |
| match, match | Uncapped | 257 | offset | 80.800–82.478 | 47.762–48.460 | 1.716× | 1.696× | 1.734× |
| match, match | Uncapped | 263 | start | 87.657–93.224 | 47.477–48.055 | 1.883× | 1.832× | 1.877× |
| match, match | Uncapped | 263 | offset | 88.758–91.179 | 47.551–48.352 | 1.828× | 1.878× | 1.894× |
| match, miss | Uncapped | 257 | start | 82.975–83.990 | 48.726–51.388 | 1.709× | 1.684× | 1.733× |
| match, miss | Uncapped | 257 | offset | 81.876–83.793 | 47.679–48.955 | 1.694× | 1.710× | 1.694× |
| match, miss | Uncapped | 263 | start | 88.719–91.510 | 49.234–50.113 | 1.842× | 1.812× | 1.817× |
| match, miss | Uncapped | 263 | offset | 89.266–90.554 | 49.093–49.422 | 1.824× | 1.850× | 1.829× |
| miss, match | Uncapped | 257 | start | 82.555–83.488 | 48.926–49.456 | 1.669× | 1.689× | 1.692× |
| miss, match | Uncapped | 257 | offset | 81.973–84.354 | 48.210–49.804 | 1.702× | 1.699× | 1.683× |
| miss, match | Uncapped | 263 | start | 89.531–91.678 | 49.306–50.512 | 1.788× | 1.837× | 1.812× |
| miss, match | Uncapped | 263 | offset | 88.736–90.360 | 48.667–49.504 | 1.798× | 1.821× | 1.822× |
| miss, miss | Uncapped | 257 | start | 83.361–84.056 | 49.403–50.295 | 1.682× | 1.720× | 1.663× |
| miss, miss | Uncapped | 257 | offset | 81.658–85.524 | 48.135–50.163 | 1.697× | 1.687× | 1.660× |
| miss, miss | Uncapped | 263 | start | 90.411–91.070 | 49.348–50.036 | 1.833× | 1.809× | 1.807× |
| miss, miss | Uncapped | 263 | offset | 90.238–92.109 | 49.356–50.234 | 1.798× | 1.832× | 1.801× |
| match, match | 12,378 bytes | 257 | start | 88.175–89.369 | 39.586–40.163 | 2.197× | 2.202× | 2.211× |
| match, match | 12,378 bytes | 257 | offset | 87.634–90.929 | 40.205–41.350 | 2.223× | 2.221× | 2.220× |
| match, match | 12,378 bytes | 263 | start | 104.670–105.456 | 40.001–40.740 | 2.577× | 2.586× | 2.593× |
| match, match | 12,378 bytes | 263 | offset | 104.462–107.193 | 40.678–41.480 | 2.604× | 2.589× | 2.544× |
| match, miss | 12,378 bytes | 257 | start | 89.653–90.737 | 41.249–42.709 | 2.151× | 2.174× | 2.139× |
| match, miss | 12,378 bytes | 257 | offset | 90.287–91.068 | 41.961–42.276 | 2.167× | 2.168× | 2.173× |
| match, miss | 12,378 bytes | 263 | start | 104.900–106.417 | 42.139–42.915 | 2.556× | 2.524× | 2.516× |
| match, miss | 12,378 bytes | 263 | offset | 106.208–108.029 | 42.079–43.695 | 2.564× | 2.483× | 2.485× |
| miss, match | 12,378 bytes | 257 | start | 90.566–91.377 | 40.915–42.490 | 2.198× | 2.163× | 2.156× |
| miss, match | 12,378 bytes | 257 | offset | 90.903–92.090 | 41.550–42.093 | 2.187× | 2.181× | 2.204× |
| miss, match | 12,378 bytes | 263 | start | 104.222–106.458 | 41.982–42.705 | 2.471× | 2.516× | 2.465× |
| miss, match | 12,378 bytes | 263 | offset | 104.775–107.022 | 41.762–43.166 | 2.507× | 2.504× | 2.453× |
| miss, miss | 12,378 bytes | 257 | start | 91.357–92.423 | 42.578–43.052 | 2.163× | 2.114× | 2.162× |
| miss, miss | 12,378 bytes | 257 | offset | 90.466–92.629 | 42.317–42.821 | 2.175× | 2.160× | 2.179× |
| miss, miss | 12,378 bytes | 263 | start | 105.393–107.262 | 42.717–43.671 | 2.489× | 2.463× | 2.444× |
| miss, miss | 12,378 bytes | 263 | offset | 106.023–109.893 | 42.569–43.594 | 2.508× | 2.493× | 2.453× |
| match, match | 18,558 bytes | 257 | start | 85.786–87.510 | 39.381–40.702 | 2.140× | 2.107× | 2.137× |
| match, match | 18,558 bytes | 257 | offset | 84.521–87.282 | 40.186–42.193 | 2.096× | 2.113× | 2.127× |
| match, match | 18,558 bytes | 263 | start | 95.446–98.548 | 40.356–41.146 | 2.416× | 2.427× | 2.378× |
| match, match | 18,558 bytes | 263 | offset | 98.194–99.113 | 39.751–41.033 | 2.418× | 2.398× | 2.370× |
| match, miss | 18,558 bytes | 257 | start | 85.493–87.353 | 42.264–43.261 | 2.055× | 2.023× | 2.087× |
| match, miss | 18,558 bytes | 257 | offset | 86.299–88.759 | 41.845–43.039 | 2.040× | 2.094× | 2.039× |
| match, miss | 18,558 bytes | 263 | start | 97.672–98.532 | 41.998–44.050 | 2.320× | 2.265× | 2.337× |
| match, miss | 18,558 bytes | 263 | offset | 96.694–98.490 | 41.764–43.174 | 2.269× | 2.313× | 2.324× |
| miss, match | 18,558 bytes | 257 | start | 86.210–87.669 | 41.648–42.977 | 2.054× | 2.035× | 2.073× |
| miss, match | 18,558 bytes | 257 | offset | 85.670–88.182 | 41.239–42.194 | 2.069× | 2.072× | 2.049× |
| miss, match | 18,558 bytes | 263 | start | 98.387–99.335 | 42.708–43.264 | 2.308× | 2.328× | 2.302× |
| miss, match | 18,558 bytes | 263 | offset | 98.475–101.031 | 41.945–42.712 | 2.357× | 2.348× | 2.348× |
| miss, miss | 18,558 bytes | 257 | start | 87.853–88.352 | 42.364–43.484 | 2.035× | 2.065× | 2.067× |
| miss, miss | 18,558 bytes | 257 | offset | 86.886–88.181 | 41.542–42.646 | 2.082× | 2.058× | 2.061× |
| miss, miss | 18,558 bytes | 263 | start | 97.874–100.123 | 43.024–43.440 | 2.282× | 2.335× | 2.288× |
| miss, miss | 18,558 bytes | 263 | offset | 99.336–100.833 | 42.278–43.235 | 2.309× | 2.298× | 2.304× |

All 144 target cells reached **1.660–2.604×** pooled throughput. The lowest pooled control was 0.9584×. The lowest individual control median was 0.815×. Of 31,017 individual control medians, 1,194 fell below 0.95×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #209 | Workload at the minimum |
| --- | ---: | ---: | --- |
| Uncapped | 1623 | 0.973× | `wide148257-all-leading-periods-start`, 63 bits |
| 12,378 bytes | 1404 | 0.958× | `neutralmatchmatchmatch263-all-leading-periods-start`, 62 bits |
| 18,558 bytes | 1404 | 0.969× | `cold257-all-leading-periods-offset`, 62 bits |

## Selection and exact proof

Two shared outcomes route the eligible long periods through the bounded aligned overlap comparison. Check the preferred period first. A fit preserves it, including when another period also fits. If it fails, select a single eligible period that fits. Zero or multiple replacements preserve the preferred period. The comparison checks exact row equality over each period's full available overlap, with a budget of four differing rows.

If an earlier shared match is followed by a unique later match, the selector keeps the previous preferred nomination for that case. If an earlier shared miss is followed by a unique later match, the selector keeps that later nomination. The deciding and extra windows continue to handle pairs of distinct nominations from the earlier and later witnesses.

The full seed and each changed row are verified independently before retention. The retained replay difference counts are four, five, and six for zero, one, and two shared misses in these fixtures. Each fits the seven-row retained replay budget.

## Verification and limits

The instrumented UBSan reader agreed with independent affine replay on 4,032 target decisions, spanning all seeds, field widths, and read caps 0, 37, 12,378, and 18,558. Instrumentation verified both overlap ties, unique later outcomes under a shared earlier match or miss, full seed and changed-row proof, rejected hints, shorter recurrences, partial pipes, both retained slots, one proof attempt per refill, and the 24,720-byte staging array. It exercised overlapping unread bytes at caps 0 and 18,558. All 53 unit tests passed.

All 13,293 prior stream decisions and all pre-existing instrumented counters matched PR #209. The target fixtures and focused tests supplied coverage of the new branch. All 108 prior streams that used the seven-difference retained replay path continued to use it.

The full uncapped UBSan suite passed at all three field widths. Run it with the following command.

```sh
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py \
    --read-ahead --sanitize --checks-only
```

The throughput results cover synthetic 512-row streams at the tested field widths, period schedules, and read request limits. The paired ratios compare the readers within a timing pass. Absolute latencies varied across the standalone baseline and matched sweeps.

## Next checkpoint

Make the earlier witness a shared match or miss and give the later witness a unique rival nomination. Cross that with a shared match or miss at the deciding window, then verify the overlap bounds and capture a baseline before refining that separate path.
