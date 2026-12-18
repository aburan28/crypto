# Exact retention after a misleading sole later witness

Row 217 uniquely nominates the rival. Row 186 and the deciding window at row 202 independently match both periods or miss both periods. Row 171 matches both periods. The intended period has four exact overlap differences and the rival has more than four.

## Baseline and acceptance criteria

Independently verify 2,304 records and capture the PR #210 baseline before changing the selector. The 144 timing cells cover four witness patterns, both orders of periods 257 and 263, both changed-row patterns, 61–63-bit fields, and read caps of 0, 12,378, and 18,558 bytes. Require at least 1.25× pooled throughput per target and 0.95× per pooled prior control. The prior controls include all 144 shared-witness cells from PR #210. Preserve the baseline nomination on both ties, the full proof, both retained slots, one proof attempt per refill, and 24,720 staging bytes.

## Baseline observations

All 2,304 records matched the shared earlier and deciding windows, the sole later rival, and exact overlap bounds. Every stream passed affine replay. Comparing distinct records of one template found four, five, and six retained replay differences for zero, one, and two shared misses.

All 576 direct PR #210 probes followed the baseline witness policy, yielding 504 rival nominations. The independent UBSan build matched affine replay on 2,160 decisions across all three caps.

Build the PR #210 verifier at `e634b49` separately using the final reader from `compile_checks` with reciprocal division and membership, exceptional reciprocal checks, tangent caching, segment policy, streaming, and read-ahead. Use seeds 133–135 and this branch's fixtures. Cell medians pool the three seed medians from 15 groups of eight decisions with rotating reader order. Timing used CPU 2, GCC 14.2.0, and Python 3.12.14 on an Intel Xeon Platinum 8573C.

The 144 cell medians ranged from 44.663 to 61.643 µs per 16-record stream.

| Shared outcomes at 186 and 202 | Read cap | First period | Changed-row pattern | 61 bits, µs | 62 bits, µs | 63 bits, µs |
| --- | --- | ---: | --- | ---: | ---: | ---: |
| match, match | Uncapped | 257 | start | 44.663 | 45.422 | 47.099 |
| match, match | Uncapped | 257 | offset | 52.060 | 46.841 | 46.184 |
| match, match | Uncapped | 263 | start | 49.274 | 48.999 | 51.408 |
| match, match | Uncapped | 263 | offset | 50.279 | 49.957 | 52.970 |
| match, match | 12,378 bytes | 257 | start | 50.429 | 49.161 | 49.259 |
| match, match | 12,378 bytes | 257 | offset | 49.874 | 48.947 | 49.935 |
| match, match | 12,378 bytes | 263 | start | 54.986 | 61.643 | 53.869 |
| match, match | 12,378 bytes | 263 | offset | 55.079 | 55.109 | 54.910 |
| match, match | 18,558 bytes | 257 | start | 47.123 | 49.845 | 47.993 |
| match, match | 18,558 bytes | 257 | offset | 48.147 | 47.912 | 48.081 |
| match, match | 18,558 bytes | 263 | start | 52.575 | 54.758 | 53.684 |
| match, match | 18,558 bytes | 263 | offset | 58.188 | 52.949 | 53.130 |
| match, miss | Uncapped | 257 | start | 45.494 | 46.968 | 46.397 |
| match, miss | Uncapped | 257 | offset | 45.991 | 45.530 | 45.648 |
| match, miss | Uncapped | 263 | start | 49.302 | 46.733 | 47.595 |
| match, miss | Uncapped | 263 | offset | 50.109 | 47.921 | 55.158 |
| match, miss | 12,378 bytes | 257 | start | 49.489 | 49.862 | 50.950 |
| match, miss | 12,378 bytes | 257 | offset | 50.708 | 49.043 | 49.296 |
| match, miss | 12,378 bytes | 263 | start | 54.964 | 54.059 | 59.192 |
| match, miss | 12,378 bytes | 263 | offset | 54.395 | 54.027 | 59.715 |
| match, miss | 18,558 bytes | 257 | start | 48.042 | 48.194 | 50.222 |
| match, miss | 18,558 bytes | 257 | offset | 48.154 | 48.130 | 48.204 |
| match, miss | 18,558 bytes | 263 | start | 56.822 | 52.039 | 60.446 |
| match, miss | 18,558 bytes | 263 | offset | 52.593 | 54.395 | 59.115 |
| miss, match | Uncapped | 257 | start | 52.408 | 49.805 | 50.718 |
| miss, match | Uncapped | 257 | offset | 51.224 | 48.330 | 49.729 |
| miss, match | Uncapped | 263 | start | 51.278 | 48.571 | 49.878 |
| miss, match | Uncapped | 263 | offset | 48.759 | 49.529 | 52.489 |
| miss, match | 12,378 bytes | 257 | start | 56.881 | 53.619 | 56.346 |
| miss, match | 12,378 bytes | 257 | offset | 57.956 | 52.527 | 56.379 |
| miss, match | 12,378 bytes | 263 | start | 54.306 | 53.431 | 52.169 |
| miss, match | 12,378 bytes | 263 | offset | 52.838 | 55.856 | 52.078 |
| miss, match | 18,558 bytes | 257 | start | 52.549 | 51.230 | 50.671 |
| miss, match | 18,558 bytes | 257 | offset | 54.012 | 52.448 | 52.888 |
| miss, match | 18,558 bytes | 263 | start | 51.120 | 52.684 | 52.285 |
| miss, match | 18,558 bytes | 263 | offset | 57.280 | 52.424 | 51.598 |
| miss, miss | Uncapped | 257 | start | 49.702 | 48.519 | 48.560 |
| miss, miss | Uncapped | 257 | offset | 50.551 | 50.201 | 49.117 |
| miss, miss | Uncapped | 263 | start | 50.657 | 54.456 | 49.094 |
| miss, miss | Uncapped | 263 | offset | 50.589 | 52.485 | 57.553 |
| miss, miss | 12,378 bytes | 257 | start | 54.651 | 56.636 | 52.630 |
| miss, miss | 12,378 bytes | 257 | offset | 54.322 | 54.464 | 55.135 |
| miss, miss | 12,378 bytes | 263 | start | 56.744 | 58.734 | 53.403 |
| miss, miss | 12,378 bytes | 263 | offset | 60.268 | 58.585 | 54.447 |
| miss, miss | 18,558 bytes | 257 | start | 51.244 | 51.474 | 58.349 |
| miss, miss | 18,558 bytes | 257 | offset | 52.818 | 51.612 | 51.998 |
| miss, miss | 18,558 bytes | 263 | start | 51.865 | 53.798 | 51.224 |
| miss, miss | 18,558 bytes | 263 | offset | 57.487 | 52.010 | 50.021 |

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Encoded fixtures were reused across read modes in each pass. Fresh processes varied library load order across passes. Passes a and b ran on CPU 1. Passes d and e ran on CPU 2. Passes f and g ran on CPU 3. Pass c ran on CPU 1. The five-vCPU host had a four-CPU cgroup budget, and the parallel exact suites initially shared CPU 0. The pooled ratio is the median of the baseline-to-candidate ratios across three seeds and all complete passes for that cap. Timing includes opening the file, hashing, membership, reads, framing, and replay. GCC 14.2.0 and Python 3.12.14 ran on an x86-64 KVM guest with an Intel Xeon Platinum 8573C.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `e634b49` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, later-separator, overlapping-period, tied-later-window, masked-witness, misleading-first-witness, misleading-later-witness, unresolved-third-window, moving-witness, misleading-scan, short-window-majority, tied-eight-row, tied-ten-row, empty-eight-row, empty-ten-row, sole-rival ten-row, one- or two-vote eight-row deficit, the one-, two-, and three-vote four-row deficit cases, the split four-row votes, the neutral four-row patterns, the positive four-row patterns, the shared later-witness patterns, the misleading intervening-witness patterns, and the shared earlier and later witness patterns. The uncapped grid uses all earlier workloads.

| Shared outcomes at 186 and 202 | Read mode | First period | Changed-row pattern | #210, µs | Bounded overlap filter, µs | 61-bit ratio | 62-bit ratio | 63-bit ratio |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| match, match | Uncapped | 257 | start | 79.520–80.801 | 46.808–47.828 | 1.696× | 1.712× | 1.702× |
| match, match | Uncapped | 257 | offset | 80.463–82.191 | 47.114–48.046 | 1.690× | 1.704× | 1.745× |
| match, match | Uncapped | 263 | start | 88.451–88.866 | 46.607–47.966 | 1.844× | 1.878× | 1.873× |
| match, match | Uncapped | 263 | offset | 87.348–89.126 | 46.962–47.641 | 1.870× | 1.870× | 1.863× |
| match, miss | Uncapped | 257 | start | 80.556–81.401 | 48.661–49.303 | 1.692× | 1.660× | 1.669× |
| match, miss | Uncapped | 257 | offset | 80.716–81.427 | 48.074–48.734 | 1.670× | 1.693× | 1.688× |
| match, miss | Uncapped | 263 | start | 88.416–89.658 | 47.866–49.093 | 1.846× | 1.810× | 1.817× |
| match, miss | Uncapped | 263 | offset | 87.589–90.096 | 48.242–49.055 | 1.817× | 1.843× | 1.817× |
| miss, match | Uncapped | 257 | start | 91.608–93.339 | 47.920–48.452 | 1.903× | 1.896× | 1.884× |
| miss, match | Uncapped | 257 | offset | 90.925–92.194 | 47.674–49.105 | 1.909× | 1.906× | 1.903× |
| miss, match | Uncapped | 263 | start | 91.445–92.000 | 48.238–48.832 | 1.899× | 1.882× | 1.896× |
| miss, match | Uncapped | 263 | offset | 91.264–93.535 | 47.745–49.441 | 1.910× | 1.926× | 1.865× |
| miss, miss | Uncapped | 257 | start | 91.011–93.745 | 48.043–49.384 | 1.913× | 1.877× | 1.874× |
| miss, miss | Uncapped | 257 | offset | 92.040–93.724 | 48.145–49.413 | 1.900× | 1.892× | 1.875× |
| miss, miss | Uncapped | 263 | start | 92.182–93.790 | 48.627–49.565 | 1.884× | 1.907× | 1.879× |
| miss, miss | Uncapped | 263 | offset | 91.558–92.537 | 48.281–48.349 | 1.872× | 1.881× | 1.889× |
| match, match | 12,378 bytes | 257 | start | 86.620–88.145 | 39.249–40.009 | 2.187× | 2.213× | 2.200× |
| match, match | 12,378 bytes | 257 | offset | 85.980–87.882 | 38.903–40.089 | 2.197× | 2.185× | 2.194× |
| match, match | 12,378 bytes | 263 | start | 102.131–105.255 | 39.613–39.921 | 2.598× | 2.620× | 2.570× |
| match, match | 12,378 bytes | 263 | offset | 100.763–104.310 | 39.173–39.423 | 2.605× | 2.611× | 2.559× |
| match, miss | 12,378 bytes | 257 | start | 88.629–89.410 | 41.090–41.694 | 2.143× | 2.165× | 2.176× |
| match, miss | 12,378 bytes | 257 | offset | 86.656–87.750 | 40.206–41.053 | 2.155× | 2.148× | 2.117× |
| match, miss | 12,378 bytes | 263 | start | 102.360–103.145 | 40.911–41.649 | 2.547× | 2.557× | 2.507× |
| match, miss | 12,378 bytes | 263 | offset | 100.865–102.322 | 40.088–41.261 | 2.529× | 2.516× | 2.533× |
| miss, match | 12,378 bytes | 257 | start | 101.841–103.356 | 40.886–41.354 | 2.533× | 2.509× | 2.522× |
| miss, match | 12,378 bytes | 257 | offset | 102.331–104.198 | 40.697–41.486 | 2.501× | 2.483× | 2.539× |
| miss, match | 12,378 bytes | 263 | start | 101.828–102.941 | 40.730–41.178 | 2.517× | 2.533× | 2.498× |
| miss, match | 12,378 bytes | 263 | offset | 101.895–103.989 | 40.852–41.117 | 2.533× | 2.488× | 2.524× |
| miss, miss | 12,378 bytes | 257 | start | 101.680–104.479 | 41.224–42.237 | 2.479× | 2.462× | 2.446× |
| miss, miss | 12,378 bytes | 257 | offset | 103.503–104.237 | 41.005–41.853 | 2.506× | 2.534× | 2.436× |
| miss, miss | 12,378 bytes | 263 | start | 102.031–104.762 | 41.067–41.706 | 2.501× | 2.496× | 2.487× |
| miss, miss | 12,378 bytes | 263 | offset | 102.305–103.285 | 41.214–42.175 | 2.514× | 2.495× | 2.453× |
| match, match | 18,558 bytes | 257 | start | 83.457–84.914 | 40.074–40.934 | 2.097× | 2.065× | 2.102× |
| match, match | 18,558 bytes | 257 | offset | 81.846–84.821 | 39.303–40.481 | 2.080× | 2.099× | 2.080× |
| match, match | 18,558 bytes | 263 | start | 94.815–95.502 | 39.482–40.433 | 2.370× | 2.354× | 2.412× |
| match, match | 18,558 bytes | 263 | offset | 94.138–96.156 | 39.781–40.567 | 2.358× | 2.353× | 2.370× |
| match, miss | 18,558 bytes | 257 | start | 83.327–84.993 | 40.251–42.147 | 2.024× | 2.054× | 2.079× |
| match, miss | 18,558 bytes | 257 | offset | 83.384–85.307 | 40.966–42.313 | 2.027× | 2.034× | 2.054× |
| match, miss | 18,558 bytes | 263 | start | 94.084–95.508 | 40.325–41.252 | 2.326× | 2.330× | 2.349× |
| match, miss | 18,558 bytes | 263 | offset | 94.661–95.370 | 40.946–41.523 | 2.313× | 2.318× | 2.295× |
| miss, match | 18,558 bytes | 257 | start | 96.096–98.318 | 40.846–41.403 | 2.338× | 2.361× | 2.341× |
| miss, match | 18,558 bytes | 257 | offset | 96.894–98.007 | 40.885–41.565 | 2.392× | 2.346× | 2.325× |
| miss, match | 18,558 bytes | 263 | start | 96.355–99.596 | 40.410–41.467 | 2.394× | 2.336× | 2.373× |
| miss, match | 18,558 bytes | 263 | offset | 96.688–97.845 | 41.415–41.601 | 2.404× | 2.349× | 2.349× |
| miss, miss | 18,558 bytes | 257 | start | 95.444–98.313 | 40.814–41.465 | 2.342× | 2.333× | 2.331× |
| miss, miss | 18,558 bytes | 257 | offset | 96.862–98.150 | 40.621–41.278 | 2.367× | 2.338× | 2.336× |
| miss, miss | 18,558 bytes | 263 | start | 96.227–98.229 | 40.644–41.575 | 2.351× | 2.325× | 2.328× |
| miss, miss | 18,558 bytes | 263 | offset | 96.682–97.792 | 42.035–42.238 | 2.325× | 2.345× | 2.324× |

All 144 target cells reached **1.660–2.620×** pooled throughput. The lowest pooled control was 0.9581×. The lowest individual control median was 0.773×. Of 32,025 individual control medians, 727 fell below 0.95×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #210 | Workload at the minimum |
| --- | ---: | ---: | --- |
| Uncapped | 1671 | 0.973× | `cycle97-seed-prefix-one`, 63 bits |
| 12,378 bytes | 1452 | 0.972× | `witnessmissmatch257-all-leading-periods-offset`, 61 bits |
| 18,558 bytes | 1452 | 0.958× | `witnessmatchmatch257-all-leading-periods-start`, 62 bits |

## Selection and exact proof

After an earlier shared match, the baseline nominee is the preferred period. After an earlier shared miss, it is the sole later nominee. A fitting later nominee preserves that baseline decision. If the sole later nominee fails the overlap check, compare the baseline nominee and the other eligible periods. Keep the baseline nominee if it fits. Otherwise select a unique fit, with the baseline nominee retained when there are zero or multiple fits.

The filter uses exact equality over each period's full aligned overlap, with a four-change budget. The full seed and each changed row are independently verified before retention. The four fixture families have four, five, or six changed rows in retained replay depending on the number of shared misses, within the existing seven-row budget.

## Verification and limits

The instrumented UBSan reader agreed with affine replay on 4,032 target decisions across all seeds and caps 0, 37, 12,378, and 18,558. Instrumentation verified both overlap ties, the fitting sole later match, rejected hints, invalid seed and changed rows, shorter recurrences, partial pipes, both retained slots, a single proof attempt per refill, and the 24,720-byte staging array. Overlapping unread bytes were exercised at caps 0 and 18,558. Another 576 direct neither-fit probes preserved the baseline nomination across both retained preferences. All 53 unit tests passed.

All 13,725 prior stream decisions matched PR #210. In 108 prior `masked` streams, the overlap filter checked the original nominee and kept it. The overlap-only counters changed in those streams. The remaining prior counters matched, including the seven-difference replay path exercised by 108 prior streams.

The full uncapped UBSan suite passed at all three field widths. Run it with the following command.

```sh
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py \
    --read-ahead --sanitize --checks-only
```

These timing results cover synthetic 512-row streams at the tested field widths, period schedules, and read request limits. The paired ratios compare the two readers within each sweep. Absolute latencies varied between the standalone baseline and the matched sweeps.

## Next checkpoint

Make the later witness uniquely favor the intended period after an earlier shared match. Verify when the preferred nomination remains in effect despite that fitting later witness, then capture the paired baseline before refining that path.
