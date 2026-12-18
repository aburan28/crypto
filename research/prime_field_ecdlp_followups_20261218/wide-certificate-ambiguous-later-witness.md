# Exact retention after an ambiguous later witness

For each record, 257, 260, and 263 pass the two corroboration windows. One of the extreme periods is the intended period. The opposite extreme is the sole earlier witness match, and the later witness matches both the intended period and period 260. Only the intended period fits the four-difference aligned overlap budget.

For overlap `m = rows - 263`, the corroboration windows start at `floor(m/2)` and `m - 4`. The two witness windows start at `floor(3m/4)` and `floor(7m/8)`. Both rival periods match the leading anchors and the corroboration windows. The fixture construction assigns distinct valid rows to the connected components of those required equalities. A changed row immediately after the middle window prevents the short stride induced by the three-unit spacing from passing both corroboration windows.

## Baseline and acceptance criteria

Independently verify 2,304 target records and capture 144 baseline timing cells against PR #219 before changing selection. Use 399, 411, 423, and 435 record rows, both 257/263 template orders, both changed-row patterns, 61–63-bit fields, and caps of 0, 12,378, and 18,558 bytes. Preserve the earlier nomination when it fits or the alternatives provide no unique fit. Require full arithmetic proof, both retained slots, one proof attempt per refill, and 24,720 staging bytes. Compare malformed rows, rejected hints, shorter recurrences, overlapping unread bytes, and partial reads with affine replay under UBSan. Require 1.25× pooled target throughput and 0.95× per pooled prior control, including all 144 PR #219 target cells.

## Baseline observations

All 2,304 target records passed the independent geometry checks and affine replay. The long anchor found exactly three matching periods, and the two corroboration windows agreed for all three. Only the opposite retained period matched the earlier witness. Only the intended period and period 260 matched the later witness, and only the intended period fit the four-difference budget.

All 576 direct selector probes in PR #219 kept the earlier rival. The independent UBSan build agreed with affine replay on 2,160 decisions across the three read caps. All 1,008 prior fixture batches from five short-window families produced identical rows to PR #219.

Build the PR #219 verifier at `6f19748cdeb1f07f20f0b122c2d6603a4dcda485` separately using the final reader from `compile_checks` with reciprocal division and membership, exceptional reciprocal checks, tangent caching, segment policy, streaming, and read-ahead. Use seeds 133–135 and this branch's fixtures. Cell medians pool the three seed medians from 15 groups of eight decisions with rotating reader order. Timing used CPU 2, GCC 14.2.0, and Python 3.12.14 on an Intel Xeon Platinum 8573C.

The 144 cell medians ranged from 103.959 to 244.568 µs per 16-record stream. Evaluate the throughput gates with fresh paired baseline and candidate timings.

| Rows per record | Read cap | First period | Changed-row pattern | 61 bits, µs | 62 bits, µs | 63 bits, µs |
| --- | --- | ---: | --- | ---: | ---: | ---: |
| 399 | Uncapped | 257 | start | 110.463 | 115.398 | 165.518 |
| 399 | Uncapped | 257 | offset | 107.477 | 116.638 | 139.977 |
| 399 | Uncapped | 263 | start | 107.564 | 112.625 | 150.619 |
| 399 | Uncapped | 263 | offset | 103.959 | 110.453 | 150.012 |
| 399 | 12,378 bytes | 257 | start | 122.041 | 119.753 | 140.504 |
| 399 | 12,378 bytes | 257 | offset | 119.033 | 125.004 | 143.463 |
| 399 | 12,378 bytes | 263 | start | 117.230 | 129.147 | 161.321 |
| 399 | 12,378 bytes | 263 | offset | 114.617 | 114.463 | 201.324 |
| 399 | 18,558 bytes | 257 | start | 119.395 | 123.209 | 182.003 |
| 399 | 18,558 bytes | 257 | offset | 113.642 | 122.635 | 153.156 |
| 399 | 18,558 bytes | 263 | start | 120.864 | 121.934 | 183.156 |
| 399 | 18,558 bytes | 263 | offset | 122.150 | 116.485 | 194.806 |
| 411 | Uncapped | 257 | start | 112.490 | 115.805 | 162.249 |
| 411 | Uncapped | 257 | offset | 116.845 | 117.560 | 136.119 |
| 411 | Uncapped | 263 | start | 110.733 | 120.444 | 201.556 |
| 411 | Uncapped | 263 | offset | 117.677 | 107.797 | 179.268 |
| 411 | 12,378 bytes | 257 | start | 124.809 | 124.874 | 203.657 |
| 411 | 12,378 bytes | 257 | offset | 121.931 | 124.310 | 162.547 |
| 411 | 12,378 bytes | 263 | start | 123.064 | 125.076 | 153.075 |
| 411 | 12,378 bytes | 263 | offset | 125.444 | 117.003 | 175.104 |
| 411 | 18,558 bytes | 257 | start | 119.993 | 123.279 | 195.815 |
| 411 | 18,558 bytes | 257 | offset | 121.016 | 119.860 | 139.689 |
| 411 | 18,558 bytes | 263 | start | 123.222 | 120.328 | 141.335 |
| 411 | 18,558 bytes | 263 | offset | 125.147 | 116.931 | 191.292 |
| 423 | Uncapped | 257 | start | 112.629 | 113.816 | 147.899 |
| 423 | Uncapped | 257 | offset | 112.652 | 121.426 | 151.046 |
| 423 | Uncapped | 263 | start | 106.841 | 112.572 | 152.150 |
| 423 | Uncapped | 263 | offset | 116.519 | 114.131 | 189.508 |
| 423 | 12,378 bytes | 257 | start | 122.537 | 127.963 | 244.568 |
| 423 | 12,378 bytes | 257 | offset | 119.844 | 128.139 | 153.203 |
| 423 | 12,378 bytes | 263 | start | 126.162 | 134.297 | 201.065 |
| 423 | 12,378 bytes | 263 | offset | 133.668 | 127.565 | 139.605 |
| 423 | 18,558 bytes | 257 | start | 123.289 | 128.637 | 139.908 |
| 423 | 18,558 bytes | 257 | offset | 119.903 | 125.456 | 178.674 |
| 423 | 18,558 bytes | 263 | start | 119.224 | 129.923 | 148.428 |
| 423 | 18,558 bytes | 263 | offset | 124.650 | 123.140 | 165.625 |
| 435 | Uncapped | 257 | start | 118.363 | 118.900 | 154.892 |
| 435 | Uncapped | 257 | offset | 117.754 | 118.467 | 156.149 |
| 435 | Uncapped | 263 | start | 120.339 | 109.007 | 168.122 |
| 435 | Uncapped | 263 | offset | 123.356 | 117.752 | 149.832 |
| 435 | 12,378 bytes | 257 | start | 128.009 | 133.635 | 157.787 |
| 435 | 12,378 bytes | 257 | offset | 124.183 | 128.506 | 189.212 |
| 435 | 12,378 bytes | 263 | start | 129.295 | 131.156 | 182.846 |
| 435 | 12,378 bytes | 263 | offset | 131.072 | 139.754 | 199.353 |
| 435 | 18,558 bytes | 257 | start | 130.317 | 130.078 | 165.395 |
| 435 | 18,558 bytes | 257 | offset | 128.752 | 119.116 | 195.421 |
| 435 | 18,558 bytes | 263 | start | 126.638 | 124.480 | 156.046 |
| 435 | 18,558 bytes | 263 | offset | 123.586 | 139.960 | 181.416 |

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Encoded fixtures were reused across read modes in each pass. Fresh processes varied library load order across passes. Pass a ran on CPU 1. Pass b ran on CPU 1. Pass c ran on CPU 3. Pass d ran on CPU 2. Pass e ran on CPU 2. Pass f ran on CPU 3. Pass g ran on CPU 1. The five-vCPU host had a four-CPU cgroup budget, and the exact suites ran on CPU 0. The pooled ratio is the median of the baseline-to-candidate ratios across three seeds and all complete passes for that cap. Timing includes opening the file, hashing, membership, reads, framing, and replay. GCC 14.2.0 and Python 3.12.14 ran on an x86-64 KVM guest with an Intel Xeon Platinum 8573C.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `6f19748` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, later-separator, overlapping-period, tied-later-window, masked-witness, misleading-first-witness, misleading-later-witness, unresolved-third-window, moving-witness, misleading-scan, short-window-majority, tied-eight-row, tied-ten-row, empty-eight-row, empty-ten-row, sole-rival ten-row, one- or two-vote eight-row deficit, the one-, two-, and three-vote four-row deficit cases, the split four-row votes, the neutral four-row patterns, the positive four-row patterns, the shared later-witness patterns, the misleading intervening-witness patterns, the shared earlier and later witness patterns, the misleading sole later-witness patterns, the overlooked fitting later-witness patterns, the misleading later-rival intervening-window patterns, the agreeing-rival patterns, the short-overlap patterns, the short deciding-window patterns, the short fallback-scan patterns, the short scan-extension patterns, and the short scan-continuation patterns. The uncapped grid uses all earlier workloads.

| Rows per record | Read mode | First period | Changed-row pattern | #219, µs | Bounded overlap filter, µs | 61-bit ratio | 62-bit ratio | 63-bit ratio |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 399 | Uncapped | 257 | start | 100.983–106.865 | 48.639–51.851 | 2.057× | 2.052× | 2.053× |
| 399 | Uncapped | 257 | offset | 102.237–106.380 | 48.768–50.831 | 2.050× | 2.108× | 2.110× |
| 399 | Uncapped | 263 | start | 100.590–105.224 | 48.006–52.349 | 2.032× | 2.073× | 2.072× |
| 399 | Uncapped | 263 | offset | 101.608–104.561 | 48.512–50.424 | 2.081× | 2.081× | 2.050× |
| 411 | Uncapped | 257 | start | 105.753–111.385 | 50.126–51.438 | 2.076× | 2.081× | 2.120× |
| 411 | Uncapped | 257 | offset | 106.731–108.587 | 49.573–51.168 | 2.100× | 2.082× | 2.097× |
| 411 | Uncapped | 263 | start | 104.348–110.324 | 50.157–50.706 | 2.115× | 2.084× | 2.108× |
| 411 | Uncapped | 263 | offset | 104.366–112.053 | 50.588–52.006 | 2.095× | 2.100× | 2.101× |
| 423 | Uncapped | 257 | start | 107.166–110.796 | 49.856–51.714 | 2.115× | 2.143× | 2.141× |
| 423 | Uncapped | 257 | offset | 105.702–110.734 | 50.027–51.915 | 2.043× | 2.112× | 2.122× |
| 423 | Uncapped | 263 | start | 105.877–111.775 | 50.452–52.702 | 2.098× | 2.105× | 2.072× |
| 423 | Uncapped | 263 | offset | 106.314–110.279 | 50.244–51.864 | 2.100× | 2.141× | 2.112× |
| 435 | Uncapped | 257 | start | 108.103–113.471 | 49.847–51.806 | 2.165× | 2.145× | 2.140× |
| 435 | Uncapped | 257 | offset | 107.614–114.803 | 50.328–52.610 | 2.141× | 2.135× | 2.122× |
| 435 | Uncapped | 263 | start | 106.014–114.092 | 50.081–52.721 | 2.152× | 2.154× | 2.139× |
| 435 | Uncapped | 263 | offset | 106.289–112.886 | 51.213–52.343 | 2.118× | 2.087× | 2.128× |
| 399 | 12,378 bytes | 257 | start | 114.871–117.072 | 42.094–44.377 | 2.699× | 2.705× | 2.728× |
| 399 | 12,378 bytes | 257 | offset | 113.232–113.591 | 42.463–42.976 | 2.716× | 2.680× | 2.656× |
| 399 | 12,378 bytes | 263 | start | 112.534–115.152 | 42.414–43.502 | 2.663× | 2.636× | 2.667× |
| 399 | 12,378 bytes | 263 | offset | 113.327–114.685 | 42.107–43.023 | 2.680× | 2.678× | 2.653× |
| 411 | 12,378 bytes | 257 | start | 114.547–119.285 | 42.678–43.702 | 2.724× | 2.649× | 2.676× |
| 411 | 12,378 bytes | 257 | offset | 115.266–118.809 | 43.030–45.402 | 2.713× | 2.687× | 2.692× |
| 411 | 12,378 bytes | 263 | start | 116.756–118.205 | 42.981–43.668 | 2.701× | 2.661× | 2.656× |
| 411 | 12,378 bytes | 263 | offset | 116.890–118.352 | 43.525–44.118 | 2.702× | 2.690× | 2.668× |
| 423 | 12,378 bytes | 257 | start | 118.153–121.488 | 42.624–43.461 | 2.747× | 2.752× | 2.782× |
| 423 | 12,378 bytes | 257 | offset | 114.915–119.148 | 42.283–44.231 | 2.680× | 2.693× | 2.703× |
| 423 | 12,378 bytes | 263 | start | 118.367–120.512 | 42.431–45.116 | 2.751× | 2.749× | 2.675× |
| 423 | 12,378 bytes | 263 | offset | 117.317–121.259 | 43.059–44.369 | 2.724× | 2.731× | 2.771× |
| 435 | 12,378 bytes | 257 | start | 119.863–122.080 | 42.516–44.559 | 2.792× | 2.792× | 2.778× |
| 435 | 12,378 bytes | 257 | offset | 118.043–120.666 | 42.810–44.106 | 2.767× | 2.795× | 2.726× |
| 435 | 12,378 bytes | 263 | start | 118.933–120.811 | 42.822–44.117 | 2.786× | 2.743× | 2.792× |
| 435 | 12,378 bytes | 263 | offset | 119.018–122.074 | 42.567–44.566 | 2.778× | 2.818× | 2.771× |
| 399 | 18,558 bytes | 257 | start | 112.097–115.181 | 42.558–43.515 | 2.647× | 2.618× | 2.618× |
| 399 | 18,558 bytes | 257 | offset | 111.752–113.425 | 42.011–43.038 | 2.662× | 2.640× | 2.673× |
| 399 | 18,558 bytes | 263 | start | 113.464–114.617 | 42.729–43.575 | 2.629× | 2.636× | 2.655× |
| 399 | 18,558 bytes | 263 | offset | 109.266–116.541 | 42.955–44.598 | 2.608× | 2.632× | 2.645× |
| 411 | 18,558 bytes | 257 | start | 114.133–115.703 | 43.137–44.232 | 2.699× | 2.701× | 2.629× |
| 411 | 18,558 bytes | 257 | offset | 112.059–117.606 | 43.310–44.259 | 2.648× | 2.635× | 2.683× |
| 411 | 18,558 bytes | 263 | start | 112.811–120.071 | 42.671–42.921 | 2.681× | 2.691× | 2.692× |
| 411 | 18,558 bytes | 263 | offset | 115.091–115.803 | 44.317–45.987 | 2.634× | 2.663× | 2.646× |
| 423 | 18,558 bytes | 257 | start | 116.831–120.281 | 42.157–43.196 | 2.757× | 2.758× | 2.752× |
| 423 | 18,558 bytes | 257 | offset | 115.689–117.618 | 42.821–44.296 | 2.667× | 2.659× | 2.694× |
| 423 | 18,558 bytes | 263 | start | 115.803–120.749 | 43.634–44.274 | 2.715× | 2.669× | 2.745× |
| 423 | 18,558 bytes | 263 | offset | 117.838–123.624 | 42.989–45.230 | 2.732× | 2.688× | 2.656× |
| 435 | 18,558 bytes | 257 | start | 118.359–122.400 | 43.544–44.011 | 2.750× | 2.773× | 2.738× |
| 435 | 18,558 bytes | 257 | offset | 120.184–121.091 | 44.125–45.714 | 2.740× | 2.716× | 2.719× |
| 435 | 18,558 bytes | 263 | start | 118.997–122.787 | 42.559–44.777 | 2.769× | 2.737× | 2.759× |
| 435 | 18,558 bytes | 263 | offset | 118.296–120.303 | 42.455–43.520 | 2.772× | 2.723× | 2.745× |

All 144 target cells reached **2.032–2.818×** pooled throughput. The lowest pooled control was 0.9609×. The lowest individual control median was 0.632×. Of 41,097 individual control medians, 2,263 fell below 0.95×. The minimum came from pass c, 18,558 bytes, `neutralmatchmatchmatch257-all-leading-periods-offset` at 62 bits. That cell pooled to 0.9978×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #219 | Workload at the minimum |
| --- | ---: | ---: | --- |
| Uncapped | 2103 | 0.963× | `scan160263-all-leading-periods-offset`, 61 bits |
| 12,378 bytes | 1884 | 0.961× | `zero136263-all-leading-periods-start`, 62 bits |
| 18,558 bytes | 1884 | 0.963× | `span136257-all-leading-periods-start`, 63 bits |

## Selection and exact proof

When the earlier witness names one period and the later witness matches two alternatives, the selector now checks exact overlaps. It keeps the earlier nomination if that period fits, or if neither alternative fits, or if both alternatives fit. It changes the nomination only when the earlier period fails and exactly one corroborated alternative meets the four-difference budget.

The overlap result selects the candidate for retention. The seed and changed rows still require full arithmetic proof before either retained slot changes.

## Verification and limits

The instrumented UBSan build passed 576 paired target probes and 1,728 paired control probes across all seeds and held periods. The controls covered a fitting earlier nominee, no fitting period, and two fitting alternatives. All three kept the earlier nomination. The control fixtures preserved the same witness outcomes, and their exact overlap counts were checked independently before each native probe.

All 4,032 primary stream decisions agreed with affine replay at read caps of 0, 37, 12,378, and 18,558 bytes. Replay also covered 1,008 additional control and rejected-hint decisions and 18 partial-pipe cases. Instrumentation checked both retained slots, one proof attempt per refill, the 24,720-byte staging array, and preservation of retained state and unread bytes on rejected hints. All four target sizes exercised both slots at all timing caps and overlapping unread bytes at caps of 0 and 18,558 bytes. Exact replay included malformed seed and tail rows, shorter recurrences, and truncated headers and bodies.

All 17,613 prior stream decisions and instrumented counters matched PR #219, including 432 seed observations from its 144 target cells. All 108 prior streams with seven retained replay differences continued to exercise that path. All 53 repository and tracking-tool unit tests passed.

The full uncapped UBSan replay suite passed across all three field widths. Run it with this command.

```sh
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py \
    --read-ahead --sanitize --checks-only
```

Each pooled timing cell includes 21 paired seed observations from seven complete passes. All observations were retained. Treating each logged time as rounded to the nearest 0.001 µs puts the lowest pooled control at or above 0.960879× and the lowest target at or above 2.031628×. Individual pass medians varied substantially. These throughput estimates apply to the synthetic lengths, widths, and read caps tested here. The standalone baseline was excluded from the acceptance pool.

## Next checkpoint

Test whether a corroborated short stride can hide a fitting long period. Predeclare 144 synthetic timing cells spanning 399-, 411-, 423-, and 435-row records, short strides 97 and 128, both 257/263 retained-template orders, 61–63-bit fields, and the same three read caps. Make the short stride pass the leading prefix and both corroboration windows while exceeding four aligned differences. Require the intended long period to be the sole long fit under the four-difference budget. A short-stride proof with at most two changed rows can induce at most four adjacent aligned differences, since each changed row affects at most two comparisons. Exercise controls where the short stride can be proved and must retain priority. Independently verify 2,304 target records and capture the PR #220 baseline before changing selection.
