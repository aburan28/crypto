# Exact retention when a short aligned seed is incomplete

A refresh can prefer stride 255 or 256 even when the record ends before the second aligned copy is complete. The required lengths are 510 and 512 rows. The target records have 499, 503, 507, or 509 rows. Their short stride passes both corroboration windows. Long period 257 has the sole aligned overlap within four differing rows, and rival period 263 also passes corroboration.

The two target templates repeat every 257 rows and have disjoint valid certificate rows. For short stride 255, the four-row anchor also occurs two positions earlier and six positions later in the template. Its alternating rows prevent the fixed stride-256 probe from shadowing the scan. For short stride 256, the first anchor is constant across the extra row needed to the left. A separate run distinguishes the remaining long overlaps. Two valid replacements at rows 248 and 249 vary each record. The common later corroboration windows continue to match.

The positive controls have a complete 510- or 512-row aligned seed, exactly four adjacent differences, and the required leading and late recurrence windows. A separate row change in the 255-row controls prevents an earlier scanned alias while preserving the held long-period anchor.

## Acceptance criteria

Independently verify 2,304 target records and capture 144 timing cells against PR #222 before changing selection. Cross both short strides, both template orders, three field widths of 61–63 bits, and read caps of 0, 12,378, and 18,558 bytes. Preserve priority for complete short seeds within the aligned proof budget. Preserve full arithmetic proof, both retained slots, one attempt per refill, and 24,720 staging bytes. Check malformed records, rejected hints, overlapping unread bytes, and partial reads against affine replay under UBSan. Require 1.25× pooled target throughput and 0.95× per pooled prior control, including all PR #222 targets.

## Baseline observations

All 2,304 target records passed independent geometry and affine replay. Strides 255 and 256 passed their prefix and corroboration checks without enough rows for a complete second aligned seed. Both long periods passed corroboration, and only period 257 fit the long overlap budget.

All 288 refresh probes in PR #222 selected the corroborated short stride. All 288 cold probes selected period 257. The 36 controls with a complete aligned seed and exactly four adjacent differences preserved short-stride priority and passed affine replay. The independent UBSan baseline agreed with affine replay on 2,160 decisions across all caps.

Build the PR #222 verifier at `87bc334d2a53de2170544970bca8d8b0b196d7bc` separately using the final reader from `compile_checks` with reciprocal division and membership, exceptional reciprocal checks, tangent caching, segment policy, streaming, and read-ahead. Use seeds 133–135 and this branch's fixtures. Cell medians pool the three seed medians from 15 groups of eight decisions with rotating reader order. Timing used CPU 1, GCC 14.2.0, and Python 3.12.14 on an Intel Xeon Platinum 8573C.

The 144 cell medians ranged from 31.840 to 40.875 µs per 16-record stream. Evaluate the throughput gates with fresh paired baseline and candidate timings.

| Rows per record | Read cap | First template | Short stride | 61 bits, µs | 62 bits, µs | 63 bits, µs |
| --- | --- | ---: | --- | ---: | ---: | ---: |
| 499 | Uncapped | 0 | 255 | 32.782 | 35.253 | 34.882 |
| 499 | Uncapped | 0 | 256 | 36.905 | 37.078 | 36.856 |
| 499 | Uncapped | 1 | 255 | 33.073 | 36.552 | 33.097 |
| 499 | Uncapped | 1 | 256 | 38.953 | 36.394 | 36.355 |
| 499 | 12,378 bytes | 0 | 255 | 33.345 | 32.752 | 32.788 |
| 499 | 12,378 bytes | 0 | 256 | 34.213 | 32.309 | 32.747 |
| 499 | 12,378 bytes | 1 | 255 | 33.225 | 35.557 | 35.026 |
| 499 | 12,378 bytes | 1 | 256 | 34.350 | 32.753 | 34.333 |
| 499 | 18,558 bytes | 0 | 255 | 32.075 | 32.263 | 34.433 |
| 499 | 18,558 bytes | 0 | 256 | 34.800 | 32.042 | 31.840 |
| 499 | 18,558 bytes | 1 | 255 | 34.485 | 34.079 | 35.570 |
| 499 | 18,558 bytes | 1 | 256 | 32.035 | 31.912 | 34.106 |
| 503 | Uncapped | 0 | 255 | 35.075 | 34.905 | 35.400 |
| 503 | Uncapped | 0 | 256 | 37.697 | 37.739 | 34.890 |
| 503 | Uncapped | 1 | 255 | 37.048 | 35.383 | 35.170 |
| 503 | Uncapped | 1 | 256 | 36.992 | 38.525 | 37.488 |
| 503 | 12,378 bytes | 0 | 255 | 33.599 | 33.341 | 33.367 |
| 503 | 12,378 bytes | 0 | 256 | 34.151 | 34.139 | 34.554 |
| 503 | 12,378 bytes | 1 | 255 | 35.308 | 37.164 | 33.366 |
| 503 | 12,378 bytes | 1 | 256 | 35.101 | 34.736 | 34.868 |
| 503 | 18,558 bytes | 0 | 255 | 34.272 | 35.336 | 32.905 |
| 503 | 18,558 bytes | 0 | 256 | 36.240 | 33.879 | 33.179 |
| 503 | 18,558 bytes | 1 | 255 | 35.653 | 34.595 | 33.246 |
| 503 | 18,558 bytes | 1 | 256 | 34.695 | 34.371 | 33.345 |
| 507 | Uncapped | 0 | 255 | 34.171 | 34.064 | 33.803 |
| 507 | Uncapped | 0 | 256 | 36.859 | 37.069 | 38.188 |
| 507 | Uncapped | 1 | 255 | 34.183 | 36.505 | 33.898 |
| 507 | Uncapped | 1 | 256 | 37.493 | 37.542 | 39.382 |
| 507 | 12,378 bytes | 0 | 255 | 35.844 | 34.189 | 35.857 |
| 507 | 12,378 bytes | 0 | 256 | 33.511 | 35.190 | 33.157 |
| 507 | 12,378 bytes | 1 | 255 | 33.948 | 34.182 | 35.673 |
| 507 | 12,378 bytes | 1 | 256 | 36.333 | 37.023 | 34.830 |
| 507 | 18,558 bytes | 0 | 255 | 35.840 | 35.913 | 34.933 |
| 507 | 18,558 bytes | 0 | 256 | 32.621 | 32.605 | 34.564 |
| 507 | 18,558 bytes | 1 | 255 | 35.008 | 35.347 | 33.241 |
| 507 | 18,558 bytes | 1 | 256 | 32.783 | 34.907 | 34.412 |
| 509 | Uncapped | 0 | 255 | 36.349 | 35.865 | 36.244 |
| 509 | Uncapped | 0 | 256 | 37.253 | 35.357 | 37.463 |
| 509 | Uncapped | 1 | 255 | 35.623 | 35.769 | 40.875 |
| 509 | Uncapped | 1 | 256 | 37.781 | 38.466 | 37.553 |
| 509 | 12,378 bytes | 0 | 255 | 34.020 | 33.810 | 33.646 |
| 509 | 12,378 bytes | 0 | 256 | 34.000 | 34.632 | 34.853 |
| 509 | 12,378 bytes | 1 | 255 | 35.378 | 33.607 | 34.173 |
| 509 | 12,378 bytes | 1 | 256 | 35.145 | 33.591 | 35.640 |
| 509 | 18,558 bytes | 0 | 255 | 33.106 | 34.206 | 33.096 |
| 509 | 18,558 bytes | 0 | 256 | 32.711 | 34.600 | 32.822 |
| 509 | 18,558 bytes | 1 | 255 | 35.445 | 35.401 | 33.191 |
| 509 | 18,558 bytes | 1 | 256 | 32.799 | 37.340 | 34.326 |

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Encoded fixtures were reused across read modes in each pass. Fresh processes varied library load order across passes. Pass a ran on CPU 1. Pass b ran on CPU 1. Pass c ran on CPU 3. Pass d ran on CPU 2. Pass e ran on CPU 2. Pass f ran on CPU 3. Pass g ran on CPU 1. The five-vCPU host had a four-CPU cgroup budget, and the exact suites ran on CPUs 0 and 2. The pooled ratio is the median of the baseline-to-candidate ratios across three seeds and all complete passes for that cap. Timing includes opening the file, hashing, membership, reads, framing, and replay. GCC 14.2.0 and Python 3.12.14 ran on an x86-64 KVM guest with an Intel Xeon Platinum 8573C.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `87bc334` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, later-separator, overlapping-period, tied-later-window, masked-witness, misleading-first-witness, misleading-later-witness, unresolved-third-window, moving-witness, misleading-scan, short-window-majority, tied-eight-row, tied-ten-row, empty-eight-row, empty-ten-row, sole-rival ten-row, one- or two-vote eight-row deficit, the one-, two-, and three-vote four-row deficit cases, the split four-row votes, the neutral four-row patterns, the positive four-row patterns, the shared later-witness patterns, the misleading intervening-witness patterns, the shared earlier and later witness patterns, the misleading sole later-witness patterns, the overlooked fitting later-witness patterns, the misleading later-rival intervening-window patterns, the agreeing-rival patterns, the short-overlap patterns, the short deciding-window patterns, the short fallback-scan patterns, the short scan-extension patterns, the short scan-continuation patterns, the ambiguous later-witness patterns, all PR #221 target cells, and all 144 PR #222 target cells. The uncapped grid uses all earlier workloads.

| Rows per record | Read mode | First template | Short stride | #222, µs | Seed-length check, µs | 61-bit ratio | 62-bit ratio | 63-bit ratio |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 499 | Uncapped | 0 | 255 | 62.784–64.376 | 38.481–39.188 | 1.616× | 1.644× | 1.622× |
| 499 | Uncapped | 0 | 256 | 64.345–67.693 | 40.812–42.176 | 1.585× | 1.610× | 1.606× |
| 499 | Uncapped | 1 | 255 | 63.338–63.637 | 38.442–39.465 | 1.640× | 1.633× | 1.631× |
| 499 | Uncapped | 1 | 256 | 65.799–67.492 | 40.649–41.933 | 1.643× | 1.596× | 1.589× |
| 503 | Uncapped | 0 | 255 | 65.136–66.035 | 39.116–39.800 | 1.665× | 1.635× | 1.657× |
| 503 | Uncapped | 0 | 256 | 67.027–69.538 | 41.224–42.777 | 1.621× | 1.607× | 1.597× |
| 503 | Uncapped | 1 | 255 | 63.291–67.520 | 38.604–40.942 | 1.646× | 1.698× | 1.653× |
| 503 | Uncapped | 1 | 256 | 64.501–70.563 | 40.970–43.935 | 1.597× | 1.610× | 1.582× |
| 507 | Uncapped | 0 | 255 | 65.951–67.221 | 40.198–40.661 | 1.650× | 1.601× | 1.635× |
| 507 | Uncapped | 0 | 256 | 67.295–67.372 | 43.276–43.786 | 1.556× | 1.547× | 1.565× |
| 507 | Uncapped | 1 | 255 | 66.156–67.781 | 40.558–41.478 | 1.612× | 1.626× | 1.626× |
| 507 | Uncapped | 1 | 256 | 67.488–70.293 | 42.735–43.492 | 1.593× | 1.583× | 1.582× |
| 509 | Uncapped | 0 | 255 | 64.647–66.449 | 40.641–41.407 | 1.616× | 1.598× | 1.612× |
| 509 | Uncapped | 0 | 256 | 66.397–68.375 | 42.423–43.469 | 1.587× | 1.579× | 1.551× |
| 509 | Uncapped | 1 | 255 | 66.872–68.079 | 40.635–42.009 | 1.618× | 1.612× | 1.615× |
| 509 | Uncapped | 1 | 256 | 67.172–68.726 | 43.176–43.618 | 1.559× | 1.550× | 1.580× |
| 499 | 12,378 bytes | 0 | 255 | 60.595–63.610 | 32.508–34.318 | 1.839× | 1.927× | 1.940× |
| 499 | 12,378 bytes | 0 | 256 | 62.003–64.997 | 32.867–35.788 | 1.868× | 1.897× | 1.878× |
| 499 | 12,378 bytes | 1 | 255 | 62.727–64.987 | 32.731–34.122 | 1.946× | 1.873× | 1.952× |
| 499 | 12,378 bytes | 1 | 256 | 61.757–65.112 | 32.452–34.138 | 1.894× | 1.863× | 1.918× |
| 503 | 12,378 bytes | 0 | 255 | 64.247–65.070 | 33.011–34.902 | 1.894× | 1.887× | 1.926× |
| 503 | 12,378 bytes | 0 | 256 | 61.874–64.454 | 32.429–34.222 | 1.930× | 1.829× | 1.906× |
| 503 | 12,378 bytes | 1 | 255 | 63.774–68.061 | 33.100–34.821 | 1.946× | 1.984× | 1.885× |
| 503 | 12,378 bytes | 1 | 256 | 62.013–67.552 | 33.515–33.680 | 2.020× | 1.948× | 1.881× |
| 507 | 12,378 bytes | 0 | 255 | 63.910–67.691 | 34.544–36.785 | 1.907× | 1.859× | 1.896× |
| 507 | 12,378 bytes | 0 | 256 | 63.687–64.463 | 34.812–36.792 | 1.806× | 1.830× | 1.844× |
| 507 | 12,378 bytes | 1 | 255 | 65.425–68.172 | 35.427–36.684 | 1.864× | 1.872× | 1.875× |
| 507 | 12,378 bytes | 1 | 256 | 64.976–67.548 | 34.925–35.770 | 1.878× | 1.868× | 1.885× |
| 509 | 12,378 bytes | 0 | 255 | 63.904–65.775 | 34.364–35.161 | 1.883× | 1.884× | 1.885× |
| 509 | 12,378 bytes | 0 | 256 | 64.959–67.236 | 34.586–34.720 | 1.905× | 1.859× | 1.847× |
| 509 | 12,378 bytes | 1 | 255 | 65.940–67.757 | 34.974–36.050 | 1.868× | 1.890× | 1.914× |
| 509 | 12,378 bytes | 1 | 256 | 65.189–66.754 | 34.481–35.817 | 1.883× | 1.895× | 1.905× |
| 499 | 18,558 bytes | 0 | 255 | 60.351–61.885 | 32.002–32.418 | 1.852× | 1.910× | 1.944× |
| 499 | 18,558 bytes | 0 | 256 | 60.871–62.748 | 31.872–33.446 | 1.886× | 1.907× | 1.816× |
| 499 | 18,558 bytes | 1 | 255 | 61.754–63.543 | 32.240–33.340 | 1.934× | 1.876× | 1.939× |
| 499 | 18,558 bytes | 1 | 256 | 60.665–62.994 | 31.941–32.408 | 1.909× | 1.854× | 1.897× |
| 503 | 18,558 bytes | 0 | 255 | 62.484–65.669 | 32.129–33.450 | 1.939× | 1.863× | 1.921× |
| 503 | 18,558 bytes | 0 | 256 | 61.075–63.978 | 31.569–34.089 | 1.900× | 1.842× | 1.902× |
| 503 | 18,558 bytes | 1 | 255 | 62.518–66.210 | 32.623–33.862 | 1.950× | 1.926× | 1.877× |
| 503 | 18,558 bytes | 1 | 256 | 60.068–65.127 | 32.472–33.371 | 1.992× | 1.883× | 1.872× |
| 507 | 18,558 bytes | 0 | 255 | 61.980–65.030 | 33.675–34.962 | 1.897× | 1.839× | 1.826× |
| 507 | 18,558 bytes | 0 | 256 | 61.694–63.086 | 33.426–33.563 | 1.851× | 1.854× | 1.835× |
| 507 | 18,558 bytes | 1 | 255 | 62.919–64.970 | 33.136–34.530 | 1.857× | 1.861× | 1.813× |
| 507 | 18,558 bytes | 1 | 256 | 63.689–65.846 | 34.222–35.176 | 1.859× | 1.813× | 1.858× |
| 509 | 18,558 bytes | 0 | 255 | 62.480–64.680 | 33.224–33.760 | 1.885× | 1.887× | 1.851× |
| 509 | 18,558 bytes | 0 | 256 | 62.154–62.683 | 33.181–33.405 | 1.859× | 1.876× | 1.878× |
| 509 | 18,558 bytes | 1 | 255 | 62.552–65.183 | 33.047–35.037 | 1.856× | 1.808× | 1.886× |
| 509 | 18,558 bytes | 1 | 256 | 62.734–63.676 | 33.019–34.146 | 1.853× | 1.887× | 1.863× |

All 144 target cells reached **1.547–2.020×** pooled throughput. The lowest pooled control was 0.9624×. The 144 PR #222 target cells pooled to 0.978–1.026×. The lowest individual control median was 0.810×. Of 44,121 individual control medians, 1,420 fell below 0.95×. The minimum came from pass c, 12,378 bytes, `neutralmatchmissmiss257-all-leading-periods-start` at 61 bits. That cell pooled to 0.9865×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #222 | Workload at the minimum |
| --- | ---: | ---: | --- |
| Uncapped | 2247 | 0.962× | `cycle128-prefix-fourth`, 62 bits |
| 12,378 bytes | 2028 | 0.965× | `dual136263-all-leading-periods-start`, 63 bits |
| 18,558 bytes | 2028 | 0.972× | `clean136263-all-leading-periods-start`, 63 bits |

## Exact verification

All 288 refresh probes nominated the fitting long period 257. All 288 cold probes still nominated 257, and complete short seeds at 510 rows for stride 255 and 512 rows for stride 256 retained priority with exactly four aligned differences.

The instrumented UBSan reader agreed with affine replay on 6,210 stream decisions. The set includes 576 valid target streams, boundary controls, shortened records, damaged seed and tail rows, partial headers and bodies, and 18 pipe decisions. Of 2,160 valid rejected-hint cases, 1,152 exercised a proof rejection. Rejected proofs preserved the retained slots and unread bytes.

Each of the 432 valid target streams at the timing caps installed two distinct 257-row proofs and reused both slots. Instrumentation checked one proof attempt per refill and 24,720 staging bytes. Overlapping moves preserved every unread byte in all 144 uncapped target streams and all 144 target streams at 18,558 bytes. The extra 37-byte partial-read cap and the 12,378-byte cap had no overlapping moves in these fixtures.

The dedicated new regression family passed on all three fields. All 53 repository and tooling tests passed.

The instrumented PR #222 and candidate builds agreed on all 18,909 historical stream decisions, including every execution of the PR #222 target cells. All 52 recorded counters matched.

The complete current-source UBSan integration grids passed at 61, 62, and 63 bits. Scope includes the new boundary regression, the historical fixture families, and the full synthetic workload grids.

Rounding-safe lower bounds on the final pooled ratios are 1.546875× for the targets and 0.962384× for prior controls. The pilot is excluded from the matched results. Every timing cell uses 21 paired observations across seven complete passes. These measurements apply to the declared synthetic record lengths, fields, and caps.

## Next checkpoint

Test complete near-limit aligned seeds that exceed the four-change proof budget. The length check permits both 255-row copies at 510–512 rows and both 256-row copies at 512 rows, so length alone cannot resolve these cases. The next fixtures will hold the four-difference budget fixed, require period 257 to be the sole fitting long period, and keep a rival at period 263. Place record changes away from all corroboration windows so the complete short-seed proof budget determines short-period eligibility. Verify controls with exactly four differences before changing the selector.
