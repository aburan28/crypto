# Exact retention when a complete aligned seed exceeds its proof budget

The length check from PR #223 permits a complete aligned short seed at strides 255 and 256. In the new target records, the short stride passes prefix and late corroboration checks and has enough rows for that seed. Its discrepancies still exceed the four-row proof budget. Period 257 is the sole fitting long overlap and the rival period 263 passes corroboration.

For these record lengths, each residue modulo the short stride has two or three copies. The aligned proof uses the second copy as its reference. An unequal first and second pair counts one discrepancy, as does an unequal second and third pair where the third copy exists. The adjacent aligned-overlap count therefore equals the number of discrepancies against the actual proof seed.

The targets preserve the 257-row template geometry from PR #223. Record changes occur at rows 64 and 81 or 193 and 208, away from the corroboration windows. Matched boundary controls use complete short seeds with exactly four discrepancies, including the potential single-row and two-row tails at stride 255.

## Acceptance criteria

Verify 2,304 synthetic records independently and capture the 144 PR #223 baseline timing cells before changing selection. Cross 510, 511, and 512 rows at stride 255 and 512 rows at stride 256, both template orders, both record-change placements, 61–63-bit fields, and read caps of 0, 12,378, and 18,558 bytes. Preserve priority for complete short seeds within four discrepancies. Preserve full arithmetic proof, both retained slots, one attempt per refill, and 24,720 staging bytes. Check malformed records, rejected hints, overlapping unread bytes, and partial reads against affine replay under UBSan. Require 1.25× pooled target throughput and 0.95× per pooled prior control, including all PR #223 targets.

## Baseline observations

All 2,304 target records passed independent geometry and affine replay. Strides 255 and 256 passed their prefix and corroboration checks with complete aligned seeds and more than four discrepancies. Both long periods passed corroboration, and only period 257 fit the long overlap budget.

All 288 refresh probes in PR #223 selected the corroborated short stride. All 288 cold probes selected period 257. The 72 controls with a complete aligned seed and exactly four adjacent differences preserved short-stride priority and passed affine replay. The independent UBSan baseline agreed with affine replay on 2,160 decisions across all caps.

Build the PR #223 verifier at `5abaf015f8659a4db895a29cdde6f078b7edc04f` separately using the final reader from `compile_checks` with reciprocal division and membership, exceptional reciprocal checks, tangent caching, segment policy, streaming, and read-ahead. Use seeds 133–135 and this branch's fixtures. Cell medians pool the three seed medians from 15 groups of eight decisions with rotating reader order. Timing used CPU 1, GCC 14.2.0, and Python 3.12.14 on an Intel Xeon Platinum 8573C.

The 144 cell medians ranged from 37.261 to 44.389 µs per 16-record stream. Evaluate the throughput gates with fresh paired baseline and candidate timings.

| Rows per record | Read cap | First template | Short stride | Change placement | 61 bits, µs | 62 bits, µs | 63 bits, µs |
| --- | --- | ---: | ---: | --- | ---: | ---: | ---: |
| 510 | Uncapped | 0 | 255 | start | 38.261 | 39.035 | 38.728 |
| 510 | Uncapped | 0 | 255 | offset | 38.708 | 38.872 | 38.525 |
| 510 | Uncapped | 1 | 255 | start | 39.015 | 39.140 | 40.871 |
| 510 | Uncapped | 1 | 255 | offset | 38.998 | 39.935 | 39.885 |
| 510 | 12,378 bytes | 0 | 255 | start | 40.355 | 40.427 | 39.775 |
| 510 | 12,378 bytes | 0 | 255 | offset | 39.349 | 40.157 | 40.203 |
| 510 | 12,378 bytes | 1 | 255 | start | 40.203 | 39.704 | 41.554 |
| 510 | 12,378 bytes | 1 | 255 | offset | 39.952 | 39.927 | 39.363 |
| 510 | 18,558 bytes | 0 | 255 | start | 38.087 | 38.780 | 40.924 |
| 510 | 18,558 bytes | 0 | 255 | offset | 40.570 | 37.446 | 39.495 |
| 510 | 18,558 bytes | 1 | 255 | start | 40.015 | 40.362 | 41.071 |
| 510 | 18,558 bytes | 1 | 255 | offset | 39.713 | 38.063 | 37.856 |
| 511 | Uncapped | 0 | 255 | start | 39.429 | 40.746 | 38.437 |
| 511 | Uncapped | 0 | 255 | offset | 39.003 | 39.748 | 39.340 |
| 511 | Uncapped | 1 | 255 | start | 39.661 | 41.199 | 40.751 |
| 511 | Uncapped | 1 | 255 | offset | 39.616 | 39.981 | 39.308 |
| 511 | 12,378 bytes | 0 | 255 | start | 40.264 | 39.859 | 39.326 |
| 511 | 12,378 bytes | 0 | 255 | offset | 40.144 | 40.187 | 41.496 |
| 511 | 12,378 bytes | 1 | 255 | start | 39.941 | 40.271 | 40.768 |
| 511 | 12,378 bytes | 1 | 255 | offset | 41.060 | 40.009 | 38.968 |
| 511 | 18,558 bytes | 0 | 255 | start | 38.589 | 39.264 | 39.782 |
| 511 | 18,558 bytes | 0 | 255 | offset | 38.811 | 38.566 | 39.056 |
| 511 | 18,558 bytes | 1 | 255 | start | 39.151 | 38.614 | 39.920 |
| 511 | 18,558 bytes | 1 | 255 | offset | 40.038 | 39.217 | 38.673 |
| 512 | Uncapped | 0 | 255 | start | 39.195 | 40.012 | 38.828 |
| 512 | Uncapped | 0 | 255 | offset | 38.902 | 38.125 | 39.109 |
| 512 | Uncapped | 1 | 255 | start | 39.904 | 40.536 | 41.517 |
| 512 | Uncapped | 1 | 255 | offset | 38.547 | 40.087 | 38.446 |
| 512 | 12,378 bytes | 0 | 255 | start | 39.588 | 41.430 | 41.177 |
| 512 | 12,378 bytes | 0 | 255 | offset | 40.061 | 40.008 | 41.902 |
| 512 | 12,378 bytes | 1 | 255 | start | 40.333 | 42.781 | 40.254 |
| 512 | 12,378 bytes | 1 | 255 | offset | 40.634 | 40.361 | 40.956 |
| 512 | 18,558 bytes | 0 | 255 | start | 39.053 | 39.724 | 38.872 |
| 512 | 18,558 bytes | 0 | 255 | offset | 38.856 | 39.441 | 37.839 |
| 512 | 18,558 bytes | 1 | 255 | start | 39.131 | 41.724 | 41.712 |
| 512 | 18,558 bytes | 1 | 255 | offset | 38.041 | 38.042 | 38.914 |
| 512 | Uncapped | 0 | 256 | start | 38.780 | 42.691 | 39.965 |
| 512 | Uncapped | 0 | 256 | offset | 40.580 | 40.902 | 44.128 |
| 512 | Uncapped | 1 | 256 | start | 39.162 | 41.144 | 42.079 |
| 512 | Uncapped | 1 | 256 | offset | 39.871 | 40.060 | 44.389 |
| 512 | 12,378 bytes | 0 | 256 | start | 40.231 | 40.583 | 40.398 |
| 512 | 12,378 bytes | 0 | 256 | offset | 40.073 | 39.091 | 41.268 |
| 512 | 12,378 bytes | 1 | 256 | start | 39.051 | 39.712 | 40.226 |
| 512 | 12,378 bytes | 1 | 256 | offset | 39.096 | 41.601 | 42.479 |
| 512 | 18,558 bytes | 0 | 256 | start | 38.380 | 40.550 | 38.852 |
| 512 | 18,558 bytes | 0 | 256 | offset | 37.261 | 38.940 | 42.553 |
| 512 | 18,558 bytes | 1 | 256 | start | 38.247 | 39.084 | 39.327 |
| 512 | 18,558 bytes | 1 | 256 | offset | 38.236 | 38.773 | 41.474 |

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Encoded fixtures were reused across read modes in each pass. Fresh processes varied library load order across passes. Pass a ran on CPU 1. Pass b ran on CPU 1. Pass c ran on CPU 3. Pass d ran on CPU 2. Pass e ran on CPU 2. Pass f ran on CPU 3. Pass g ran on CPU 1. The five-vCPU host had a four-CPU cgroup budget, and the exact suites ran on CPUs 0 and 3. The pooled ratio is the median of the baseline-to-candidate ratios across three seeds and all complete passes for that cap. Timing includes opening the file, hashing, membership, reads, framing, and replay. GCC 14.2.0 and Python 3.12.14 ran on an x86-64 KVM guest with an Intel Xeon Platinum 8573C.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `5abaf01` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, later-separator, overlapping-period, tied-later-window, masked-witness, misleading-first-witness, misleading-later-witness, unresolved-third-window, moving-witness, misleading-scan, short-window-majority, tied-eight-row, tied-ten-row, empty-eight-row, empty-ten-row, sole-rival ten-row, one- or two-vote eight-row deficit, the one-, two-, and three-vote four-row deficit cases, the split four-row votes, the neutral four-row patterns, the positive four-row patterns, the shared later-witness patterns, the misleading intervening-witness patterns, the shared earlier and later witness patterns, the misleading sole later-witness patterns, the overlooked fitting later-witness patterns, the misleading later-rival intervening-window patterns, the agreeing-rival patterns, the short-overlap patterns, the short deciding-window patterns, the short fallback-scan patterns, the short scan-extension patterns, the short scan-continuation patterns, the ambiguous later-witness patterns, all PR #221 target cells, all PR #222 target cells, and all 144 PR #223 target cells. The uncapped grid uses all 781 kinds from the full synthetic workload list in `run()`, including `unique`, `cycle97`, and `cycle128`. To reproduce the 708-kind capped set, omit names beginning with `unique`, `cycle97`, `cycle128`, `alternating`, `fourth`, `half`, `long`, `refresh`, or `within`. The names beginning with `longbehindshort` are included at all caps. Use `periodic_records` with seeds 133–135, encode the 16 records once each with `certificate`, and use the final read-ahead reader with the selected byte cap.

Run the complete exact grids from the repository root with `PYTHONPATH=. python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --sanitize --checks-only --read-ahead`. The reported runs assigned one field width at a time to the same `run()` workload grid.

| Rows per record | Read mode | First template | Short stride | Change placement | #223, µs | Aligned budget check, µs | 61-bit ratio | 62-bit ratio | 63-bit ratio |
| --- | --- | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 510 | Uncapped | 0 | 255 | start | 67.296–68.432 | 40.371–41.379 | 1.660× | 1.655× | 1.662× |
| 510 | Uncapped | 0 | 255 | offset | 67.650–69.252 | 40.585–40.719 | 1.668× | 1.654× | 1.700× |
| 510 | Uncapped | 1 | 255 | start | 69.322–72.205 | 41.625–42.876 | 1.656× | 1.661× | 1.727× |
| 510 | Uncapped | 1 | 255 | offset | 67.656–68.999 | 39.729–40.759 | 1.688× | 1.676× | 1.660× |
| 511 | Uncapped | 0 | 255 | start | 67.504–68.940 | 40.774–41.182 | 1.656× | 1.672× | 1.674× |
| 511 | Uncapped | 0 | 255 | offset | 67.030–68.948 | 41.131–41.665 | 1.660× | 1.670× | 1.668× |
| 511 | Uncapped | 1 | 255 | start | 66.723–71.624 | 40.446–41.840 | 1.650× | 1.670× | 1.698× |
| 511 | Uncapped | 1 | 255 | offset | 68.284–69.725 | 41.010–41.342 | 1.663× | 1.673× | 1.665× |
| 512 | Uncapped | 0 | 255 | start | 67.353–69.899 | 40.539–41.540 | 1.680× | 1.707× | 1.659× |
| 512 | Uncapped | 0 | 255 | offset | 66.473–68.199 | 41.022–41.320 | 1.643× | 1.671× | 1.626× |
| 512 | Uncapped | 1 | 255 | start | 68.061–71.222 | 40.459–42.916 | 1.669× | 1.712× | 1.671× |
| 512 | Uncapped | 1 | 255 | offset | 66.517–69.512 | 39.974–41.482 | 1.668× | 1.694× | 1.683× |
| 512 | Uncapped | 0 | 256 | start | 71.661–72.661 | 44.551–45.314 | 1.617× | 1.608× | 1.612× |
| 512 | Uncapped | 0 | 256 | offset | 70.571–74.027 | 44.381–45.462 | 1.583× | 1.627× | 1.615× |
| 512 | Uncapped | 1 | 256 | start | 71.070–74.509 | 43.701–45.601 | 1.603× | 1.637× | 1.627× |
| 512 | Uncapped | 1 | 256 | offset | 71.459–74.890 | 44.329–45.278 | 1.613× | 1.587× | 1.639× |
| 510 | 12,378 bytes | 0 | 255 | start | 71.847–73.393 | 36.141–36.400 | 2.013× | 2.035× | 1.993× |
| 510 | 12,378 bytes | 0 | 255 | offset | 72.053–72.890 | 35.218–35.511 | 2.040× | 2.079× | 2.055× |
| 510 | 12,378 bytes | 1 | 255 | start | 72.212–74.700 | 35.554–36.149 | 2.037× | 2.020× | 2.054× |
| 510 | 12,378 bytes | 1 | 255 | offset | 71.945–73.935 | 34.656–35.788 | 2.070× | 1.993× | 2.024× |
| 511 | 12,378 bytes | 0 | 255 | start | 70.429–72.634 | 34.951–36.918 | 2.015× | 1.981× | 1.982× |
| 511 | 12,378 bytes | 0 | 255 | offset | 71.354–74.907 | 35.082–36.217 | 2.056× | 2.037× | 2.041× |
| 511 | 12,378 bytes | 1 | 255 | start | 71.810–74.333 | 35.596–36.236 | 2.007× | 2.063× | 2.039× |
| 511 | 12,378 bytes | 1 | 255 | offset | 71.677–74.193 | 35.271–35.996 | 2.083× | 2.023× | 2.028× |
| 512 | 12,378 bytes | 0 | 255 | start | 71.360–73.734 | 35.392–36.727 | 2.041× | 2.036× | 2.028× |
| 512 | 12,378 bytes | 0 | 255 | offset | 70.439–73.290 | 35.160–36.365 | 2.074× | 2.057× | 1.976× |
| 512 | 12,378 bytes | 1 | 255 | start | 71.388–75.758 | 35.025–36.916 | 2.046× | 2.057× | 2.028× |
| 512 | 12,378 bytes | 1 | 255 | offset | 73.370–75.419 | 35.642–36.207 | 2.025× | 2.033× | 2.067× |
| 512 | 12,378 bytes | 0 | 256 | start | 71.643–73.982 | 35.525–36.317 | 1.999× | 2.010× | 2.034× |
| 512 | 12,378 bytes | 0 | 256 | offset | 71.806–74.179 | 35.152–36.693 | 2.040× | 1.999× | 2.046× |
| 512 | 12,378 bytes | 1 | 256 | start | 71.966–73.696 | 35.585–36.444 | 2.032× | 2.008× | 2.048× |
| 512 | 12,378 bytes | 1 | 256 | offset | 71.187–75.139 | 35.756–36.392 | 1.999× | 1.991× | 2.085× |
| 510 | 18,558 bytes | 0 | 255 | start | 68.710–70.422 | 34.788–35.544 | 1.978× | 1.995× | 1.963× |
| 510 | 18,558 bytes | 0 | 255 | offset | 68.713–71.667 | 34.053–34.885 | 2.036× | 2.014× | 2.040× |
| 510 | 18,558 bytes | 1 | 255 | start | 70.053–71.286 | 34.320–36.087 | 2.013× | 2.024× | 2.019× |
| 510 | 18,558 bytes | 1 | 255 | offset | 68.777–71.802 | 34.372–35.219 | 2.050× | 2.028× | 2.037× |
| 511 | 18,558 bytes | 0 | 255 | start | 68.997–69.645 | 33.988–34.864 | 2.023× | 2.023× | 1.962× |
| 511 | 18,558 bytes | 0 | 255 | offset | 69.532–73.281 | 34.305–36.143 | 2.069× | 2.038× | 1.999× |
| 511 | 18,558 bytes | 1 | 255 | start | 69.450–71.060 | 34.284–35.701 | 1.964× | 2.017× | 1.992× |
| 511 | 18,558 bytes | 1 | 255 | offset | 70.318–71.080 | 34.155–34.564 | 2.068× | 2.027× | 2.052× |
| 512 | 18,558 bytes | 0 | 255 | start | 70.041–71.050 | 35.203–36.279 | 1.993× | 1.990× | 1.990× |
| 512 | 18,558 bytes | 0 | 255 | offset | 67.472–71.978 | 34.231–35.537 | 2.041× | 2.031× | 1.989× |
| 512 | 18,558 bytes | 1 | 255 | start | 71.215–73.186 | 35.092–35.783 | 2.066× | 2.043× | 2.013× |
| 512 | 18,558 bytes | 1 | 255 | offset | 70.321–71.155 | 35.342–36.120 | 2.039× | 2.008× | 1.985× |
| 512 | 18,558 bytes | 0 | 256 | start | 69.483–71.464 | 33.929–35.597 | 2.003× | 1.975× | 2.022× |
| 512 | 18,558 bytes | 0 | 256 | offset | 69.056–72.627 | 34.307–36.345 | 2.049× | 1.998× | 2.021× |
| 512 | 18,558 bytes | 1 | 256 | start | 69.320–71.318 | 34.186–36.044 | 2.000× | 2.001× | 2.029× |
| 512 | 18,558 bytes | 1 | 256 | offset | 69.249–72.088 | 34.657–36.295 | 1.942× | 2.026× | 2.004× |

All 144 target cells reached **1.583–2.085×** pooled throughput. The lowest pooled control was 0.9581×. The 144 PR #223 target cells pooled to 0.972–1.033×. The lowest individual control median was 0.411×. Of 45,129 individual control medians, 1,541 fell below 0.95×. The minimum came from pass d, uncapped, `half255first128-all-leading-periods-offset` at 63 bits. That cell pooled to 1.0036×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #223 | Workload at the minimum |
| --- | ---: | ---: | --- |
| Uncapped | 2295 | 0.972× | `miss136257-all-leading-periods-start`, 63 bits |
| 12,378 bytes | 2076 | 0.964× | `longbehindshort423257-97`, 63 bits |
| 18,558 bytes | 2076 | 0.958× | `zero148263-all-leading-periods-start`, 62 bits |

## Exact verification

The reader checks the aligned count only after the short stride matches both late corroboration windows. Every caller has at most 512 rows, so the near-limit proof uses its aligned second copy at strides 255 and 256. The count decides which period to try. Retention still requires the existing arithmetic proof.

All 1,728 stride-255 target records disagreed with the second-copy seed at 14 rows. The 576 stride-256 records each disagreed at eight rows. A direct comparison with the actual aligned seed gave the same count as the adjacent-copy comparison in every record. All 288 instrumented refresh probes chose period 257. The cold probes already chose 257, and the complete short seeds with exactly four discrepancies kept priority.

The instrumented UBSan reader agreed with affine replay on 6,210 stream decisions. These included 18 pipe decisions, 2,160 rejected-hint cases with 1,152 observed proof rejections, shortened records, incomplete headers and bodies, and damaged seed and trailing rows. Rejected proofs preserved the retained state and unread bytes.

All 432 target streams at the timing caps installed two distinct 257-row proofs and reused both slots. Instrumentation checked at most one proof attempt per refill and exactly 24,720 staging bytes. Overlapping moves preserved all unread bytes in every uncapped target stream and every target stream at the 18,558-byte cap. The 37- and 12,378-byte caps recorded zero overlapping moves on these fixtures.

The dedicated regression family and all 53 repository and tooling unit tests passed. The instrumented baseline and candidate agreed on all 19,341 historical stream decisions and all 52 recorded counters. This included all executions of the PR #223 target cells.

The complete uninstrumented UBSan integration grids passed at 61, 62, and 63 bits. They include the new aligned-seed controls, historical regression families, and the full synthetic workload grids.

Rounding-safe lower bounds on the final pooled ratios are 1.583215× for the targets and 0.958092× for prior controls. Each timing cell uses 21 paired observations across seven complete passes. An executor interruption required a fresh run of pass g and the 18,558-byte portions of passes e and f. Completed cap passes were retained. The slow individual control in pass d had two candidate medians of 101.347 and 106.953 µs with baselines of 41.696 and 41.389 µs. Its third seed was close to parity, and the complete pool includes all three observations. These measurements apply to the declared synthetic lengths, field widths, and caps.

## Next checkpoint

Test the branch that sees a sole corroborated held long stride. The current selector returns that stride when its two anchors match and the prefix scan finds no long rival. Build mixed 16-record streams with a retained period of 257 or 263 and a corroborated short stride of 128. Use 317, 329, 343, and 359 rows, short-record changes at rows 112 and 116 or 120 and 124, 61–63-bit fields, and the same three timing caps. The short rotated seed should have exactly two discrepancies. The held long seed should have six or seven. The symbolic geometry satisfies these counts. Check the encoded stream schedule and capture the matched PR #224 baseline before changing nomination. Keep a fitting held-long control.
