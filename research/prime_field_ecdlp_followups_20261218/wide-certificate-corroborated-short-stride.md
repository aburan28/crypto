# A fitting long period behind a corroborated short stride

The synthetic record has one fitting long period. Both long periods pass the two corroboration windows, along with a scanned short stride of 97 or a fixed short stride of 128. The short stride matches the leading prefix but exceeds its proof budget.

For overlap `m = rows - 263`, the corroboration windows start at `floor(m/2)` and `m - 4`. The fixture construction gives the short stride exact matches at those two positions and the leading prefix. A proof for these short strides allows at most two changed rows relative to its retained seed. Each changed row affects at most two comparisons between adjacent aligned copies, so five aligned differences are sufficient to rule out that proof.

## Baseline and acceptance criteria

Independently verify 2,304 target records and capture all 144 baseline cells against PR #220 before changing selection. Cross 399-, 411-, 423-, and 435-row records, short strides 97 and 128, both 257/263 retained-template orders, 61–63-bit fields, and read caps of 0, 12,378, and 18,558 bytes. Require the intended period to be the sole fitting long period. Exercise provable short-stride controls and preserve their priority. Preserve full arithmetic proof, both retained slots, one proof attempt per refill, and 24,720 staging bytes. Check malformed and rejected rows, overlapping unread bytes, and partial reads with affine replay under UBSan. Require 1.25× pooled target throughput and 0.95× per pooled prior control, including all 144 PR #220 target cells.

## Baseline observations

All 2,304 target records passed independent geometry checks and affine replay. The leading prefix selected the prescribed short stride, all three periods passed corroboration, and only the intended long period fit the four-difference budget. All 576 direct PR #220 refresh probes kept the short stride, while cold selection recovered the intended long period. The independent UBSan baseline agreed with affine replay on 2,160 decisions across all three caps.

All 72 provable short-stride controls used at most two changed rows and kept short-stride priority in both held-period orders. Independent checks confirmed the leading selected stride, both corroboration windows, and affine replay for each control.

Build the PR #220 verifier at `7a10971a6328e6510a276a8fc7ae5d00fa406fed` separately using the final reader from `compile_checks` with reciprocal division and membership, exceptional reciprocal checks, tangent caching, segment policy, streaming, and read-ahead. Use seeds 133–135 and this branch's fixtures. Cell medians pool the three seed medians from 15 groups of eight decisions with rotating reader order. Timing used CPU 2, GCC 14.2.0, and Python 3.12.14 on an Intel Xeon Platinum 8573C.

The 144 cell medians ranged from 35.944 to 57.800 µs per 16-record stream. Evaluate the throughput gates with fresh paired baseline and candidate timings.

| Rows per record | Read cap | First period | Short stride | 61 bits, µs | 62 bits, µs | 63 bits, µs |
| --- | --- | ---: | --- | ---: | ---: | ---: |
| 399 | Uncapped | 257 | 97 | 47.036 | 42.825 | 46.089 |
| 399 | Uncapped | 257 | 128 | 41.312 | 41.603 | 46.017 |
| 399 | Uncapped | 263 | 97 | 42.373 | 42.950 | 44.907 |
| 399 | Uncapped | 263 | 128 | 41.288 | 42.273 | 47.553 |
| 399 | 12,378 bytes | 257 | 97 | 43.866 | 39.249 | 44.243 |
| 399 | 12,378 bytes | 257 | 128 | 42.424 | 42.390 | 42.384 |
| 399 | 12,378 bytes | 263 | 97 | 38.042 | 39.311 | 40.862 |
| 399 | 12,378 bytes | 263 | 128 | 38.472 | 37.439 | 44.355 |
| 399 | 18,558 bytes | 257 | 97 | 45.149 | 39.129 | 39.551 |
| 399 | 18,558 bytes | 257 | 128 | 42.676 | 45.177 | 45.162 |
| 399 | 18,558 bytes | 263 | 97 | 35.944 | 41.950 | 38.449 |
| 399 | 18,558 bytes | 263 | 128 | 38.435 | 38.840 | 44.500 |
| 411 | Uncapped | 257 | 97 | 42.743 | 46.442 | 40.369 |
| 411 | Uncapped | 257 | 128 | 45.378 | 43.502 | 42.019 |
| 411 | Uncapped | 263 | 97 | 40.549 | 46.148 | 47.307 |
| 411 | Uncapped | 263 | 128 | 44.377 | 41.122 | 40.757 |
| 411 | 12,378 bytes | 257 | 97 | 42.982 | 41.187 | 39.558 |
| 411 | 12,378 bytes | 257 | 128 | 46.377 | 39.260 | 42.616 |
| 411 | 12,378 bytes | 263 | 97 | 39.368 | 39.580 | 38.379 |
| 411 | 12,378 bytes | 263 | 128 | 50.376 | 40.386 | 44.814 |
| 411 | 18,558 bytes | 257 | 97 | 44.609 | 44.383 | 39.574 |
| 411 | 18,558 bytes | 257 | 128 | 45.489 | 39.522 | 38.574 |
| 411 | 18,558 bytes | 263 | 97 | 38.428 | 40.848 | 43.906 |
| 411 | 18,558 bytes | 263 | 128 | 49.381 | 42.999 | 38.597 |
| 423 | Uncapped | 257 | 97 | 45.120 | 57.800 | 46.812 |
| 423 | Uncapped | 257 | 128 | 41.425 | 41.740 | 50.849 |
| 423 | Uncapped | 263 | 97 | 45.737 | 40.854 | 41.958 |
| 423 | Uncapped | 263 | 128 | 41.971 | 49.172 | 41.871 |
| 423 | 12,378 bytes | 257 | 97 | 43.295 | 46.913 | 40.971 |
| 423 | 12,378 bytes | 257 | 128 | 41.004 | 43.580 | 47.047 |
| 423 | 12,378 bytes | 263 | 97 | 46.237 | 38.458 | 41.528 |
| 423 | 12,378 bytes | 263 | 128 | 40.817 | 45.182 | 41.629 |
| 423 | 18,558 bytes | 257 | 97 | 42.343 | 43.864 | 39.498 |
| 423 | 18,558 bytes | 257 | 128 | 39.817 | 40.137 | 51.303 |
| 423 | 18,558 bytes | 263 | 97 | 46.800 | 39.345 | 42.679 |
| 423 | 18,558 bytes | 263 | 128 | 41.063 | 53.122 | 41.790 |
| 435 | Uncapped | 257 | 97 | 41.804 | 40.467 | 44.234 |
| 435 | Uncapped | 257 | 128 | 49.274 | 43.018 | 44.989 |
| 435 | Uncapped | 263 | 97 | 41.376 | 47.992 | 43.348 |
| 435 | Uncapped | 263 | 128 | 48.744 | 48.229 | 44.114 |
| 435 | 12,378 bytes | 257 | 97 | 40.547 | 43.596 | 44.817 |
| 435 | 12,378 bytes | 257 | 128 | 40.781 | 40.224 | 40.357 |
| 435 | 12,378 bytes | 263 | 97 | 38.868 | 46.234 | 40.532 |
| 435 | 12,378 bytes | 263 | 128 | 46.541 | 42.545 | 43.158 |
| 435 | 18,558 bytes | 257 | 97 | 39.132 | 40.812 | 41.143 |
| 435 | 18,558 bytes | 257 | 128 | 42.245 | 40.040 | 40.091 |
| 435 | 18,558 bytes | 263 | 97 | 39.676 | 48.568 | 40.314 |
| 435 | 18,558 bytes | 263 | 128 | 44.806 | 41.174 | 42.346 |

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Encoded fixtures were reused across read modes in each pass. Fresh processes varied library load order across passes. Pass a ran on CPU 1. Pass b ran on CPU 1. Pass c ran on CPU 3. Pass d ran on CPU 2. Pass e ran on CPU 2. Pass f ran on CPU 3. Pass g ran on CPU 1. The five-vCPU host had a four-CPU cgroup budget, and the exact suites ran on CPU 0. The pooled ratio is the median of the baseline-to-candidate ratios across three seeds and all complete passes for that cap. Timing includes opening the file, hashing, membership, reads, framing, and replay. GCC 14.2.0 and Python 3.12.14 ran on an x86-64 KVM guest with an Intel Xeon Platinum 8573C.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `7a10971` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, later-separator, overlapping-period, tied-later-window, masked-witness, misleading-first-witness, misleading-later-witness, unresolved-third-window, moving-witness, misleading-scan, short-window-majority, tied-eight-row, tied-ten-row, empty-eight-row, empty-ten-row, sole-rival ten-row, one- or two-vote eight-row deficit, the one-, two-, and three-vote four-row deficit cases, the split four-row votes, the neutral four-row patterns, the positive four-row patterns, the shared later-witness patterns, the misleading intervening-witness patterns, the shared earlier and later witness patterns, the misleading sole later-witness patterns, the overlooked fitting later-witness patterns, the misleading later-rival intervening-window patterns, the agreeing-rival patterns, the short-overlap patterns, the short deciding-window patterns, the short fallback-scan patterns, the short scan-extension patterns, the short scan-continuation patterns, and the ambiguous later-witness patterns. The uncapped grid uses all earlier workloads.

| Rows per record | Read mode | First period | Short stride | #220, µs | Bounded overlap filter, µs | 61-bit ratio | 62-bit ratio | 63-bit ratio |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 399 | Uncapped | 257 | 97 | 72.530–74.485 | 47.429–48.678 | 1.519× | 1.502× | 1.522× |
| 399 | Uncapped | 257 | 128 | 72.138–74.305 | 47.494–48.010 | 1.515× | 1.530× | 1.551× |
| 399 | Uncapped | 263 | 97 | 70.861–73.360 | 47.017–48.529 | 1.559× | 1.493× | 1.489× |
| 399 | Uncapped | 263 | 128 | 74.415–76.023 | 48.201–48.530 | 1.530× | 1.550× | 1.516× |
| 411 | Uncapped | 257 | 97 | 72.195–73.116 | 48.219–49.999 | 1.509× | 1.482× | 1.475× |
| 411 | Uncapped | 257 | 128 | 72.339–74.732 | 48.005–49.645 | 1.533× | 1.528× | 1.544× |
| 411 | Uncapped | 263 | 97 | 71.984–74.106 | 48.107–49.255 | 1.524× | 1.485× | 1.519× |
| 411 | Uncapped | 263 | 128 | 72.931–75.743 | 48.643–49.381 | 1.523× | 1.507× | 1.498× |
| 423 | Uncapped | 257 | 97 | 72.538–74.599 | 48.514–49.272 | 1.509× | 1.530× | 1.523× |
| 423 | Uncapped | 257 | 128 | 73.370–76.051 | 48.748–49.130 | 1.518× | 1.494× | 1.540× |
| 423 | Uncapped | 263 | 97 | 73.292–74.152 | 48.906–49.424 | 1.518× | 1.512× | 1.501× |
| 423 | Uncapped | 263 | 128 | 72.754–76.418 | 48.619–49.145 | 1.500× | 1.533× | 1.559× |
| 435 | Uncapped | 257 | 97 | 73.384–75.348 | 48.325–48.985 | 1.541× | 1.539× | 1.524× |
| 435 | Uncapped | 257 | 128 | 74.238–76.154 | 48.320–49.453 | 1.530× | 1.545× | 1.527× |
| 435 | Uncapped | 263 | 97 | 74.157–75.210 | 48.626–49.662 | 1.528× | 1.520× | 1.549× |
| 435 | Uncapped | 263 | 128 | 76.573–77.585 | 49.068–49.969 | 1.569× | 1.575× | 1.551× |
| 399 | 12,378 bytes | 257 | 97 | 69.512–71.622 | 40.273–42.053 | 1.728× | 1.678× | 1.738× |
| 399 | 12,378 bytes | 257 | 128 | 70.711–71.725 | 40.175–42.105 | 1.767× | 1.759× | 1.725× |
| 399 | 12,378 bytes | 263 | 97 | 68.546–70.349 | 40.467–41.442 | 1.693× | 1.719× | 1.700× |
| 399 | 12,378 bytes | 263 | 128 | 69.635–71.721 | 39.909–41.274 | 1.750× | 1.751× | 1.741× |
| 411 | 12,378 bytes | 257 | 97 | 69.008–72.074 | 39.709–40.618 | 1.750× | 1.742× | 1.765× |
| 411 | 12,378 bytes | 257 | 128 | 71.448–72.430 | 40.255–40.948 | 1.794× | 1.751× | 1.730× |
| 411 | 12,378 bytes | 263 | 97 | 70.377–71.931 | 39.843–42.005 | 1.782× | 1.753× | 1.715× |
| 411 | 12,378 bytes | 263 | 128 | 71.578–73.379 | 40.870–42.267 | 1.780× | 1.790× | 1.788× |
| 423 | 12,378 bytes | 257 | 97 | 71.139–73.350 | 40.831–41.607 | 1.744× | 1.759× | 1.733× |
| 423 | 12,378 bytes | 257 | 128 | 73.715–74.338 | 40.119–42.005 | 1.807× | 1.805× | 1.779× |
| 423 | 12,378 bytes | 263 | 97 | 71.024–73.206 | 40.184–41.156 | 1.751× | 1.754× | 1.747× |
| 423 | 12,378 bytes | 263 | 128 | 71.156–73.043 | 39.757–40.876 | 1.803× | 1.787× | 1.818× |
| 435 | 12,378 bytes | 257 | 97 | 70.749–73.825 | 40.345–41.425 | 1.728× | 1.759× | 1.747× |
| 435 | 12,378 bytes | 257 | 128 | 72.871–75.524 | 39.983–41.224 | 1.840× | 1.842× | 1.817× |
| 435 | 12,378 bytes | 263 | 97 | 71.037–74.589 | 41.172–41.501 | 1.785× | 1.767× | 1.781× |
| 435 | 12,378 bytes | 263 | 128 | 73.672–76.120 | 40.272–41.341 | 1.828× | 1.863× | 1.796× |
| 399 | 18,558 bytes | 257 | 97 | 72.503–74.931 | 42.027–42.211 | 1.716× | 1.747× | 1.735× |
| 399 | 18,558 bytes | 257 | 128 | 72.769–74.535 | 41.704–41.944 | 1.719× | 1.801× | 1.779× |
| 399 | 18,558 bytes | 263 | 97 | 71.079–73.507 | 40.031–42.381 | 1.734× | 1.750× | 1.711× |
| 399 | 18,558 bytes | 263 | 128 | 72.331–75.107 | 42.550–43.015 | 1.756× | 1.755× | 1.734× |
| 411 | 18,558 bytes | 257 | 97 | 71.395–74.508 | 41.290–42.214 | 1.712× | 1.727× | 1.751× |
| 411 | 18,558 bytes | 257 | 128 | 73.341–76.269 | 42.149–42.610 | 1.794× | 1.744× | 1.770× |
| 411 | 18,558 bytes | 263 | 97 | 72.181–76.316 | 39.911–42.874 | 1.763× | 1.720× | 1.766× |
| 411 | 18,558 bytes | 263 | 128 | 72.776–75.980 | 40.831–42.352 | 1.783× | 1.754× | 1.764× |
| 423 | 18,558 bytes | 257 | 97 | 71.835–74.043 | 41.078–42.791 | 1.714× | 1.786× | 1.737× |
| 423 | 18,558 bytes | 257 | 128 | 74.803–76.134 | 40.935–41.573 | 1.800× | 1.797× | 1.805× |
| 423 | 18,558 bytes | 263 | 97 | 72.826–74.503 | 40.312–41.539 | 1.784× | 1.764× | 1.792× |
| 423 | 18,558 bytes | 263 | 128 | 74.528–77.290 | 41.561–42.471 | 1.784× | 1.812× | 1.793× |
| 435 | 18,558 bytes | 257 | 97 | 73.674–74.422 | 41.052–43.101 | 1.789× | 1.773× | 1.757× |
| 435 | 18,558 bytes | 257 | 128 | 73.352–74.739 | 41.091–41.856 | 1.819× | 1.801× | 1.819× |
| 435 | 18,558 bytes | 263 | 97 | 72.726–77.230 | 41.119–43.790 | 1.767× | 1.761× | 1.758× |
| 435 | 18,558 bytes | 263 | 128 | 75.136–77.006 | 41.586–42.195 | 1.818× | 1.819× | 1.813× |

All 144 target cells reached **1.475–1.863×** pooled throughput. The lowest pooled control was 0.9543×. The lowest individual control median was 0.594×. Of 42,105 individual control medians, 2,577 fell below 0.95×. The minimum came from pass e, 12,378 bytes, `paired257first97-all-leading-periods-offset` at 62 bits. That cell pooled to 0.9765×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #220 | Workload at the minimum |
| --- | ---: | ---: | --- |
| Uncapped | 2151 | 0.970× | `pair263-all-leading-periods-offset`, 62 bits |
| 12,378 bytes | 1932 | 0.954× | `interleaved97-all-leading-periods-offset`, 63 bits |
| 18,558 bytes | 1932 | 0.957× | `drop136263-all-leading-periods-start`, 63 bits |

## Selection and exact proof

A corroborated short stride below 255 now has to meet the four-difference aligned bound before it can take priority over the long candidates. Its proof uses a rotated seed and admits at most two discrepant rows. Every mismatch between adjacent aligned copies touches at least one discrepant row, and each discrepant row touches at most two such comparisons. More than four adjacent differences therefore rules out that proof. The selector keeps the existing eligibility rules for strides 255 and 256, which can use a larger proof budget.

The overlap check selects a candidate for retention. Every retained seed and changed row still needs full arithmetic proof.

When an aligned span differs on its first row, the overlap check now counts that mismatch directly. If the first row matches, the existing binary search locates the first mismatch in the remaining suffix. Both cases compare the same ordered rows and apply the same four-difference budget.

## First candidate and revision

Commit `0a304fe` reached 1.481×–1.830× on the target grid. At 12,378 bytes, the 61-bit `shortscan475263-all-leading-periods-start` prior control pooled to 0.9450× over the first seven passes and 0.9475× after two supplemental passes. That result missed the 0.95× requirement. The uncapped and 18,558-byte control floors were 0.9610× and 0.9626×. All original exact checks passed.

Commit `5b32d92` added the first-row comparison. A pilot on the low control pooled to 1.0218×. The matched measurements in this report use the revised commit and fresh samples against the same PR #220 baseline.

## Verification and limits

All 576 paired target probes selected the intended long period in the candidate. The 144 paired positive controls retained the provable short stride. Instrumented UBSan checks agreed with affine replay on 4,032 primary decisions at read caps of 0, 37, 12,378, and 18,558 bytes. They also covered 720 rejected-hint evaluations and 18 partial-pipe cases.

Instrumentation checked both retained slots, one proof attempt per refill, the 24,720-byte staging array, and preservation of retained state and unread bytes on rejected hints. Every tested combination of row count and short stride used both slots at the three timing caps. Overlapping unread bytes were exercised at caps of 0 and 18,558 bytes. Checks included malformed seed and tail rows, a provable shorter recurrence, and truncated headers and bodies.

All 18,045 paired prior decisions and instrumented counters matched PR #220, including 432 seed observations from its 144 target cells. All 108 prior streams with seven retained replay differences continued to exercise that path. All 53 repository and tracking-tool unit tests passed.

The full uncapped UBSan replay suite passed across all three field widths on the revised candidate. Run it with this command.

```sh
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py \
    --read-ahead --sanitize --checks-only
```

Each revised timing cell includes 21 paired seed observations from seven complete passes. The prior control that missed the first candidate's gate reached 1.0049× in the revised pool. Treating each logged time as rounded to the nearest 0.001 µs puts the lowest pooled control at or above 0.954247× and the lowest target at or above 1.475411×. Individual pass medians varied substantially. The estimates apply to these synthetic record sizes, widths, and read caps. The original candidate, standalone baseline, and exploratory pilots were excluded from the revised acceptance pool.

## Next checkpoint

Test the remaining case where a corroborated short stride has at most four adjacent aligned differences but still fails comparison with its actual rotated proof seed. A single row in the reference copy can change the predicted value at every occurrence of its phase. Construct synthetic controls that distinguish adjacent mismatches from discrepancies against that fixed seed. Verify when a fitting long period is hidden, and capture the PR #221 baseline before changing selection.

Begin with a fixed 128-row short stride, a fitting 257-row period, and a corroborating 263-row rival. Place two changes inside the short proof seed and outside both long overlaps, with adjacent copies intact. Each change then contributes two adjacent differences while causing discrepancies at other occurrences of its phase against the selected seed. Alternate disjoint valid templates to exercise both retention slots.
