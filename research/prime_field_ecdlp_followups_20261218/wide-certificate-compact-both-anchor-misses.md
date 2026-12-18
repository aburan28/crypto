# A fitting compact rival after both second anchors miss

PR #228 keeps the short nomination when the held second anchor misses and no rival second anchor matches. These synthetic compact records place the sole fitting aligned long proof behind two second-anchor misses.

## Declared timing cells

The grid crosses 280, 284, 290, and 294 rows per record, held strides 257 and 263 in both orders against their rivals, change positions 112 and 116 or 120 and 124, and 61-, 62-, and 63-bit fields. Use read caps of 0, 12,378, and 18,558 bytes for 144 timing cells. Each cell uses seeds 133–135 and the 16-record mixed schedule from PR #228.

Start from the PR #228 compact held-anchor-miss records. Use zero-based row indices. For held stride 257, restore row 271 to its stride-263 reference and move the replacement row to 275. For held stride 263, restore row 276 to its stride-257 reference and move the replacement row to 271. This moves one aligned difference into the rival's second anchor while preserving its four-change proof.

Require 1.25× pooled throughput in each target cell and 0.95× in each historical control, including PR #228 targets. Preserve fitting-short, corroborated-rival, sole-held, and ambiguous choices. Verify full arithmetic, both retained slots, one proof attempt per refill, unread bytes after rejected proofs, and malformed and partial inputs under UBSan with 24,720 staging bytes.

## Independent geometry and PR #228 baseline

Affine replay accepted all 2,304 encoded records. All 1,584 short target records matched the first prefix at exactly strides 257 and 263. Both second anchors missed, the held aligned proof had more than four differences, and the rival proof had exactly four differences. The complete rotated short seed had five differences in 198 records and six in the other 1,386. All direct PR #228 probes nominated 128. The 720 cold records had two aligned differences and selected their held strides. The harness reproduced all 2,304 prior PR #228 fixtures.

The instrumented PR #228 reader matched affine replay on 576 valid mixed-stream decisions at caps of 0, 37, 12,378, and 18,558 bytes. Each stream exercised a rejected proof after installing the cold slot. The dual-long-slot path recorded zero activations on this baseline.

Build PR #228 independently at `c9515ff14b7ca1fdb7923278b8a80e6cda7d8ed4`. Use the final reader returned by `compile_checks` with reciprocal division and membership, exceptional reciprocal checks, tangent caching, segment policy, streaming, and read-ahead. Use this branch's `compactbothmiss` fixtures. The cap order rotates across 15 groups of eight decisions. Cell medians pool the three seed medians. Timing used CPU 1 with GCC 14.2.0 and Python 3.12.14 on an Intel Xeon Platinum 8573C.

All 144 cell medians are captured. The range is 21.580–29.087 µs per 16-record stream.

| Rows per record | Held stride | Change placement | Read mode | 61 bits, µs | 62 bits, µs | 63 bits, µs |
| --- | ---: | --- | --- | ---: | ---: | ---: |
| 280 | 257 | start | Uncapped | 22.218 | 21.922 | 21.803 |
| 280 | 257 | start | 12,378 bytes | 23.799 | 23.697 | 23.713 |
| 280 | 257 | start | 18,558 bytes | 21.805 | 21.939 | 21.921 |
| 280 | 257 | offset | Uncapped | 21.970 | 21.885 | 25.603 |
| 280 | 257 | offset | 12,378 bytes | 24.253 | 25.811 | 27.680 |
| 280 | 257 | offset | 18,558 bytes | 24.698 | 23.398 | 29.087 |
| 280 | 263 | start | Uncapped | 21.979 | 22.022 | 21.864 |
| 280 | 263 | start | 12,378 bytes | 23.901 | 24.134 | 23.980 |
| 280 | 263 | start | 18,558 bytes | 22.193 | 22.044 | 22.020 |
| 280 | 263 | offset | Uncapped | 22.318 | 22.825 | 22.087 |
| 280 | 263 | offset | 12,378 bytes | 23.985 | 23.858 | 24.270 |
| 280 | 263 | offset | 18,558 bytes | 22.177 | 26.254 | 24.112 |
| 284 | 257 | start | Uncapped | 21.826 | 21.808 | 21.833 |
| 284 | 257 | start | 12,378 bytes | 23.521 | 23.513 | 23.612 |
| 284 | 257 | start | 18,558 bytes | 21.756 | 21.606 | 21.707 |
| 284 | 257 | offset | Uncapped | 21.750 | 23.572 | 21.809 |
| 284 | 257 | offset | 12,378 bytes | 23.473 | 23.461 | 23.604 |
| 284 | 257 | offset | 18,558 bytes | 21.713 | 21.580 | 21.730 |
| 284 | 263 | start | Uncapped | 22.079 | 22.123 | 22.135 |
| 284 | 263 | start | 12,378 bytes | 24.121 | 23.972 | 24.257 |
| 284 | 263 | start | 18,558 bytes | 22.246 | 22.024 | 22.265 |
| 284 | 263 | offset | Uncapped | 22.095 | 21.946 | 22.043 |
| 284 | 263 | offset | 12,378 bytes | 23.943 | 27.073 | 23.964 |
| 284 | 263 | offset | 18,558 bytes | 22.056 | 22.589 | 21.972 |
| 290 | 257 | start | Uncapped | 21.859 | 21.869 | 22.048 |
| 290 | 257 | start | 12,378 bytes | 23.745 | 23.516 | 24.651 |
| 290 | 257 | start | 18,558 bytes | 22.084 | 22.126 | 21.892 |
| 290 | 257 | offset | Uncapped | 21.616 | 21.826 | 21.798 |
| 290 | 257 | offset | 12,378 bytes | 23.432 | 23.621 | 23.601 |
| 290 | 257 | offset | 18,558 bytes | 21.857 | 21.788 | 21.782 |
| 290 | 263 | start | Uncapped | 22.248 | 22.713 | 22.395 |
| 290 | 263 | start | 12,378 bytes | 24.143 | 25.997 | 24.662 |
| 290 | 263 | start | 18,558 bytes | 22.183 | 22.223 | 22.154 |
| 290 | 263 | offset | Uncapped | 22.266 | 22.353 | 22.293 |
| 290 | 263 | offset | 12,378 bytes | 24.002 | 24.029 | 24.194 |
| 290 | 263 | offset | 18,558 bytes | 22.192 | 22.104 | 22.253 |
| 294 | 257 | start | Uncapped | 21.976 | 21.639 | 21.854 |
| 294 | 257 | start | 12,378 bytes | 23.854 | 23.636 | 23.622 |
| 294 | 257 | start | 18,558 bytes | 21.854 | 21.818 | 21.854 |
| 294 | 257 | offset | Uncapped | 22.273 | 22.042 | 22.589 |
| 294 | 257 | offset | 12,378 bytes | 24.171 | 24.074 | 23.718 |
| 294 | 257 | offset | 18,558 bytes | 21.808 | 22.678 | 21.628 |
| 294 | 263 | start | Uncapped | 22.245 | 25.217 | 22.231 |
| 294 | 263 | start | 12,378 bytes | 24.356 | 24.401 | 24.331 |
| 294 | 263 | start | 18,558 bytes | 22.239 | 22.440 | 22.367 |
| 294 | 263 | offset | Uncapped | 22.317 | 22.069 | 22.285 |
| 294 | 263 | offset | 12,378 bytes | 24.591 | 24.386 | 24.620 |
| 294 | 263 | offset | 18,558 bytes | 22.424 | 22.472 | 22.594 |

## Recovery and retention

The selector keeps the short nomination when the complete short seed fits. A fitting rival whose second anchor matches retains priority. A rival can also win when both second windows are complete, neither second anchor matches, and the rival is the unique fitting long overlap. A short nomination survives when a second window is partial, only the held prefix matches, only the held overlap fits, or two long overlaps fit.

The long proof verifies the full selected seed and every differing row before updating a retained slot. When the two long periods differ, the reader can store both arithmetically verified compact bodies in the existing staging array. Two 294-row bodies leave 17,664 of the 24,720 bytes for input. Replay compares every span outside up to two remembered change offsets and verifies each changed row. An unexpected mismatch triggers a fresh bounded search. Larger change sets and other phases can use the existing rotated or complete replay paths.

A compact initial read can stage three maximum-size compact frames. The first compact refill leaves enough space for the second retained proof. Canonical coordinates are below 2^63, so signed coordinate differences fit in 64 bits and the ordinate sum fits in the unsigned coordinate type. Determinant products retain their original width. A cold, nonrepeated aligned seed can skip row-cache work and check each row directly. When a compact seed has a shorter recurrence, its exact replay checks the repeated spans and verifies all changes.

The nomination-only timing pilot fell below 1.25× at all three caps. The Montgomery membership and reciprocal quotient trials did not close the gap. The complete-body reuse and compact bootstrap changes improved the three-pass pilot minima to 1.264×, 1.369×, and 1.245×. The final candidate also keeps the baseline's short nomination when the rival's second window is partial. Pilot timings are separate from the formal comparison.

## Exact verification

All 1,584 direct probes of the short target records nominated the fitting rival. All 666 direct controls kept the PR #228 nomination. These include 144 each of fitting short, corroborated rival, sole held prefix, and sole fitting held, plus 72 partial rival windows and 18 ambiguous fitting pairs.

All 7,848 targeted UBSan stream decisions matched affine replay at caps of 0, 37, 12,378, and 18,558 bytes. The decisions include 576 target streams that installed and reused both long slots and 576 over-budget controls that exercised a rejected proof. Other checks cover malformed rows in the seed and tail, truncated headers or bodies, shortened refresh records, and all direct-control geometries. The instrument checked at most one retained proof attempt per refill, the fixed 24,720-byte staging array, and byte-for-byte preservation of unread data across every attempt. On rejection it also checked both retained templates, slot metadata, and unread offsets for equality. Target streams needed no compaction to complete their two retained proofs.

The full UBSan stream suite passed for the 61-, 62-, and 63-bit fields. The default narrow build also passed its independent affine checks under UBSan. With pipe writers sending 113-byte chunks, an additional 72 decisions across caps of 0, 37, 12,378, and 18,558 bytes agreed with affine replay.

The instrumented candidate and PR #228 both accepted all 21,501 historical decisions, comprising 7,605 uncapped and 6,948 at each measured cap. The only difference among the seven common counters was the removal of an overlap compaction in 288 PR #228 target streams. Half were uncapped and half used the 18,558-byte cap.

Run the complete exact grid from the repository root with `PYTHONPATH=. python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --sanitize --checks-only --read-ahead`. The recorded run assigned each field width to a separate process with identical fixtures and exact check code.

## Matched timing

Build PR #228 at `c9515ff14b7ca1fdb7923278b8a80e6cda7d8ed4` and the frozen candidate at `362e161c6ca40ed89612b812f504cbea79570a4e` independently. Use identical `compile_checks` flags and load the final read-ahead verifier from each build. Encode the same 16 records once for each workload, field, and seed. For each matched observation, alternate the two readers across 15 groups of 24 decisions per reader. Time opening the warm file, checks on the point table, reads, framing, and arithmetic replay. Each cell pools the median of baseline-to-candidate ratios across seeds 133–135 and all complete passes for its cap.

The uncapped grid comprises 861 workload kinds. The capped grids comprise 788 each. Start with the full list in `run()` plus `unique`, `cycle97`, and `cycle128`. The capped grids omit names that start with `unique`, `cycle97`, `cycle128`, `alternating`, `fourth`, `half`, `long`, `refresh`, or `within`, with the `longbehindshort` family retained in all grids. This yields 144 target cells and 7,167 historical control cells.

GCC 14.2.0 and Python 3.12.14 ran on an x86-64 Intel Xeon Platinum 8573C guest. The host has five vCPUs and a four-CPU quota. Initial passes a, b, and c ran on CPUs 1, 2, and 3. Timing values were recorded to 0.001 µs. For the gates, use each baseline time minus 0.0005 µs and each candidate time plus 0.0005 µs before taking their paired ratio.

All 144 target cells passed the 1.25× floor with pooled ratios of 1.275–1.475×. All 7,167 historical controls passed 0.95×. The 144 PR #228 targets within those controls pooled to 1.074–1.182×. The table uses rounding-safe minima.

| Read mode | Target cells | Minimum target ratio | Historical cells | Minimum historical ratio | Minimum PR #228 target ratio |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 48 | 1.276626× | 2,535 | 0.970572× | 1.074391× |
| 12,378 bytes | 48 | 1.373681× | 2,316 | 0.956825× | 1.085370× |
| 18,558 bytes | 48 | 1.274765× | 2,316 | 0.966738× | 1.092674× |

The historical minima came from `eight257-all-leading-periods-start` at 61 bits, `eight263-all-leading-periods-start` at 61 bits, and `neighbor263-all-leading-periods-offset` at 62 bits, respectively. The 18,558-byte target minimum was the 294-row, held-257 start case at 61 bits.

Of 64,503 individual matched control medians, 898 fell below 0.95×. The lowest was 0.324× on `alias263-all-leading-periods-offset` at 62 bits, cap 12,378, with seed 134 in pass a. Its cell pooled to 1.022690×. Of 1,296 individual target medians, 28 fell below 1.25×. The declared gates are per-cell pools of nine paired medians. These results cover the specified synthetic fixtures, three field widths, and tested read modes on this host.

| Rows | Read mode | Held stride | Change placement | PR #228, µs | Candidate, µs | 61-bit ratio | 62-bit ratio | 63-bit ratio |
| ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 280 | Uncapped | 257 | start | 36.832–37.268 | 27.680–27.776 | 1.340× | 1.312× | 1.320× |
| 280 | Uncapped | 257 | offset | 36.415–37.123 | 27.278–27.767 | 1.321× | 1.327× | 1.341× |
| 280 | Uncapped | 263 | start | 36.471–37.458 | 27.684–28.407 | 1.356× | 1.308× | 1.318× |
| 280 | Uncapped | 263 | offset | 36.682–37.110 | 27.223–27.743 | 1.358× | 1.324× | 1.334× |
| 280 | 12,378 bytes | 257 | start | 40.134–40.413 | 28.196–28.503 | 1.428× | 1.432× | 1.414× |
| 280 | 12,378 bytes | 257 | offset | 40.010–40.687 | 27.937–28.327 | 1.446× | 1.419× | 1.405× |
| 280 | 12,378 bytes | 263 | start | 40.543–41.103 | 28.373–28.652 | 1.431× | 1.421× | 1.444× |
| 280 | 12,378 bytes | 263 | offset | 40.401–40.731 | 28.156–28.463 | 1.434× | 1.431× | 1.436× |
| 280 | 18,558 bytes | 257 | start | 36.871–37.283 | 27.792–28.110 | 1.332× | 1.342× | 1.332× |
| 280 | 18,558 bytes | 257 | offset | 37.035–37.402 | 27.941–28.106 | 1.302× | 1.322× | 1.343× |
| 280 | 18,558 bytes | 263 | start | 36.689–37.920 | 27.820–28.058 | 1.317× | 1.346× | 1.327× |
| 280 | 18,558 bytes | 263 | offset | 36.612–37.593 | 27.798–28.212 | 1.352× | 1.320× | 1.356× |
| 284 | Uncapped | 257 | start | 35.830–37.230 | 27.493–27.873 | 1.287× | 1.322× | 1.303× |
| 284 | Uncapped | 257 | offset | 36.082–36.773 | 27.703–28.161 | 1.299× | 1.298× | 1.310× |
| 284 | Uncapped | 263 | start | 37.506–38.002 | 27.818–28.315 | 1.348× | 1.286× | 1.308× |
| 284 | Uncapped | 263 | offset | 37.198–37.515 | 27.606–27.999 | 1.317× | 1.350× | 1.339× |
| 284 | 12,378 bytes | 257 | start | 39.372–39.627 | 27.990–28.279 | 1.385× | 1.393× | 1.374× |
| 284 | 12,378 bytes | 257 | offset | 39.172–40.316 | 28.109–28.538 | 1.408× | 1.402× | 1.396× |
| 284 | 12,378 bytes | 263 | start | 40.692–41.057 | 28.089–29.064 | 1.431× | 1.462× | 1.437× |
| 284 | 12,378 bytes | 263 | offset | 40.724–40.987 | 27.907–28.465 | 1.464× | 1.449× | 1.432× |
| 284 | 18,558 bytes | 257 | start | 36.590–37.064 | 27.696–28.480 | 1.319× | 1.291× | 1.294× |
| 284 | 18,558 bytes | 257 | offset | 35.761–37.187 | 27.796–28.016 | 1.296× | 1.288× | 1.321× |
| 284 | 18,558 bytes | 263 | start | 37.134–37.981 | 27.879–28.193 | 1.326× | 1.333× | 1.340× |
| 284 | 18,558 bytes | 263 | offset | 36.813–37.606 | 27.858–28.195 | 1.342× | 1.317× | 1.334× |
| 290 | Uncapped | 257 | start | 35.830–37.061 | 27.471–28.136 | 1.305× | 1.292× | 1.322× |
| 290 | Uncapped | 257 | offset | 36.285–37.052 | 27.714–27.913 | 1.336× | 1.308× | 1.295× |
| 290 | Uncapped | 263 | start | 36.383–37.855 | 27.559–27.949 | 1.326× | 1.344× | 1.327× |
| 290 | Uncapped | 263 | offset | 37.049–37.377 | 27.481–27.730 | 1.352× | 1.327× | 1.353× |
| 290 | 12,378 bytes | 257 | start | 39.935–40.488 | 28.076–28.437 | 1.435× | 1.406× | 1.414× |
| 290 | 12,378 bytes | 257 | offset | 39.512–40.685 | 28.151–28.343 | 1.401× | 1.419× | 1.423× |
| 290 | 12,378 bytes | 263 | start | 40.765–42.077 | 28.092–28.361 | 1.435× | 1.475× | 1.430× |
| 290 | 12,378 bytes | 263 | offset | 41.559–41.755 | 28.236–28.373 | 1.448× | 1.442× | 1.449× |
| 290 | 18,558 bytes | 257 | start | 36.481–37.204 | 27.913–28.085 | 1.305× | 1.306× | 1.302× |
| 290 | 18,558 bytes | 257 | offset | 36.317–37.437 | 27.926–29.263 | 1.313× | 1.313× | 1.319× |
| 290 | 18,558 bytes | 263 | start | 37.280–38.274 | 28.029–28.301 | 1.324× | 1.345× | 1.348× |
| 290 | 18,558 bytes | 263 | offset | 37.660–38.157 | 27.901–29.205 | 1.344× | 1.342× | 1.354× |
| 294 | Uncapped | 257 | start | 36.239–36.465 | 27.959–28.648 | 1.307× | 1.281× | 1.291× |
| 294 | Uncapped | 257 | offset | 36.545–37.301 | 27.985–28.480 | 1.338× | 1.297× | 1.277× |
| 294 | Uncapped | 263 | start | 36.755–37.434 | 27.950–28.606 | 1.320× | 1.319× | 1.313× |
| 294 | Uncapped | 263 | offset | 37.266–37.996 | 28.107–28.561 | 1.297× | 1.337× | 1.304× |
| 294 | 12,378 bytes | 257 | start | 39.749–40.745 | 28.327–28.646 | 1.409× | 1.421× | 1.419× |
| 294 | 12,378 bytes | 257 | offset | 40.184–41.975 | 28.357–28.540 | 1.449× | 1.409× | 1.409× |
| 294 | 12,378 bytes | 263 | start | 40.763–41.944 | 28.389–28.708 | 1.444× | 1.452× | 1.457× |
| 294 | 12,378 bytes | 263 | offset | 40.973–41.610 | 28.170–28.773 | 1.455× | 1.445× | 1.445× |
| 294 | 18,558 bytes | 257 | start | 36.684–37.005 | 28.647–28.705 | 1.275× | 1.298× | 1.298× |
| 294 | 18,558 bytes | 257 | offset | 36.916–37.520 | 28.423–28.707 | 1.308× | 1.311× | 1.298× |
| 294 | 18,558 bytes | 263 | start | 37.487–38.495 | 28.468–29.544 | 1.323× | 1.314× | 1.307× |
| 294 | 18,558 bytes | 263 | offset | 37.928–38.106 | 28.454–28.966 | 1.304× | 1.321× | 1.325× |

## Next checkpoint

Test whether a compact record can install a distinct proof of the held stride when both second anchors miss and the held overlap is the sole fit. Keep the five cold records from the held-first workload and draw the eleven short records from the opposite held-first workload. This gives 1,584 short records with both first prefixes, both second-anchor misses, exactly four held differences, an over-budget rival, and five or six changes in the complete short seed. The cold seed and the short record's aligned seed contain different numbers of distinct rows and cannot be rotations. The PR #229 selector nominated 128 on all 1,584 direct probes. Affine replay accepted all 144 mixed streams.

Enroll the opposite-fit geometry and measure the PR #229 baseline before changing nomination. Require both distinct same-period slots to survive exact replay. Retain the rival-only recovery and historical choices as controls, including cases with two fitting long overlaps.
