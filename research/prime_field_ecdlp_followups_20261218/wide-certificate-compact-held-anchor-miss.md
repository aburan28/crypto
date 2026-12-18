# A fitting compact rival after the held stride loses its second anchor

PR #227 compares proof budgets when both held anchors match. If the held stride loses its second anchor, the baseline returns its initial short hint. These compact records test that choice when the rotated short proof exceeds the two-row budget and the rival long stride fits exactly.

## Declared timing cells

The grid crosses 280, 284, 290, and 294 rows per record, held strides 257 and 263 in both orders against their rivals, two short-record change placements, and 61-, 62-, and 63-bit fields. Use read caps of 0, 12,378, and 18,558 bytes for 144 cells. Each uses seeds 133–135 and the 16-record mixed schedule from PR #227.

Start from the compact fitting-rival templates. For a held stride of 257, replace row 271 with a distinct ordinary row and restore row 272 to its stride-263 reference. For a held stride of 263, replace row 276 and restore row 275 to its stride-257 reference. Per-record changes occur at rows 112 and 116 or 120 and 124. The rotated short seed starts at row 132.

Require 1.25× pooled throughput per target and 0.95× per prior control, including all PR #227 targets. Preserve full arithmetic proof, both slots, one proof attempt per refill, and 24,720 staging bytes. Verify fitting-long and fitting-short controls, malformed and rejected records, unread overlap, and partial reads against affine replay under UBSan.

## Independent geometry and PR #227 baseline

All 2,304 encoded records passed independent geometry and affine replay. All 1,584 short target records matched the first long prefix at exactly 257 and 263. The held second anchor missed, and the rival second anchor matched. The rival proof had four aligned differences throughout. The held proof exceeded four. The complete rotated short seed had five or six differences, despite matching all three short samples.

All 1,584 direct PR #227 probes nominated stride 128. The 720 cold records had two aligned differences and selected their held stride in cold probes. The instrumented reader matched affine replay on 576 valid mixed-stream decisions at caps of 0, 37, 12,378, and 18,558 bytes. All streams installed the expected cold proof and observed a later proof rejection. The fixture helper reproduced all 2,304 PR #227 target records byte for byte.

Build the wide PR #227 verifier independently at `7abd8016051476f5e52bd9e51a9989c71e738218`. Use the final reader returned by `compile_checks` with reciprocal division and membership, exceptional reciprocal checks, tangent caching, segment policy, streaming, and read-ahead. Use this branch's `compactanchorbudget` fixtures. The cap order rotates across 15 groups of eight decisions. Cell medians pool the three seed medians. Baseline timings used CPU 1 with GCC 14.2.0 and Python 3.12.14 on an Intel Xeon Platinum 8573C.

All 144 cell medians are captured. The range is 23.518–32.127 µs per 16-record stream.

| Rows per record | Held stride | Change placement | Read mode | 61 bits, µs | 62 bits, µs | 63 bits, µs |
| --- | ---: | --- | --- | ---: | ---: | ---: |
| 280 | 257 | start | Uncapped | 25.640 | 25.980 | 25.692 |
| 280 | 257 | start | 12,378 bytes | 24.511 | 24.777 | 24.697 |
| 280 | 257 | start | 18,558 bytes | 25.798 | 24.211 | 23.976 |
| 280 | 257 | offset | Uncapped | 28.587 | 25.509 | 25.899 |
| 280 | 257 | offset | 12,378 bytes | 27.822 | 26.530 | 24.357 |
| 280 | 257 | offset | 18,558 bytes | 23.983 | 23.969 | 23.895 |
| 280 | 263 | start | Uncapped | 30.747 | 25.750 | 28.014 |
| 280 | 263 | start | 12,378 bytes | 27.785 | 26.886 | 24.841 |
| 280 | 263 | start | 18,558 bytes | 25.838 | 23.922 | 23.863 |
| 280 | 263 | offset | Uncapped | 25.876 | 29.043 | 25.917 |
| 280 | 263 | offset | 12,378 bytes | 24.879 | 25.154 | 24.685 |
| 280 | 263 | offset | 18,558 bytes | 23.919 | 23.820 | 26.839 |
| 284 | 257 | start | Uncapped | 25.908 | 28.275 | 25.794 |
| 284 | 257 | start | 12,378 bytes | 24.748 | 26.377 | 27.174 |
| 284 | 257 | start | 18,558 bytes | 26.006 | 23.765 | 24.204 |
| 284 | 257 | offset | Uncapped | 25.876 | 25.984 | 29.034 |
| 284 | 257 | offset | 12,378 bytes | 27.683 | 25.101 | 24.840 |
| 284 | 257 | offset | 18,558 bytes | 24.858 | 23.774 | 23.873 |
| 284 | 263 | start | Uncapped | 25.591 | 25.662 | 26.073 |
| 284 | 263 | start | 12,378 bytes | 27.850 | 24.598 | 25.064 |
| 284 | 263 | start | 18,558 bytes | 24.256 | 24.070 | 24.381 |
| 284 | 263 | offset | Uncapped | 25.808 | 32.127 | 29.038 |
| 284 | 263 | offset | 12,378 bytes | 25.302 | 25.079 | 28.152 |
| 284 | 263 | offset | 18,558 bytes | 23.873 | 26.963 | 26.143 |
| 290 | 257 | start | Uncapped | 25.683 | 25.646 | 29.178 |
| 290 | 257 | start | 12,378 bytes | 24.598 | 24.605 | 25.475 |
| 290 | 257 | start | 18,558 bytes | 23.723 | 23.685 | 30.517 |
| 290 | 257 | offset | Uncapped | 28.199 | 27.684 | 27.373 |
| 290 | 257 | offset | 12,378 bytes | 24.271 | 28.880 | 26.027 |
| 290 | 257 | offset | 18,558 bytes | 23.518 | 23.686 | 23.605 |
| 290 | 263 | start | Uncapped | 29.721 | 28.886 | 26.069 |
| 290 | 263 | start | 12,378 bytes | 25.522 | 25.441 | 24.831 |
| 290 | 263 | start | 18,558 bytes | 24.020 | 24.268 | 24.128 |
| 290 | 263 | offset | Uncapped | 29.682 | 26.081 | 28.015 |
| 290 | 263 | offset | 12,378 bytes | 28.509 | 25.033 | 24.821 |
| 290 | 263 | offset | 18,558 bytes | 24.510 | 26.085 | 24.111 |
| 294 | 257 | start | Uncapped | 25.507 | 28.487 | 26.474 |
| 294 | 257 | start | 12,378 bytes | 24.689 | 24.704 | 27.035 |
| 294 | 257 | start | 18,558 bytes | 23.726 | 23.669 | 23.801 |
| 294 | 257 | offset | Uncapped | 28.717 | 25.548 | 25.649 |
| 294 | 257 | offset | 12,378 bytes | 25.925 | 25.021 | 27.581 |
| 294 | 257 | offset | 18,558 bytes | 25.263 | 23.854 | 25.818 |
| 294 | 263 | start | Uncapped | 26.111 | 31.734 | 26.056 |
| 294 | 263 | start | 12,378 bytes | 24.994 | 27.832 | 26.829 |
| 294 | 263 | start | 18,558 bytes | 26.086 | 24.261 | 24.260 |
| 294 | 263 | offset | Uncapped | 29.382 | 28.733 | 26.248 |
| 294 | 263 | offset | 12,378 bytes | 24.944 | 31.111 | 25.213 |
| 294 | 263 | offset | 18,558 bytes | 24.261 | 24.599 | 24.298 |

## Candidate and exact controls

For a compact record with a held first-prefix hit and a held second-anchor miss, the selector checks the proposed short seed against its actual change budget. A fitting short seed keeps the nomination. Otherwise, the selector tests rival first-prefix hits in stride order. It nominates the first rival with an exact second-anchor match and no more than four aligned differences. A sole held prefix keeps the short nomination. The arithmetic proof still verifies the complete selected seed and every changed row.

When two distinct long seeds are retained, an exact pair at the recent slot's current phase can prioritize that slot. Slot ordering provides a hint only. For compact records whose complete bodies remain in the current refill, the reader can reuse exact matching spans and recalculate up to two changed rows. Refills and input compaction invalidate the reference before further reuse. A short suffix can use a direct comparison within the same change budget.

For bootstrap reads with no caller cap or a cap above 12,396 bytes, the first request is bounded at 12,360 bytes. When the first record cannot start compact long bootstrap, the reader fills toward its original window limit before replay. This preserves the ordinary first-window geometry on full regular-file reads. The caller cap still bounds every read. The compact target's series can reach a new refill earlier and use the one allowed proof attempt there.

All 1,584 direct target probes nominated the fitting rival. All 432 sole-held, fitting-short, and fitting-rival probes kept the PR #227 choice. Affine replay matched 7,488 UBSan stream decisions across all seeds and caps 0, 37, 12,378, and 18,558 bytes. These include 576 valid target streams, 576 over-budget variants that exercised a rejected proof, late changed rows, malformed seeds and tails, truncated headers and bodies, and shortened refresh records. Every valid target stream installed and replayed both distinct long slots. Instrumentation asserted one retained proof attempt per refill, a fixed 24,720-byte staging allocation, and byte-for-byte preservation of the unread suffix. An additional 72 UBSan pipe decisions at the same four caps matched affine replay with 113-byte writer chunks.

The nomination-only pilot missed 1.25× in all 144 cells. A first-read bound applied to all bootstrap streams passed the target pilot but caused large regressions on historical uncapped short-cycle controls. Opening an earlier refill after confirming the rival geometry passed both capped pilots and fell short in 35 uncapped cells. The final size-conditioned first read passed the three paired target pilots with minima of 1.386×, 1.272×, and 1.251×. A trial that kept a whole compact body through compaction fell short on one capped cell and was dropped.

## Matched timing

Build PR #227 at `7abd8016051476f5e52bd9e51a9989c71e738218` independently of candidate `b832e3e` with the same `compile_checks` flags as the baseline above. Load both final read-ahead readers in each pass. Encode the same 16 records once for each workload, seed, and field. For each paired observation, alternate reader order across 15 groups of 24 verification decisions per reader. Verification includes opening the warm file, hashing, membership, framing, and exact replay. The ratio reported for each workload and field is the median of the paired baseline-to-candidate ratios across seeds 133–135 and all included passes for that read mode.

The uncapped grid has 845 workload kinds. Each capped grid has 772. The uncapped grid includes the existing workload list in `run()` plus `unique`, `cycle97`, and `cycle128`. Construct the capped grid by omitting names beginning with `unique`, `cycle97`, `cycle128`, `alternating`, `fourth`, `half`, `long`, `refresh`, or `within`, and retaining the `longbehindshort` family. Use the final reader with the requested cap. This enrollment yields 144 target cells and 7,023 earlier control cells.

Passes a and b ran on CPU 1, c and f on CPU 3, d and e on CPU 2, and g on CPU 0. The host has five vCPUs and a four-CPU quota. The paired runs used GCC 14.2.0 and Python 3.12.14 on an Intel Xeon Platinum 8573C. Timing values were recorded to 0.001 µs. For the pass/fail comparisons, reduce each baseline value by 0.0005 µs and increase each candidate value by 0.0005 µs before taking its paired ratio.

Run the complete exact workload matrix from the repository root with `PYTHONPATH=. python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --sanitize --checks-only --read-ahead`. The recorded runs assigned each field width to a separate process with the same fixture and exact-check code.

The first seven uncapped passes left one historical cell below 0.95×. Its paired ratio was 0.949338× on the 61-bit `alternating97-all-leading-periods-start` fixture. Two complete uncapped replications on CPU 1 added every target and historical observation in passes h and i. The final uncapped pool includes all nine passes. Each capped pool uses all seven original passes.

| Read mode | Target cells | Minimum target ratio | Historical cells | Minimum historical ratio | Minimum PR #227 target ratio |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 48 | 1.373797× | 2,487 | 0.952950× | 1.173293× |
| 12,378 bytes | 48 | 1.303763× | 2,268 | 0.958932× | 0.964291× |
| 18,558 bytes | 48 | 1.278420× | 2,268 | 0.961332× | 0.997964× |

The minima use the conservative timing-rounding calculation. Every target and historical cell met its declared throughput floor. An independent instrumented comparison matched PR #227's validity decisions on all 21,069 historical streams. The only historical counter difference was one fewer overlapping move in each of 288 uncapped streams from the two earlier compact families. The full UBSan grid passed separately at 61, 62, and 63 bits. The evidence covers the declared synthetic schedules, field widths, and read modes. GitHub's Actions budget prevented the screenshots job from starting.

| Rows | Read mode | Held stride | Change placement | PR #227, µs | Candidate, µs | 61-bit ratio | 62-bit ratio | 63-bit ratio |
| ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 280 | Uncapped | 257 | start | 44.393–45.649 | 30.834–31.371 | 1.446× | 1.419× | 1.401× |
| 280 | Uncapped | 257 | offset | 43.933–46.405 | 31.188–31.236 | 1.464× | 1.439× | 1.419× |
| 280 | Uncapped | 263 | start | 44.950–45.342 | 30.735–31.415 | 1.443× | 1.430× | 1.409× |
| 280 | Uncapped | 263 | offset | 43.915–46.555 | 30.808–31.570 | 1.465× | 1.431× | 1.405× |
| 280 | 12,378 bytes | 257 | start | 43.432–44.123 | 31.636–32.632 | 1.334× | 1.369× | 1.355× |
| 280 | 12,378 bytes | 257 | offset | 44.115–44.336 | 32.091–33.085 | 1.356× | 1.345× | 1.350× |
| 280 | 12,378 bytes | 263 | start | 44.061–44.650 | 32.306–32.899 | 1.379× | 1.354× | 1.332× |
| 280 | 12,378 bytes | 263 | offset | 43.944–44.890 | 33.200–33.997 | 1.339× | 1.329× | 1.353× |
| 280 | 18,558 bytes | 257 | start | 41.812–42.902 | 31.488–32.651 | 1.311× | 1.311× | 1.339× |
| 280 | 18,558 bytes | 257 | offset | 42.444–43.773 | 32.611–33.555 | 1.333× | 1.309× | 1.306× |
| 280 | 18,558 bytes | 263 | start | 41.724–42.780 | 31.660–32.710 | 1.300× | 1.310× | 1.313× |
| 280 | 18,558 bytes | 263 | offset | 41.933–42.090 | 31.055–32.522 | 1.315× | 1.290× | 1.317× |
| 284 | Uncapped | 257 | start | 44.623–45.461 | 30.733–31.252 | 1.431× | 1.415× | 1.418× |
| 284 | Uncapped | 257 | offset | 44.055–46.839 | 30.718–32.119 | 1.465× | 1.420× | 1.413× |
| 284 | Uncapped | 263 | start | 45.140–45.554 | 31.318–31.979 | 1.400× | 1.424× | 1.433× |
| 284 | Uncapped | 263 | offset | 44.556–46.736 | 30.555–32.471 | 1.429× | 1.445× | 1.421× |
| 284 | 12,378 bytes | 257 | start | 43.652–44.479 | 32.970–33.721 | 1.321× | 1.331× | 1.312× |
| 284 | 12,378 bytes | 257 | offset | 42.610–44.050 | 31.636–33.430 | 1.328× | 1.342× | 1.314× |
| 284 | 12,378 bytes | 263 | start | 43.838–44.574 | 31.971–32.874 | 1.372× | 1.366× | 1.358× |
| 284 | 12,378 bytes | 263 | offset | 43.334–45.009 | 32.902–33.756 | 1.331× | 1.349× | 1.359× |
| 284 | 18,558 bytes | 257 | start | 40.950–42.318 | 31.283–32.347 | 1.304× | 1.321× | 1.298× |
| 284 | 18,558 bytes | 257 | offset | 41.979–42.285 | 32.561–33.543 | 1.278× | 1.298× | 1.296× |
| 284 | 18,558 bytes | 263 | start | 42.082–43.113 | 31.747–33.421 | 1.319× | 1.325× | 1.330× |
| 284 | 18,558 bytes | 263 | offset | 40.900–42.158 | 31.493–32.432 | 1.319× | 1.315× | 1.333× |
| 290 | Uncapped | 257 | start | 44.461–45.822 | 31.386–31.975 | 1.423× | 1.409× | 1.380× |
| 290 | Uncapped | 257 | offset | 44.842–45.843 | 31.291–32.417 | 1.429× | 1.389× | 1.416× |
| 290 | Uncapped | 263 | start | 45.631–46.131 | 31.066–31.847 | 1.443× | 1.441× | 1.432× |
| 290 | Uncapped | 263 | offset | 45.030–46.454 | 31.107–32.708 | 1.457× | 1.407× | 1.412× |
| 290 | 12,378 bytes | 257 | start | 43.675–44.977 | 32.864–33.427 | 1.322× | 1.315× | 1.334× |
| 290 | 12,378 bytes | 257 | offset | 43.590–45.267 | 32.375–32.983 | 1.323× | 1.349× | 1.347× |
| 290 | 12,378 bytes | 263 | start | 44.384–45.373 | 32.716–33.874 | 1.351× | 1.349× | 1.370× |
| 290 | 12,378 bytes | 263 | offset | 43.569–44.790 | 33.047–33.687 | 1.357× | 1.304× | 1.355× |
| 290 | 18,558 bytes | 257 | start | 40.904–42.053 | 31.720–32.204 | 1.305× | 1.299× | 1.290× |
| 290 | 18,558 bytes | 257 | offset | 41.774–42.340 | 32.100–33.275 | 1.293× | 1.292× | 1.294× |
| 290 | 18,558 bytes | 263 | start | 41.477–42.913 | 31.584–32.583 | 1.311× | 1.312× | 1.312× |
| 290 | 18,558 bytes | 263 | offset | 41.819–42.417 | 31.859–32.568 | 1.330× | 1.300× | 1.314× |
| 294 | Uncapped | 257 | start | 44.510–46.218 | 31.300–31.827 | 1.442× | 1.388× | 1.416× |
| 294 | Uncapped | 257 | offset | 44.005–46.631 | 30.601–31.950 | 1.457× | 1.423× | 1.374× |
| 294 | Uncapped | 263 | start | 45.216–46.247 | 30.946–31.626 | 1.442× | 1.447× | 1.455× |
| 294 | Uncapped | 263 | offset | 45.752–46.365 | 31.672–32.607 | 1.415× | 1.428× | 1.411× |
| 294 | 12,378 bytes | 257 | start | 44.153–45.367 | 32.935–33.820 | 1.342× | 1.336× | 1.329× |
| 294 | 12,378 bytes | 257 | offset | 44.452–45.824 | 32.876–33.396 | 1.375× | 1.332× | 1.337× |
| 294 | 12,378 bytes | 263 | start | 44.185–45.474 | 32.463–33.172 | 1.365× | 1.362× | 1.342× |
| 294 | 12,378 bytes | 263 | offset | 45.107–45.443 | 33.215–34.038 | 1.365× | 1.375× | 1.359× |
| 294 | 18,558 bytes | 257 | start | 42.231–42.428 | 32.848–32.954 | 1.302× | 1.301× | 1.287× |
| 294 | 18,558 bytes | 257 | offset | 42.341–44.146 | 32.128–33.284 | 1.339× | 1.307× | 1.312× |
| 294 | 18,558 bytes | 263 | start | 41.787–43.018 | 31.658–32.269 | 1.311× | 1.320× | 1.311× |
| 294 | 18,558 bytes | 263 | offset | 41.974–43.630 | 31.628–32.774 | 1.321× | 1.320× | 1.321× |

## Next checkpoint

Recover a fitting compact rival when both second anchors miss. Use zero-based row indices. For held stride 257 restore row 271 to its stride-263 reference and replace row 275 with a distinct ordinary row. For held stride 263 restore row 276 to its stride-257 reference and replace row 271. These changes give 1,584 short target records with both first-prefix hits, both second-anchor misses, and exactly four rival changes. The short seed has five or six changes. All direct probes still nominate 128 on PR #228, and affine replay accepts all 144 mixed streams. Enroll those cases and capture the matched baseline before changing nomination.
