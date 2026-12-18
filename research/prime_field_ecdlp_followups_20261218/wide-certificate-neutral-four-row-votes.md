# Exact retention when all three four-row windows are neutral

Each of the short windows at rows 136, 148, and 160 either matches both long-period nominees or misses both. The order of these outcomes gives eight fixture families. A shared match changes a valid suffix row just beyond the counted four rows. A shared miss changes a lower row inside the counted window. All families retain the earlier contradictory witnesses, tied intervening windows, exactly four true overlap differences, and more than four rival differences.

## Baseline and acceptance criteria

Verify 4,608 synthetic records and capture PR #205 baselines before changing selection or retained replay. The 288 timing cells cover the eight ordered combinations, both period orders, both changed-row patterns, 61–63-bit fields, and read caps of 0, 12,378, and 18,558 bytes. Require at least 1.25× pooled throughput in each target and 0.95× per prior control. Check both overlap ties, every changed row, one attempt per refill, both retained slots, and 24,720 staging bytes.

## Baseline observations

All 4,608 records matched the declared neutral windows, earlier witnesses, and overlap counts. Every stream passed affine replay. Comparisons between distinct records with the same template found four, five, six, and seven retained replay differences for zero, one, two, and three shared misses, respectively.

The instrumented PR #205 selector preserved the rival nomination in all 1,152 direct probes, with no overlap or extension checks on the neutral branch. The independent UBSan build agreed with affine replay on 4,320 decisions at all three caps.

Build the PR #205 verifier at `a2eb331` separately using the final reader from `compile_checks` with reciprocal division and membership, exceptional reciprocal checks, tangent caching, segment policy, streaming, and read-ahead. Use seeds 133–135 and this branch's fixtures. Cell medians pool the three seed medians from 15 groups of eight decisions with rotating reader order. Timing used CPU 2, GCC 14.2.0, and Python 3.12.14 on an Intel Xeon Platinum 8573C.

The 288 cell medians ranged from 43.896 to 67.735 µs per 16-record stream.

| Windows at 136, 148, 160 | Read cap | First period | Changed-row pattern | 61 bits, µs | 62 bits, µs | 63 bits, µs |
| --- | --- | ---: | --- | ---: | ---: | ---: |
| match, match, match | Uncapped | 257 | start | 55.722 | 51.525 | 53.058 |
| match, match, match | Uncapped | 257 | offset | 54.784 | 49.077 | 52.018 |
| match, match, match | Uncapped | 263 | start | 47.393 | 50.578 | 50.436 |
| match, match, match | Uncapped | 263 | offset | 43.896 | 49.647 | 52.427 |
| match, match, match | 12,378 bytes | 257 | start | 52.383 | 55.071 | 55.041 |
| match, match, match | 12,378 bytes | 257 | offset | 56.573 | 51.228 | 57.091 |
| match, match, match | 12,378 bytes | 263 | start | 51.975 | 53.841 | 51.206 |
| match, match, match | 12,378 bytes | 263 | offset | 54.236 | 58.290 | 59.710 |
| match, match, match | 18,558 bytes | 257 | start | 56.076 | 59.843 | 51.822 |
| match, match, match | 18,558 bytes | 257 | offset | 60.514 | 57.581 | 55.444 |
| match, match, match | 18,558 bytes | 263 | start | 55.130 | 52.886 | 50.680 |
| match, match, match | 18,558 bytes | 263 | offset | 48.784 | 49.714 | 53.030 |
| match, match, miss | Uncapped | 257 | start | 50.756 | 51.585 | 49.544 |
| match, match, miss | Uncapped | 257 | offset | 50.687 | 48.776 | 48.707 |
| match, match, miss | Uncapped | 263 | start | 51.228 | 44.611 | 49.179 |
| match, match, miss | Uncapped | 263 | offset | 54.833 | 52.158 | 52.365 |
| match, match, miss | 12,378 bytes | 257 | start | 53.471 | 49.804 | 55.431 |
| match, match, miss | 12,378 bytes | 257 | offset | 54.234 | 53.791 | 50.663 |
| match, match, miss | 12,378 bytes | 263 | start | 48.914 | 53.638 | 60.447 |
| match, match, miss | 12,378 bytes | 263 | offset | 50.334 | 51.712 | 60.070 |
| match, match, miss | 18,558 bytes | 257 | start | 47.337 | 56.120 | 52.032 |
| match, match, miss | 18,558 bytes | 257 | offset | 47.806 | 53.095 | 48.857 |
| match, match, miss | 18,558 bytes | 263 | start | 57.101 | 48.862 | 51.266 |
| match, match, miss | 18,558 bytes | 263 | offset | 53.145 | 54.565 | 52.359 |
| match, miss, match | Uncapped | 257 | start | 52.231 | 57.137 | 49.878 |
| match, miss, match | Uncapped | 257 | offset | 51.834 | 46.052 | 54.496 |
| match, miss, match | Uncapped | 263 | start | 55.191 | 48.283 | 48.871 |
| match, miss, match | Uncapped | 263 | offset | 45.937 | 53.676 | 50.119 |
| match, miss, match | 12,378 bytes | 257 | start | 52.591 | 64.966 | 49.696 |
| match, miss, match | 12,378 bytes | 257 | offset | 53.181 | 56.945 | 61.421 |
| match, miss, match | 12,378 bytes | 263 | start | 58.398 | 54.184 | 54.203 |
| match, miss, match | 12,378 bytes | 263 | offset | 52.904 | 59.274 | 55.358 |
| match, miss, match | 18,558 bytes | 257 | start | 47.732 | 54.515 | 53.040 |
| match, miss, match | 18,558 bytes | 257 | offset | 54.314 | 48.913 | 50.238 |
| match, miss, match | 18,558 bytes | 263 | start | 55.014 | 49.405 | 55.443 |
| match, miss, match | 18,558 bytes | 263 | offset | 47.354 | 59.167 | 49.669 |
| match, miss, miss | Uncapped | 257 | start | 48.376 | 48.721 | 56.265 |
| match, miss, miss | Uncapped | 257 | offset | 45.993 | 52.002 | 51.275 |
| match, miss, miss | Uncapped | 263 | start | 49.657 | 52.906 | 47.647 |
| match, miss, miss | Uncapped | 263 | offset | 52.368 | 44.418 | 49.369 |
| match, miss, miss | 12,378 bytes | 257 | start | 54.299 | 52.528 | 57.417 |
| match, miss, miss | 12,378 bytes | 257 | offset | 50.673 | 55.094 | 55.148 |
| match, miss, miss | 12,378 bytes | 263 | start | 52.013 | 57.173 | 51.940 |
| match, miss, miss | 12,378 bytes | 263 | offset | 58.262 | 56.718 | 54.655 |
| match, miss, miss | 18,558 bytes | 257 | start | 56.758 | 53.700 | 56.669 |
| match, miss, miss | 18,558 bytes | 257 | offset | 55.259 | 51.690 | 50.792 |
| match, miss, miss | 18,558 bytes | 263 | start | 54.081 | 52.020 | 49.725 |
| match, miss, miss | 18,558 bytes | 263 | offset | 56.094 | 51.719 | 57.728 |
| miss, match, match | Uncapped | 257 | start | 51.547 | 46.519 | 45.803 |
| miss, match, match | Uncapped | 257 | offset | 48.080 | 47.167 | 46.706 |
| miss, match, match | Uncapped | 263 | start | 51.243 | 46.415 | 54.101 |
| miss, match, match | Uncapped | 263 | offset | 48.070 | 52.601 | 49.480 |
| miss, match, match | 12,378 bytes | 257 | start | 49.826 | 56.259 | 52.618 |
| miss, match, match | 12,378 bytes | 257 | offset | 53.722 | 52.892 | 50.787 |
| miss, match, match | 12,378 bytes | 263 | start | 56.901 | 59.795 | 61.169 |
| miss, match, match | 12,378 bytes | 263 | offset | 54.576 | 54.038 | 54.872 |
| miss, match, match | 18,558 bytes | 257 | start | 52.126 | 49.294 | 48.955 |
| miss, match, match | 18,558 bytes | 257 | offset | 53.644 | 47.008 | 51.153 |
| miss, match, match | 18,558 bytes | 263 | start | 57.004 | 53.345 | 58.111 |
| miss, match, match | 18,558 bytes | 263 | offset | 53.285 | 50.581 | 47.905 |
| miss, match, miss | Uncapped | 257 | start | 50.133 | 46.925 | 48.522 |
| miss, match, miss | Uncapped | 257 | offset | 49.212 | 44.824 | 49.871 |
| miss, match, miss | Uncapped | 263 | start | 53.148 | 55.092 | 52.471 |
| miss, match, miss | Uncapped | 263 | offset | 50.983 | 48.484 | 47.569 |
| miss, match, miss | 12,378 bytes | 257 | start | 52.165 | 55.851 | 49.951 |
| miss, match, miss | 12,378 bytes | 257 | offset | 58.182 | 50.250 | 61.756 |
| miss, match, miss | 12,378 bytes | 263 | start | 54.758 | 60.683 | 53.719 |
| miss, match, miss | 12,378 bytes | 263 | offset | 54.776 | 55.408 | 52.651 |
| miss, match, miss | 18,558 bytes | 257 | start | 51.784 | 53.199 | 48.257 |
| miss, match, miss | 18,558 bytes | 257 | offset | 55.689 | 50.328 | 50.708 |
| miss, match, miss | 18,558 bytes | 263 | start | 48.844 | 49.276 | 53.826 |
| miss, match, miss | 18,558 bytes | 263 | offset | 53.164 | 52.381 | 53.506 |
| miss, miss, match | Uncapped | 257 | start | 54.237 | 45.985 | 55.924 |
| miss, miss, match | Uncapped | 257 | offset | 48.779 | 50.691 | 55.825 |
| miss, miss, match | Uncapped | 263 | start | 46.109 | 49.088 | 53.450 |
| miss, miss, match | Uncapped | 263 | offset | 52.803 | 49.479 | 57.300 |
| miss, miss, match | 12,378 bytes | 257 | start | 64.550 | 55.039 | 61.971 |
| miss, miss, match | 12,378 bytes | 257 | offset | 54.161 | 51.783 | 55.983 |
| miss, miss, match | 12,378 bytes | 263 | start | 62.792 | 54.787 | 53.378 |
| miss, miss, match | 12,378 bytes | 263 | offset | 53.260 | 51.347 | 60.036 |
| miss, miss, match | 18,558 bytes | 257 | start | 50.692 | 55.296 | 59.620 |
| miss, miss, match | 18,558 bytes | 257 | offset | 49.572 | 51.378 | 52.046 |
| miss, miss, match | 18,558 bytes | 263 | start | 48.321 | 52.471 | 49.049 |
| miss, miss, match | 18,558 bytes | 263 | offset | 51.144 | 47.635 | 58.789 |
| miss, miss, miss | Uncapped | 257 | start | 47.584 | 50.401 | 50.415 |
| miss, miss, miss | Uncapped | 257 | offset | 51.706 | 48.615 | 46.184 |
| miss, miss, miss | Uncapped | 263 | start | 50.886 | 49.098 | 55.762 |
| miss, miss, miss | Uncapped | 263 | offset | 45.350 | 53.820 | 50.943 |
| miss, miss, miss | 12,378 bytes | 257 | start | 54.697 | 63.890 | 53.294 |
| miss, miss, miss | 12,378 bytes | 257 | offset | 52.972 | 53.312 | 49.714 |
| miss, miss, miss | 12,378 bytes | 263 | start | 57.477 | 53.442 | 67.735 |
| miss, miss, miss | 12,378 bytes | 263 | offset | 59.512 | 56.787 | 56.413 |
| miss, miss, miss | 18,558 bytes | 257 | start | 50.842 | 52.799 | 50.353 |
| miss, miss, miss | 18,558 bytes | 257 | offset | 57.697 | 54.873 | 47.303 |
| miss, miss, miss | 18,558 bytes | 263 | start | 53.436 | 51.223 | 51.579 |
| miss, miss, miss | 18,558 bytes | 263 | offset | 50.208 | 57.476 | 53.893 |

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Encoded fixtures were reused across read modes in each pass. Fresh processes varied library load order across passes. Passes a and b ran on CPU 1. Passes d and e ran on CPU 2. Passes c, f, and g ran on CPU 3. The five-vCPU host had a four-CPU cgroup budget, and the parallel exact suites initially shared CPU 0. The pooled ratio is the median of the baseline-to-candidate ratios across three seeds and all complete passes for that cap. Timing includes opening the file, hashing, membership, reads, framing, and replay. GCC 14.2.0 and Python 3.12.14 ran on an x86-64 KVM guest with an Intel Xeon Platinum 8573C.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `a2eb331` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, later-separator, overlapping-period, tied-later-window, masked-witness, misleading-first-witness, misleading-later-witness, unresolved-third-window, moving-witness, misleading-scan, short-window-majority, tied-eight-row, tied-ten-row, empty-eight-row, empty-ten-row, sole-rival ten-row, one- or two-vote eight-row deficit, the one-, two-, and three-vote four-row deficit cases, and the split four-row votes. The uncapped grid uses all earlier workloads.

| Windows at 136, 148, 160 | Read mode | First period | Changed-row pattern | #205, µs | Bounded overlap filter, µs | 61-bit ratio | 62-bit ratio | 63-bit ratio |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| match, match, match | Uncapped | 257 | start | 86.395–88.705 | 47.831–48.662 | 1.795× | 1.780× | 1.827× |
| match, match, match | Uncapped | 257 | offset | 86.224–88.080 | 46.820–48.451 | 1.838× | 1.776× | 1.799× |
| match, match, match | Uncapped | 263 | start | 86.344–88.688 | 46.884–48.610 | 1.821× | 1.807× | 1.857× |
| match, match, match | Uncapped | 263 | offset | 86.134–89.116 | 47.323–48.847 | 1.819× | 1.815× | 1.813× |
| match, match, miss | Uncapped | 257 | start | 86.023–88.799 | 48.253–48.900 | 1.796× | 1.774× | 1.789× |
| match, match, miss | Uncapped | 257 | offset | 85.882–89.079 | 48.332–49.136 | 1.788× | 1.753× | 1.803× |
| match, match, miss | Uncapped | 263 | start | 88.375–89.062 | 49.101–49.689 | 1.784× | 1.789× | 1.792× |
| match, match, miss | Uncapped | 263 | offset | 85.387–91.065 | 49.193–49.468 | 1.792× | 1.749× | 1.819× |
| match, miss, match | Uncapped | 257 | start | 86.952–87.913 | 48.217–48.573 | 1.773× | 1.793× | 1.778× |
| match, miss, match | Uncapped | 257 | offset | 87.662–88.796 | 47.497–49.210 | 1.815× | 1.778× | 1.779× |
| match, miss, match | Uncapped | 263 | start | 87.062–89.198 | 47.988–48.717 | 1.803× | 1.782× | 1.774× |
| match, miss, match | Uncapped | 263 | offset | 87.831–89.095 | 47.900–48.979 | 1.766× | 1.789× | 1.774× |
| match, miss, miss | Uncapped | 257 | start | 88.417–88.507 | 49.002–50.801 | 1.743× | 1.771× | 1.768× |
| match, miss, miss | Uncapped | 257 | offset | 86.469–87.803 | 48.382–50.419 | 1.754× | 1.746× | 1.699× |
| match, miss, miss | Uncapped | 263 | start | 87.442–88.063 | 48.824–49.587 | 1.779× | 1.741× | 1.774× |
| match, miss, miss | Uncapped | 263 | offset | 84.381–88.959 | 48.831–51.634 | 1.733× | 1.742× | 1.741× |
| miss, match, match | Uncapped | 257 | start | 85.696–88.554 | 48.217–49.682 | 1.792× | 1.758× | 1.789× |
| miss, match, match | Uncapped | 257 | offset | 85.754–87.173 | 48.247–49.417 | 1.745× | 1.777× | 1.766× |
| miss, match, match | Uncapped | 263 | start | 86.079–87.434 | 48.058–48.338 | 1.759× | 1.801× | 1.796× |
| miss, match, match | Uncapped | 263 | offset | 85.905–87.026 | 48.449–48.876 | 1.763× | 1.782× | 1.803× |
| miss, match, miss | Uncapped | 257 | start | 86.559–89.463 | 49.205–50.087 | 1.814× | 1.736× | 1.744× |
| miss, match, miss | Uncapped | 257 | offset | 86.174–87.839 | 48.632–49.763 | 1.785× | 1.754× | 1.760× |
| miss, match, miss | Uncapped | 263 | start | 86.797–88.275 | 48.922–51.375 | 1.798× | 1.740× | 1.764× |
| miss, match, miss | Uncapped | 263 | offset | 85.853–87.191 | 48.690–48.819 | 1.750× | 1.777× | 1.794× |
| miss, miss, match | Uncapped | 257 | start | 86.914–87.746 | 48.387–49.330 | 1.781× | 1.752× | 1.794× |
| miss, miss, match | Uncapped | 257 | offset | 86.391–87.503 | 49.208–49.698 | 1.784× | 1.734× | 1.752× |
| miss, miss, match | Uncapped | 263 | start | 84.768–87.915 | 49.391–49.881 | 1.746× | 1.718× | 1.758× |
| miss, miss, match | Uncapped | 263 | offset | 87.593–89.124 | 49.055–50.472 | 1.805× | 1.761× | 1.736× |
| miss, miss, miss | Uncapped | 257 | start | 86.388–89.229 | 48.857–50.386 | 1.710× | 1.760× | 1.698× |
| miss, miss, miss | Uncapped | 257 | offset | 86.049–87.690 | 49.258–50.621 | 1.714× | 1.702× | 1.720× |
| miss, miss, miss | Uncapped | 263 | start | 85.969–88.999 | 50.304–50.654 | 1.759× | 1.750× | 1.743× |
| miss, miss, miss | Uncapped | 263 | offset | 87.052–88.202 | 49.611–51.269 | 1.739× | 1.744× | 1.701× |
| match, match, match | 12,378 bytes | 257 | start | 95.596–96.475 | 39.922–40.032 | 2.395× | 2.355× | 2.444× |
| match, match, match | 12,378 bytes | 257 | offset | 96.714–98.294 | 39.937–40.615 | 2.415× | 2.329× | 2.421× |
| match, match, match | 12,378 bytes | 263 | start | 99.279–99.831 | 40.714–41.410 | 2.437× | 2.375× | 2.463× |
| match, match, match | 12,378 bytes | 263 | offset | 96.036–100.568 | 40.020–41.410 | 2.386× | 2.381× | 2.412× |
| match, match, miss | 12,378 bytes | 257 | start | 95.901–99.803 | 41.380–42.227 | 2.346× | 2.282× | 2.298× |
| match, match, miss | 12,378 bytes | 257 | offset | 95.248–97.972 | 40.936–42.046 | 2.405× | 2.298× | 2.327× |
| match, match, miss | 12,378 bytes | 263 | start | 98.072–98.458 | 40.830–42.272 | 2.365× | 2.301× | 2.380× |
| match, match, miss | 12,378 bytes | 263 | offset | 97.577–100.271 | 41.126–42.427 | 2.293× | 2.325× | 2.361× |
| match, miss, match | 12,378 bytes | 257 | start | 95.084–100.242 | 41.356–41.997 | 2.364× | 2.315× | 2.381× |
| match, miss, match | 12,378 bytes | 257 | offset | 95.566–97.402 | 41.127–42.489 | 2.270× | 2.310× | 2.391× |
| match, miss, match | 12,378 bytes | 263 | start | 98.451–99.174 | 40.700–41.457 | 2.355× | 2.383× | 2.355× |
| match, miss, match | 12,378 bytes | 263 | offset | 97.219–99.802 | 40.907–41.818 | 2.353× | 2.347× | 2.343× |
| match, miss, miss | 12,378 bytes | 257 | start | 96.091–97.928 | 41.879–42.613 | 2.271× | 2.243× | 2.292× |
| match, miss, miss | 12,378 bytes | 257 | offset | 95.965–99.052 | 42.108–42.492 | 2.219× | 2.256× | 2.327× |
| match, miss, miss | 12,378 bytes | 263 | start | 98.245–98.897 | 41.792–41.921 | 2.328× | 2.339× | 2.326× |
| match, miss, miss | 12,378 bytes | 263 | offset | 97.008–99.418 | 42.332–42.589 | 2.282× | 2.290× | 2.272× |
| miss, match, match | 12,378 bytes | 257 | start | 95.796–98.763 | 40.506–42.242 | 2.342× | 2.285× | 2.336× |
| miss, match, match | 12,378 bytes | 257 | offset | 96.379–98.466 | 40.983–42.246 | 2.330× | 2.308× | 2.321× |
| miss, match, match | 12,378 bytes | 263 | start | 97.904–98.821 | 40.844–42.894 | 2.328× | 2.366× | 2.368× |
| miss, match, match | 12,378 bytes | 263 | offset | 97.595–100.135 | 40.994–41.864 | 2.346× | 2.380× | 2.370× |
| miss, match, miss | 12,378 bytes | 257 | start | 97.081–99.566 | 41.074–42.393 | 2.317× | 2.264× | 2.300× |
| miss, match, miss | 12,378 bytes | 257 | offset | 95.665–99.126 | 41.343–42.861 | 2.300× | 2.260× | 2.292× |
| miss, match, miss | 12,378 bytes | 263 | start | 98.330–100.325 | 41.682–42.388 | 2.318× | 2.322× | 2.346× |
| miss, match, miss | 12,378 bytes | 263 | offset | 98.503–99.814 | 42.790–43.727 | 2.284× | 2.285× | 2.354× |
| miss, miss, match | 12,378 bytes | 257 | start | 96.469–99.797 | 41.871–42.922 | 2.320× | 2.260× | 2.278× |
| miss, miss, match | 12,378 bytes | 257 | offset | 97.013–98.920 | 42.371–42.695 | 2.335× | 2.275× | 2.308× |
| miss, miss, match | 12,378 bytes | 263 | start | 96.455–99.003 | 42.065–42.431 | 2.273× | 2.291× | 2.311× |
| miss, miss, match | 12,378 bytes | 263 | offset | 98.926–101.168 | 42.311–43.063 | 2.282× | 2.305× | 2.313× |
| miss, miss, miss | 12,378 bytes | 257 | start | 97.895–99.817 | 41.920–43.564 | 2.279× | 2.254× | 2.331× |
| miss, miss, miss | 12,378 bytes | 257 | offset | 96.558–98.066 | 42.612–43.456 | 2.261× | 2.211× | 2.262× |
| miss, miss, miss | 12,378 bytes | 263 | start | 97.933–99.128 | 42.589–43.995 | 2.206× | 2.292× | 2.242× |
| miss, miss, miss | 12,378 bytes | 263 | offset | 97.772–99.421 | 43.152–43.883 | 2.229× | 2.245× | 2.231× |
| match, match, match | 18,558 bytes | 257 | start | 92.102–93.098 | 40.683–41.135 | 2.230× | 2.251× | 2.271× |
| match, match, match | 18,558 bytes | 257 | offset | 91.920–94.365 | 40.409–41.871 | 2.215× | 2.258× | 2.259× |
| match, match, match | 18,558 bytes | 263 | start | 91.195–93.447 | 40.101–41.343 | 2.218× | 2.235× | 2.298× |
| match, match, match | 18,558 bytes | 263 | offset | 92.365–93.964 | 41.084–41.747 | 2.187× | 2.251× | 2.271× |
| match, match, miss | 18,558 bytes | 257 | start | 91.934–95.065 | 41.132–42.143 | 2.183× | 2.199× | 2.205× |
| match, match, miss | 18,558 bytes | 257 | offset | 92.622–96.666 | 41.545–42.844 | 2.190× | 2.205× | 2.227× |
| match, match, miss | 18,558 bytes | 263 | start | 91.901–95.328 | 41.371–42.806 | 2.213× | 2.173× | 2.200× |
| match, match, miss | 18,558 bytes | 263 | offset | 93.248–95.864 | 43.066–43.615 | 2.161× | 2.189× | 2.218× |
| match, miss, match | 18,558 bytes | 257 | start | 92.700–93.899 | 41.317–42.144 | 2.169× | 2.197× | 2.217× |
| match, miss, match | 18,558 bytes | 257 | offset | 93.019–94.591 | 41.487–41.834 | 2.171× | 2.184× | 2.211× |
| match, miss, match | 18,558 bytes | 263 | start | 91.146–93.888 | 41.285–42.953 | 2.159× | 2.126× | 2.229× |
| match, miss, match | 18,558 bytes | 263 | offset | 92.651–97.080 | 42.136–42.268 | 2.179× | 2.239× | 2.210× |
| match, miss, miss | 18,558 bytes | 257 | start | 90.373–92.590 | 41.753–42.668 | 2.165× | 2.145× | 2.152× |
| match, miss, miss | 18,558 bytes | 257 | offset | 91.889–94.304 | 42.726–42.878 | 2.160× | 2.146× | 2.106× |
| match, miss, miss | 18,558 bytes | 263 | start | 91.676–94.478 | 42.057–43.102 | 2.108× | 2.071× | 2.187× |
| match, miss, miss | 18,558 bytes | 263 | offset | 92.424–95.737 | 43.332–43.769 | 2.146× | 2.119× | 2.140× |
| miss, match, match | 18,558 bytes | 257 | start | 90.636–92.518 | 41.358–43.012 | 2.169× | 2.148× | 2.182× |
| miss, match, match | 18,558 bytes | 257 | offset | 93.055–94.681 | 41.619–42.951 | 2.164× | 2.112× | 2.200× |
| miss, match, match | 18,558 bytes | 263 | start | 93.118–94.148 | 41.923–43.829 | 2.194× | 2.200× | 2.182× |
| miss, match, match | 18,558 bytes | 263 | offset | 91.028–94.615 | 41.352–42.354 | 2.183× | 2.223× | 2.208× |
| miss, match, miss | 18,558 bytes | 257 | start | 92.103–93.643 | 42.562–42.867 | 2.171× | 2.165× | 2.190× |
| miss, match, miss | 18,558 bytes | 257 | offset | 90.474–94.177 | 42.170–43.241 | 2.146× | 2.147× | 2.180× |
| miss, match, miss | 18,558 bytes | 263 | start | 92.959–94.698 | 42.265–43.184 | 2.198× | 2.208× | 2.192× |
| miss, match, miss | 18,558 bytes | 263 | offset | 93.487–93.941 | 42.289–43.792 | 2.185× | 2.163× | 2.169× |
| miss, miss, match | 18,558 bytes | 257 | start | 91.429–93.604 | 42.787–43.712 | 2.136× | 2.077× | 2.205× |
| miss, miss, match | 18,558 bytes | 257 | offset | 93.641–96.043 | 42.766–44.613 | 2.121× | 2.127× | 2.124× |
| miss, miss, match | 18,558 bytes | 263 | start | 93.084–94.514 | 43.051–43.476 | 2.167× | 2.156× | 2.171× |
| miss, miss, match | 18,558 bytes | 263 | offset | 90.897–95.320 | 42.493–43.604 | 2.102× | 2.200× | 2.175× |
| miss, miss, miss | 18,558 bytes | 257 | start | 91.982–93.415 | 42.554–44.694 | 2.131× | 2.061× | 2.115× |
| miss, miss, miss | 18,558 bytes | 257 | offset | 90.089–94.062 | 43.714–45.345 | 2.093× | 2.064× | 2.100× |
| miss, miss, miss | 18,558 bytes | 263 | start | 93.873–94.112 | 43.385–44.455 | 2.168× | 2.110× | 2.126× |
| miss, miss, miss | 18,558 bytes | 263 | offset | 91.215–96.880 | 43.614–44.783 | 2.133× | 2.113× | 2.117× |

All 288 target cells reached **1.698–2.463×** pooled throughput. The lowest pooled control was 0.956×. The lowest individual control median was 0.834×. Of 21,441 individual control medians, 1358 fell below 0.95×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #205 | Workload at the minimum |
| --- | ---: | ---: | --- |
| Uncapped | 1167 | 0.956× | `miss160263-all-leading-periods-start`, 63 bits |
| 12,378 bytes | 948 | 0.956× | `absent136257-all-leading-periods-start`, 62 bits |
| 18,558 bytes | 948 | 0.960× | `dual160257-all-leading-periods-start`, 63 bits |

## Selection and replay bounds

The four-row margin counts exclusive matches for the earlier nominee minus exclusive matches for the rival. A margin of zero follows from either one vote per nominee or three neutral windows. A shared match and a shared miss each contribute zero. The selector now compares exact overlaps in both zero-margin cases. The earlier period replaces the rival only when it alone fits the four-mismatch bound. When both periods fit or both exceed the bound, the rival remains nominated.

All eight neutral fixtures have four differences in a record's overlap at its true stride. Comparing a later record with a retained seed changes the count. A shared miss changes a lower row, which can differ in both aligned copies relative to that seed. A shared match changes an upper row only. The rescue-window change adds one upper-row difference in every family. Independent comparisons found four, five, six, and seven retained replay differences for zero, one, two, and three shared misses respectively.

Aligned long-period replay uses a seven-row limit. It checks every span against the verified seed and validates every differing row arithmetically, including the seventh. The local array holds one additional row pointer. The initial proof and overlap filter still use four differences, and the staging array is 24,720 bytes.

## Verification and limits

The broad uncapped and focused UBSan suites passed at all three widths. All 7,056 target decisions agreed with affine replay across all seeds, all eight patterns, and read caps of 0, 37, 12,378, and 18,558 bytes. Instrumentation exercised both overlap ties, malformed seeds and changed rows, invalid seventh replay changes, shorter cycles, rejected hints, one proof attempt per refill, and both retained slots. Partial pipes passed, and overlapping unread bytes were observed at caps of 0 and 18,558 bytes.

All 9,189 prior control decisions and recorded path counters matched PR #205. Zero prior controls reached the neutral comparison or seven-row retained replay. All 53 repository unit tests passed.

To reproduce the full uncapped exact suite, run:

```sh
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py \
    --read-ahead --sanitize --checks-only
```

These timings apply to the tested synthetic 512-row records, period schedules, field widths, and read boundaries.

## Next checkpoint

Reverse the earlier witnesses so the true period is nominated later. Test the 22 four-row patterns with a positive margin for the earlier rival. The independent fixture generator verified 12,672 records against affine replay. Measure all 792 baseline timing cells before changing that branch. Preserve the earlier nomination on both overlap ties and promote the later period only when its exact overlap is the sole fit.
