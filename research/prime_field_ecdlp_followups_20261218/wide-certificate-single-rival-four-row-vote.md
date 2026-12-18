# Exact retention with one exclusive rival vote at four rows

The later of the two decoy windows votes only for the rival. The other two windows contribute zero. The `agree` family matches both nominees at both windows, and the `absent` family misses both nominees at both windows. In the `clean` and `other` families, one neutral window matches both and the other misses both. The changed suffix row for a shared match sits just beyond the counted four rows. A shared miss instead changes the lower row inside the four-row window. All four families preserve the earlier conflicting witnesses, the intervening ties, and four true overlap differences.

## Baseline and acceptance criteria

Verify 6,912 records and independently build PR #203 before modifying selection. The 432 timing cells cover all four neutral-window configurations, clean rows 136, 148, and 160, both period orders, both changed-row patterns, 61–63-bit fields, and read caps 0, 12,378, and 18,558. Require 1.25× pooled throughput per target and at least 0.95× per prior control. Preserve exact seed and changed-row proof, both filter ties, one proof attempt per refill, both retained slots, and 24,720 staging bytes.

## Baseline observations

All 6,912 records matched the declared vote margins, the earlier witnesses, and the exact overlap counts. The two templates in each stream shared only the six-row leading motif. The instrumented PR #203 selector chose the rival after the four-row scan with a single exclusive rival vote and two neutral windows in all 1,728 direct probes. The eight- and ten-row extensions and the full-overlap comparison were skipped on these paths.

Affine replay and the independent UBSan reader agreed at all three caps on valid streams, an invalid changed row, a shorter first record, a partial final header, and a partial final body.

Build the PR #203 sources at `9ed4de3` separately. Use the last reader returned by `compile_checks` with reciprocal division and membership, exceptional reciprocal checks, tangent caching, segment policy, streaming, and read-ahead. Encode this branch's fixtures once per seed, and pass the same file to each reader with caps 0, 12,378, and 18,558. Use the existing `measure` function with its 15 groups of eight decisions and rotating method order. Each cell shows the median of the three seed medians. Timing ran on CPU 2 with GCC 14.2.0 and Python 3.12.14 on an Intel Xeon Platinum 8573C.

The 432 baseline cell medians ranged from 44.607 to 58.285 µs per 16-record stream.

| Family | Read cap | Clean row | First period | Changed-row pattern | 61 bits, µs | 62 bits, µs | 63 bits, µs |
| --- | --- | ---: | ---: | --- | ---: | ---: | ---: |
| `agree` | Uncapped | 136 | 257 | start | 46.182 | 47.623 | 45.903 |
| `agree` | Uncapped | 136 | 257 | offset | 46.693 | 45.987 | 45.751 |
| `agree` | Uncapped | 136 | 263 | start | 45.820 | 48.170 | 46.855 |
| `agree` | Uncapped | 136 | 263 | offset | 47.198 | 46.958 | 45.959 |
| `agree` | Uncapped | 148 | 257 | start | 45.747 | 50.852 | 48.670 |
| `agree` | Uncapped | 148 | 257 | offset | 47.977 | 47.103 | 45.685 |
| `agree` | Uncapped | 148 | 263 | start | 45.838 | 48.124 | 46.669 |
| `agree` | Uncapped | 148 | 263 | offset | 46.245 | 46.017 | 46.094 |
| `agree` | Uncapped | 160 | 257 | start | 50.330 | 46.569 | 45.792 |
| `agree` | Uncapped | 160 | 257 | offset | 45.859 | 44.693 | 46.052 |
| `agree` | Uncapped | 160 | 263 | start | 45.563 | 46.506 | 45.871 |
| `agree` | Uncapped | 160 | 263 | offset | 45.263 | 48.480 | 48.397 |
| `agree` | 12,378 bytes | 136 | 257 | start | 51.621 | 53.116 | 50.626 |
| `agree` | 12,378 bytes | 136 | 257 | offset | 50.372 | 50.707 | 49.852 |
| `agree` | 12,378 bytes | 136 | 263 | start | 50.668 | 50.833 | 51.794 |
| `agree` | 12,378 bytes | 136 | 263 | offset | 52.786 | 51.037 | 51.283 |
| `agree` | 12,378 bytes | 148 | 257 | start | 50.927 | 53.789 | 53.950 |
| `agree` | 12,378 bytes | 148 | 257 | offset | 51.907 | 51.623 | 50.648 |
| `agree` | 12,378 bytes | 148 | 263 | start | 51.304 | 51.784 | 52.821 |
| `agree` | 12,378 bytes | 148 | 263 | offset | 51.249 | 50.139 | 53.212 |
| `agree` | 12,378 bytes | 160 | 257 | start | 51.627 | 50.658 | 51.386 |
| `agree` | 12,378 bytes | 160 | 257 | offset | 50.814 | 49.757 | 51.054 |
| `agree` | 12,378 bytes | 160 | 263 | start | 50.892 | 50.537 | 52.919 |
| `agree` | 12,378 bytes | 160 | 263 | offset | 50.449 | 52.764 | 52.463 |
| `agree` | 18,558 bytes | 136 | 257 | start | 49.451 | 50.066 | 48.586 |
| `agree` | 18,558 bytes | 136 | 257 | offset | 48.575 | 48.804 | 48.191 |
| `agree` | 18,558 bytes | 136 | 263 | start | 47.854 | 48.771 | 48.590 |
| `agree` | 18,558 bytes | 136 | 263 | offset | 49.810 | 49.748 | 49.895 |
| `agree` | 18,558 bytes | 148 | 257 | start | 47.790 | 48.430 | 49.510 |
| `agree` | 18,558 bytes | 148 | 257 | offset | 48.352 | 49.493 | 48.596 |
| `agree` | 18,558 bytes | 148 | 263 | start | 48.280 | 48.535 | 51.950 |
| `agree` | 18,558 bytes | 148 | 263 | offset | 48.814 | 47.824 | 48.882 |
| `agree` | 18,558 bytes | 160 | 257 | start | 49.339 | 49.557 | 49.945 |
| `agree` | 18,558 bytes | 160 | 257 | offset | 48.520 | 46.069 | 47.625 |
| `agree` | 18,558 bytes | 160 | 263 | start | 48.108 | 49.094 | 48.396 |
| `agree` | 18,558 bytes | 160 | 263 | offset | 49.258 | 51.477 | 49.743 |
| `absent` | Uncapped | 136 | 257 | start | 46.480 | 45.423 | 46.882 |
| `absent` | Uncapped | 136 | 257 | offset | 47.997 | 46.850 | 45.618 |
| `absent` | Uncapped | 136 | 263 | start | 46.939 | 46.176 | 49.420 |
| `absent` | Uncapped | 136 | 263 | offset | 47.769 | 47.080 | 46.509 |
| `absent` | Uncapped | 148 | 257 | start | 47.576 | 47.253 | 46.322 |
| `absent` | Uncapped | 148 | 257 | offset | 45.851 | 46.614 | 48.234 |
| `absent` | Uncapped | 148 | 263 | start | 49.287 | 50.257 | 46.762 |
| `absent` | Uncapped | 148 | 263 | offset | 48.083 | 45.375 | 45.707 |
| `absent` | Uncapped | 160 | 257 | start | 46.082 | 47.002 | 46.233 |
| `absent` | Uncapped | 160 | 257 | offset | 46.116 | 45.016 | 49.155 |
| `absent` | Uncapped | 160 | 263 | start | 46.600 | 45.947 | 46.276 |
| `absent` | Uncapped | 160 | 263 | offset | 47.804 | 51.930 | 46.213 |
| `absent` | 12,378 bytes | 136 | 257 | start | 52.098 | 51.310 | 51.390 |
| `absent` | 12,378 bytes | 136 | 257 | offset | 51.898 | 51.391 | 51.358 |
| `absent` | 12,378 bytes | 136 | 263 | start | 51.612 | 51.371 | 53.303 |
| `absent` | 12,378 bytes | 136 | 263 | offset | 52.467 | 51.928 | 52.512 |
| `absent` | 12,378 bytes | 148 | 257 | start | 50.863 | 54.340 | 51.579 |
| `absent` | 12,378 bytes | 148 | 257 | offset | 50.694 | 50.910 | 53.769 |
| `absent` | 12,378 bytes | 148 | 263 | start | 50.992 | 52.896 | 52.150 |
| `absent` | 12,378 bytes | 148 | 263 | offset | 55.586 | 50.130 | 50.773 |
| `absent` | 12,378 bytes | 160 | 257 | start | 51.505 | 54.079 | 52.343 |
| `absent` | 12,378 bytes | 160 | 257 | offset | 51.332 | 51.398 | 53.538 |
| `absent` | 12,378 bytes | 160 | 263 | start | 51.629 | 51.791 | 51.705 |
| `absent` | 12,378 bytes | 160 | 263 | offset | 52.942 | 52.279 | 52.490 |
| `absent` | 18,558 bytes | 136 | 257 | start | 48.609 | 48.442 | 48.421 |
| `absent` | 18,558 bytes | 136 | 257 | offset | 48.908 | 49.374 | 48.843 |
| `absent` | 18,558 bytes | 136 | 263 | start | 51.442 | 47.368 | 49.978 |
| `absent` | 18,558 bytes | 136 | 263 | offset | 50.634 | 49.110 | 48.759 |
| `absent` | 18,558 bytes | 148 | 257 | start | 49.527 | 49.611 | 48.755 |
| `absent` | 18,558 bytes | 148 | 257 | offset | 47.757 | 49.203 | 49.523 |
| `absent` | 18,558 bytes | 148 | 263 | start | 48.891 | 50.277 | 49.269 |
| `absent` | 18,558 bytes | 148 | 263 | offset | 51.476 | 47.360 | 48.007 |
| `absent` | 18,558 bytes | 160 | 257 | start | 48.901 | 49.081 | 48.686 |
| `absent` | 18,558 bytes | 160 | 257 | offset | 48.685 | 46.886 | 49.219 |
| `absent` | 18,558 bytes | 160 | 263 | start | 48.114 | 49.223 | 48.521 |
| `absent` | 18,558 bytes | 160 | 263 | offset | 49.785 | 53.013 | 48.408 |
| `clean` | Uncapped | 136 | 257 | start | 46.620 | 45.535 | 49.581 |
| `clean` | Uncapped | 136 | 257 | offset | 46.507 | 50.478 | 45.542 |
| `clean` | Uncapped | 136 | 263 | start | 44.788 | 46.072 | 46.035 |
| `clean` | Uncapped | 136 | 263 | offset | 46.057 | 46.772 | 52.812 |
| `clean` | Uncapped | 148 | 257 | start | 47.299 | 44.988 | 47.812 |
| `clean` | Uncapped | 148 | 257 | offset | 45.709 | 47.647 | 46.095 |
| `clean` | Uncapped | 148 | 263 | start | 47.380 | 48.288 | 48.881 |
| `clean` | Uncapped | 148 | 263 | offset | 46.492 | 46.630 | 49.046 |
| `clean` | Uncapped | 160 | 257 | start | 48.463 | 46.307 | 46.194 |
| `clean` | Uncapped | 160 | 257 | offset | 46.237 | 44.607 | 46.096 |
| `clean` | Uncapped | 160 | 263 | start | 46.778 | 47.565 | 46.426 |
| `clean` | Uncapped | 160 | 263 | offset | 45.563 | 45.506 | 47.780 |
| `clean` | 12,378 bytes | 136 | 257 | start | 50.058 | 50.247 | 52.090 |
| `clean` | 12,378 bytes | 136 | 257 | offset | 53.737 | 50.686 | 50.888 |
| `clean` | 12,378 bytes | 136 | 263 | start | 51.827 | 51.844 | 51.277 |
| `clean` | 12,378 bytes | 136 | 263 | offset | 51.335 | 52.172 | 51.997 |
| `clean` | 12,378 bytes | 148 | 257 | start | 58.285 | 50.384 | 52.582 |
| `clean` | 12,378 bytes | 148 | 257 | offset | 50.505 | 51.826 | 51.159 |
| `clean` | 12,378 bytes | 148 | 263 | start | 52.255 | 50.761 | 54.741 |
| `clean` | 12,378 bytes | 148 | 263 | offset | 50.841 | 51.274 | 55.849 |
| `clean` | 12,378 bytes | 160 | 257 | start | 53.897 | 54.093 | 51.143 |
| `clean` | 12,378 bytes | 160 | 257 | offset | 50.815 | 49.749 | 51.215 |
| `clean` | 12,378 bytes | 160 | 263 | start | 49.876 | 53.432 | 52.111 |
| `clean` | 12,378 bytes | 160 | 263 | offset | 50.143 | 50.966 | 52.862 |
| `clean` | 18,558 bytes | 136 | 257 | start | 47.950 | 47.672 | 52.977 |
| `clean` | 18,558 bytes | 136 | 257 | offset | 49.348 | 54.052 | 49.197 |
| `clean` | 18,558 bytes | 136 | 263 | start | 48.585 | 48.486 | 49.447 |
| `clean` | 18,558 bytes | 136 | 263 | offset | 49.312 | 50.227 | 48.844 |
| `clean` | 18,558 bytes | 148 | 257 | start | 49.725 | 48.769 | 49.396 |
| `clean` | 18,558 bytes | 148 | 257 | offset | 48.433 | 48.205 | 48.043 |
| `clean` | 18,558 bytes | 148 | 263 | start | 50.688 | 48.433 | 49.058 |
| `clean` | 18,558 bytes | 148 | 263 | offset | 48.940 | 48.172 | 49.596 |
| `clean` | 18,558 bytes | 160 | 257 | start | 49.986 | 50.420 | 48.466 |
| `clean` | 18,558 bytes | 160 | 257 | offset | 48.313 | 46.676 | 49.255 |
| `clean` | 18,558 bytes | 160 | 263 | start | 49.378 | 50.656 | 51.942 |
| `clean` | 18,558 bytes | 160 | 263 | offset | 47.646 | 48.371 | 49.861 |
| `other` | Uncapped | 136 | 257 | start | 46.252 | 47.947 | 47.218 |
| `other` | Uncapped | 136 | 257 | offset | 47.299 | 46.014 | 47.051 |
| `other` | Uncapped | 136 | 263 | start | 46.089 | 47.482 | 48.520 |
| `other` | Uncapped | 136 | 263 | offset | 46.957 | 48.378 | 46.911 |
| `other` | Uncapped | 148 | 257 | start | 45.892 | 48.566 | 45.951 |
| `other` | Uncapped | 148 | 257 | offset | 51.065 | 45.536 | 45.834 |
| `other` | Uncapped | 148 | 263 | start | 45.844 | 44.991 | 45.629 |
| `other` | Uncapped | 148 | 263 | offset | 46.516 | 46.260 | 45.538 |
| `other` | Uncapped | 160 | 257 | start | 47.406 | 45.712 | 45.733 |
| `other` | Uncapped | 160 | 257 | offset | 46.548 | 47.581 | 46.704 |
| `other` | Uncapped | 160 | 263 | start | 47.601 | 46.257 | 47.405 |
| `other` | Uncapped | 160 | 263 | offset | 46.651 | 46.746 | 49.494 |
| `other` | 12,378 bytes | 136 | 257 | start | 50.886 | 50.738 | 51.394 |
| `other` | 12,378 bytes | 136 | 257 | offset | 52.222 | 51.343 | 50.904 |
| `other` | 12,378 bytes | 136 | 263 | start | 50.947 | 51.418 | 53.962 |
| `other` | 12,378 bytes | 136 | 263 | offset | 52.249 | 51.968 | 51.336 |
| `other` | 12,378 bytes | 148 | 257 | start | 50.696 | 53.013 | 50.129 |
| `other` | 12,378 bytes | 148 | 257 | offset | 53.997 | 50.381 | 51.601 |
| `other` | 12,378 bytes | 148 | 263 | start | 51.373 | 52.823 | 52.943 |
| `other` | 12,378 bytes | 148 | 263 | offset | 50.914 | 54.656 | 51.312 |
| `other` | 12,378 bytes | 160 | 257 | start | 53.580 | 52.517 | 51.194 |
| `other` | 12,378 bytes | 160 | 257 | offset | 54.553 | 51.930 | 51.532 |
| `other` | 12,378 bytes | 160 | 263 | start | 52.864 | 51.052 | 53.056 |
| `other` | 12,378 bytes | 160 | 263 | offset | 50.398 | 52.064 | 52.825 |
| `other` | 18,558 bytes | 136 | 257 | start | 48.581 | 50.560 | 48.370 |
| `other` | 18,558 bytes | 136 | 257 | offset | 48.248 | 50.361 | 48.468 |
| `other` | 18,558 bytes | 136 | 263 | start | 48.236 | 49.449 | 49.455 |
| `other` | 18,558 bytes | 136 | 263 | offset | 49.497 | 49.204 | 48.828 |
| `other` | 18,558 bytes | 148 | 257 | start | 48.690 | 48.699 | 48.627 |
| `other` | 18,558 bytes | 148 | 257 | offset | 52.389 | 48.497 | 49.099 |
| `other` | 18,558 bytes | 148 | 263 | start | 47.997 | 49.047 | 48.567 |
| `other` | 18,558 bytes | 148 | 263 | offset | 48.143 | 52.641 | 48.291 |
| `other` | 18,558 bytes | 160 | 257 | start | 50.684 | 48.673 | 49.231 |
| `other` | 18,558 bytes | 160 | 257 | offset | 48.957 | 47.966 | 48.945 |
| `other` | 18,558 bytes | 160 | 263 | start | 47.408 | 48.697 | 49.829 |
| `other` | 18,558 bytes | 160 | 263 | offset | 48.093 | 51.220 | 50.439 |

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Encoded fixtures were reused across read modes in each pass. Fresh processes varied library load order across passes. Passes a and b ran on CPU 1. Passes d and e ran on CPU 2. Passes c, f, and g ran on CPU 3. The five-vCPU host had a four-CPU cgroup budget, and the parallel exact suites initially shared CPU 0. The pooled ratio is the median of the baseline-to-candidate ratios across three seeds and all complete passes for that cap. Timing includes opening the file, hashing, membership, reads, framing, and replay. GCC 14.2.0 and Python 3.12.14 ran on an x86-64 KVM guest with an Intel Xeon Platinum 8573C.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `9ed4de3` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, later-separator, overlapping-period, tied-later-window, masked-witness, misleading-first-witness, misleading-later-witness, unresolved-third-window, moving-witness, misleading-scan, short-window-majority, tied-eight-row, tied-ten-row, empty-eight-row, empty-ten-row, sole-rival ten-row, one- or two-vote eight-row deficit, and two- and three-vote four-row deficit cases. The uncapped grid uses all earlier workloads.

| Family | Read mode | Clean row | First period | Changed-row pattern | #203, µs | Bounded overlap filter, µs | 61-bit ratio | 62-bit ratio | 63-bit ratio |
| --- | --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| `agree` | Uncapped | 136 | 257 | start | 86.087–87.019 | 46.123–48.144 | 1.864× | 1.851× | 1.821× |
| `agree` | Uncapped | 136 | 257 | offset | 84.929–89.426 | 46.649–46.890 | 1.898× | 1.815× | 1.841× |
| `agree` | Uncapped | 136 | 263 | start | 87.696–88.372 | 46.412–47.665 | 1.851× | 1.873× | 1.862× |
| `agree` | Uncapped | 136 | 263 | offset | 86.546–88.706 | 47.217–47.525 | 1.879× | 1.858× | 1.817× |
| `agree` | Uncapped | 148 | 257 | start | 87.468–88.026 | 45.972–47.228 | 1.862× | 1.842× | 1.859× |
| `agree` | Uncapped | 148 | 257 | offset | 87.251–88.104 | 46.079–46.930 | 1.892× | 1.862× | 1.882× |
| `agree` | Uncapped | 148 | 263 | start | 87.245–88.832 | 46.347–46.704 | 1.900× | 1.844× | 1.884× |
| `agree` | Uncapped | 148 | 263 | offset | 86.999–88.498 | 45.577–46.572 | 1.871× | 1.899× | 1.851× |
| `agree` | Uncapped | 160 | 257 | start | 85.619–88.646 | 45.710–46.625 | 1.862× | 1.852× | 1.855× |
| `agree` | Uncapped | 160 | 257 | offset | 86.177–88.093 | 46.907–47.026 | 1.877× | 1.824× | 1.815× |
| `agree` | Uncapped | 160 | 263 | start | 87.032–88.032 | 47.130–47.714 | 1.855× | 1.863× | 1.827× |
| `agree` | Uncapped | 160 | 263 | offset | 86.056–88.332 | 45.704–46.748 | 1.843× | 1.899× | 1.851× |
| `absent` | Uncapped | 136 | 257 | start | 85.701–87.661 | 48.319–48.895 | 1.755× | 1.759× | 1.746× |
| `absent` | Uncapped | 136 | 257 | offset | 85.023–88.455 | 48.027–49.072 | 1.788× | 1.784× | 1.784× |
| `absent` | Uncapped | 136 | 263 | start | 87.380–88.428 | 47.902–49.632 | 1.802× | 1.772× | 1.813× |
| `absent` | Uncapped | 136 | 263 | offset | 87.149–88.174 | 47.861–48.254 | 1.786× | 1.786× | 1.809× |
| `absent` | Uncapped | 148 | 257 | start | 85.840–87.484 | 48.177–49.341 | 1.791× | 1.787× | 1.741× |
| `absent` | Uncapped | 148 | 257 | offset | 86.065–87.558 | 47.762–48.754 | 1.782× | 1.771× | 1.801× |
| `absent` | Uncapped | 148 | 263 | start | 85.703–88.053 | 48.083–48.705 | 1.772× | 1.790× | 1.784× |
| `absent` | Uncapped | 148 | 263 | offset | 86.663–88.351 | 48.516–49.350 | 1.795× | 1.755× | 1.777× |
| `absent` | Uncapped | 160 | 257 | start | 86.370–89.445 | 48.550–49.683 | 1.793× | 1.786× | 1.772× |
| `absent` | Uncapped | 160 | 257 | offset | 84.513–87.034 | 47.794–48.612 | 1.776× | 1.784× | 1.781× |
| `absent` | Uncapped | 160 | 263 | start | 86.172–86.999 | 47.835–49.105 | 1.761× | 1.785× | 1.790× |
| `absent` | Uncapped | 160 | 263 | offset | 87.314–89.152 | 48.233–49.484 | 1.757× | 1.779× | 1.787× |
| `clean` | Uncapped | 136 | 257 | start | 85.021–87.997 | 47.086–48.289 | 1.835× | 1.804× | 1.823× |
| `clean` | Uncapped | 136 | 257 | offset | 84.264–87.940 | 47.223–47.716 | 1.818× | 1.782× | 1.815× |
| `clean` | Uncapped | 136 | 263 | start | 86.356–87.764 | 47.409–48.252 | 1.806× | 1.799× | 1.783× |
| `clean` | Uncapped | 136 | 263 | offset | 86.920–88.453 | 47.297–49.051 | 1.784× | 1.802× | 1.827× |
| `clean` | Uncapped | 148 | 257 | start | 84.788–86.761 | 46.890–47.323 | 1.825× | 1.817× | 1.826× |
| `clean` | Uncapped | 148 | 257 | offset | 85.453–87.106 | 47.477–47.640 | 1.802× | 1.778× | 1.812× |
| `clean` | Uncapped | 148 | 263 | start | 87.033–89.674 | 46.836–48.242 | 1.806× | 1.825× | 1.839× |
| `clean` | Uncapped | 148 | 263 | offset | 86.629–87.299 | 46.848–47.603 | 1.812× | 1.801× | 1.832× |
| `clean` | Uncapped | 160 | 257 | start | 85.941–87.785 | 47.853–48.553 | 1.851× | 1.802× | 1.823× |
| `clean` | Uncapped | 160 | 257 | offset | 84.827–89.057 | 46.834–48.793 | 1.814× | 1.797× | 1.813× |
| `clean` | Uncapped | 160 | 263 | start | 86.481–87.971 | 48.080–48.634 | 1.813× | 1.809× | 1.801× |
| `clean` | Uncapped | 160 | 263 | offset | 86.492–88.252 | 47.776–48.633 | 1.817× | 1.838× | 1.801× |
| `other` | Uncapped | 136 | 257 | start | 85.614–87.025 | 47.134–47.981 | 1.840× | 1.834× | 1.812× |
| `other` | Uncapped | 136 | 257 | offset | 87.834–88.550 | 47.653–48.463 | 1.797× | 1.817× | 1.816× |
| `other` | Uncapped | 136 | 263 | start | 87.361–89.190 | 47.099–47.709 | 1.821× | 1.850× | 1.854× |
| `other` | Uncapped | 136 | 263 | offset | 85.418–88.145 | 47.531–48.189 | 1.849× | 1.814× | 1.840× |
| `other` | Uncapped | 148 | 257 | start | 85.908–87.393 | 46.402–47.867 | 1.810× | 1.838× | 1.797× |
| `other` | Uncapped | 148 | 257 | offset | 87.018–87.585 | 46.773–47.882 | 1.837× | 1.787× | 1.822× |
| `other` | Uncapped | 148 | 263 | start | 86.656–88.845 | 48.148–49.203 | 1.799× | 1.808× | 1.826× |
| `other` | Uncapped | 148 | 263 | offset | 85.790–87.968 | 47.513–48.031 | 1.781× | 1.799× | 1.824× |
| `other` | Uncapped | 160 | 257 | start | 85.281–88.514 | 46.635–47.827 | 1.829× | 1.786× | 1.804× |
| `other` | Uncapped | 160 | 257 | offset | 87.270–88.409 | 48.020–48.928 | 1.821× | 1.805× | 1.793× |
| `other` | Uncapped | 160 | 263 | start | 86.208–88.228 | 46.895–48.937 | 1.836× | 1.781× | 1.803× |
| `other` | Uncapped | 160 | 263 | offset | 86.180–87.275 | 47.562–48.003 | 1.796× | 1.803× | 1.798× |
| `agree` | 12,378 bytes | 136 | 257 | start | 96.251–98.364 | 39.022–40.868 | 2.456× | 2.484× | 2.415× |
| `agree` | 12,378 bytes | 136 | 257 | offset | 95.933–99.705 | 38.968–40.199 | 2.459× | 2.402× | 2.466× |
| `agree` | 12,378 bytes | 136 | 263 | start | 97.204–101.832 | 38.251–40.412 | 2.500× | 2.510× | 2.565× |
| `agree` | 12,378 bytes | 136 | 263 | offset | 99.272–100.136 | 39.390–40.770 | 2.524× | 2.435× | 2.466× |
| `agree` | 12,378 bytes | 148 | 257 | start | 96.522–100.221 | 39.034–39.292 | 2.498× | 2.501× | 2.432× |
| `agree` | 12,378 bytes | 148 | 257 | offset | 97.816–98.445 | 39.247–40.076 | 2.387× | 2.420× | 2.448× |
| `agree` | 12,378 bytes | 148 | 263 | start | 98.625–99.313 | 38.576–39.564 | 2.486× | 2.489× | 2.491× |
| `agree` | 12,378 bytes | 148 | 263 | offset | 97.148–99.948 | 39.092–39.859 | 2.508× | 2.491× | 2.464× |
| `agree` | 12,378 bytes | 160 | 257 | start | 94.254–101.204 | 39.137–40.415 | 2.452× | 2.413× | 2.530× |
| `agree` | 12,378 bytes | 160 | 257 | offset | 95.971–98.224 | 39.371–39.935 | 2.425× | 2.418× | 2.453× |
| `agree` | 12,378 bytes | 160 | 263 | start | 95.069–98.070 | 38.641–40.240 | 2.453× | 2.460× | 2.412× |
| `agree` | 12,378 bytes | 160 | 263 | offset | 97.829–99.514 | 39.723–40.268 | 2.430× | 2.475× | 2.491× |
| `absent` | 12,378 bytes | 136 | 257 | start | 96.948–98.799 | 41.040–42.165 | 2.344× | 2.324× | 2.351× |
| `absent` | 12,378 bytes | 136 | 257 | offset | 97.022–98.374 | 40.828–42.524 | 2.302× | 2.293× | 2.376× |
| `absent` | 12,378 bytes | 136 | 263 | start | 97.266–99.357 | 40.385–42.023 | 2.360× | 2.343× | 2.394× |
| `absent` | 12,378 bytes | 136 | 263 | offset | 98.706–100.681 | 41.850–42.452 | 2.362× | 2.346× | 2.328× |
| `absent` | 12,378 bytes | 148 | 257 | start | 96.681–100.540 | 40.919–41.814 | 2.390× | 2.362× | 2.403× |
| `absent` | 12,378 bytes | 148 | 257 | offset | 97.440–98.764 | 41.357–41.775 | 2.404× | 2.348× | 2.368× |
| `absent` | 12,378 bytes | 148 | 263 | start | 97.803–101.345 | 41.747–41.811 | 2.345× | 2.322× | 2.371× |
| `absent` | 12,378 bytes | 148 | 263 | offset | 97.234–98.774 | 41.310–42.578 | 2.363× | 2.356× | 2.336× |
| `absent` | 12,378 bytes | 160 | 257 | start | 96.554–99.602 | 41.092–41.704 | 2.351× | 2.326× | 2.423× |
| `absent` | 12,378 bytes | 160 | 257 | offset | 95.932–97.873 | 40.741–42.232 | 2.337× | 2.350× | 2.353× |
| `absent` | 12,378 bytes | 160 | 263 | start | 96.914–100.479 | 40.850–41.874 | 2.322× | 2.368× | 2.371× |
| `absent` | 12,378 bytes | 160 | 263 | offset | 95.589–99.353 | 41.213–42.319 | 2.331× | 2.371× | 2.374× |
| `clean` | 12,378 bytes | 136 | 257 | start | 97.028–98.598 | 40.151–40.830 | 2.386× | 2.387× | 2.373× |
| `clean` | 12,378 bytes | 136 | 257 | offset | 94.272–98.844 | 39.827–40.764 | 2.384× | 2.389× | 2.379× |
| `clean` | 12,378 bytes | 136 | 263 | start | 98.386–99.506 | 40.980–41.123 | 2.365× | 2.403× | 2.423× |
| `clean` | 12,378 bytes | 136 | 263 | offset | 98.513–99.188 | 39.726–40.587 | 2.446× | 2.395× | 2.427× |
| `clean` | 12,378 bytes | 148 | 257 | start | 95.867–99.691 | 39.804–41.077 | 2.420× | 2.428× | 2.373× |
| `clean` | 12,378 bytes | 148 | 257 | offset | 98.457–100.894 | 40.373–41.444 | 2.442× | 2.417× | 2.401× |
| `clean` | 12,378 bytes | 148 | 263 | start | 97.406–99.951 | 40.403–41.035 | 2.423× | 2.378× | 2.431× |
| `clean` | 12,378 bytes | 148 | 263 | offset | 96.227–100.064 | 40.591–41.848 | 2.394× | 2.352× | 2.471× |
| `clean` | 12,378 bytes | 160 | 257 | start | 95.042–98.480 | 38.854–41.226 | 2.419× | 2.321× | 2.464× |
| `clean` | 12,378 bytes | 160 | 257 | offset | 94.902–100.189 | 40.946–41.636 | 2.436× | 2.297× | 2.395× |
| `clean` | 12,378 bytes | 160 | 263 | start | 97.670–98.078 | 39.801–40.783 | 2.401× | 2.430× | 2.426× |
| `clean` | 12,378 bytes | 160 | 263 | offset | 96.524–97.563 | 40.133–40.821 | 2.371× | 2.380× | 2.397× |
| `other` | 12,378 bytes | 136 | 257 | start | 98.389–99.312 | 40.536–41.093 | 2.375× | 2.410× | 2.462× |
| `other` | 12,378 bytes | 136 | 257 | offset | 98.230–98.634 | 40.447–41.032 | 2.402× | 2.392× | 2.426× |
| `other` | 12,378 bytes | 136 | 263 | start | 99.479–100.610 | 39.856–40.709 | 2.453× | 2.420× | 2.429× |
| `other` | 12,378 bytes | 136 | 263 | offset | 96.758–99.811 | 40.388–41.089 | 2.445× | 2.404× | 2.465× |
| `other` | 12,378 bytes | 148 | 257 | start | 97.568–100.468 | 40.360–42.549 | 2.406× | 2.356× | 2.383× |
| `other` | 12,378 bytes | 148 | 257 | offset | 96.608–100.907 | 40.180–41.152 | 2.407× | 2.338× | 2.448× |
| `other` | 12,378 bytes | 148 | 263 | start | 96.835–98.801 | 40.257–40.771 | 2.412× | 2.416× | 2.435× |
| `other` | 12,378 bytes | 148 | 263 | offset | 98.370–99.273 | 40.061–41.653 | 2.399× | 2.324× | 2.424× |
| `other` | 12,378 bytes | 160 | 257 | start | 97.723–98.892 | 40.594–41.763 | 2.351× | 2.342× | 2.386× |
| `other` | 12,378 bytes | 160 | 257 | offset | 97.147–98.226 | 40.663–41.467 | 2.359× | 2.341× | 2.385× |
| `other` | 12,378 bytes | 160 | 263 | start | 97.542–99.547 | 40.576–41.038 | 2.425× | 2.342× | 2.406× |
| `other` | 12,378 bytes | 160 | 263 | offset | 98.285–99.275 | 40.312–41.084 | 2.363× | 2.405× | 2.421× |
| `agree` | 18,558 bytes | 136 | 257 | start | 91.273–93.164 | 39.461–40.187 | 2.309× | 2.312× | 2.276× |
| `agree` | 18,558 bytes | 136 | 257 | offset | 91.057–92.583 | 39.817–40.819 | 2.257× | 2.307× | 2.304× |
| `agree` | 18,558 bytes | 136 | 263 | start | 92.436–93.813 | 38.729–40.848 | 2.323× | 2.330× | 2.304× |
| `agree` | 18,558 bytes | 136 | 263 | offset | 92.770–93.062 | 39.568–40.397 | 2.314× | 2.273× | 2.336× |
| `agree` | 18,558 bytes | 148 | 257 | start | 91.583–92.769 | 39.151–40.198 | 2.280× | 2.283× | 2.312× |
| `agree` | 18,558 bytes | 148 | 257 | offset | 91.338–94.530 | 39.157–40.347 | 2.354× | 2.317× | 2.330× |
| `agree` | 18,558 bytes | 148 | 263 | start | 91.715–92.688 | 39.240–40.094 | 2.305× | 2.289× | 2.310× |
| `agree` | 18,558 bytes | 148 | 263 | offset | 90.668–92.418 | 39.492–40.072 | 2.335× | 2.297× | 2.322× |
| `agree` | 18,558 bytes | 160 | 257 | start | 92.398–94.615 | 39.572–40.083 | 2.350× | 2.269× | 2.324× |
| `agree` | 18,558 bytes | 160 | 257 | offset | 91.935–93.367 | 39.761–40.554 | 2.338× | 2.293× | 2.299× |
| `agree` | 18,558 bytes | 160 | 263 | start | 90.798–92.173 | 39.169–40.187 | 2.314× | 2.343× | 2.312× |
| `agree` | 18,558 bytes | 160 | 263 | offset | 92.246–95.603 | 38.862–41.161 | 2.291× | 2.297× | 2.329× |
| `absent` | 18,558 bytes | 136 | 257 | start | 90.476–94.252 | 41.068–41.702 | 2.213× | 2.220× | 2.217× |
| `absent` | 18,558 bytes | 136 | 257 | offset | 92.666–93.999 | 41.050–42.690 | 2.232× | 2.202× | 2.190× |
| `absent` | 18,558 bytes | 136 | 263 | start | 93.289–93.923 | 41.224–41.593 | 2.225× | 2.200× | 2.230× |
| `absent` | 18,558 bytes | 136 | 263 | offset | 92.633–94.704 | 41.296–42.702 | 2.237× | 2.212× | 2.204× |
| `absent` | 18,558 bytes | 148 | 257 | start | 93.216–94.612 | 41.422–42.724 | 2.229× | 2.210× | 2.221× |
| `absent` | 18,558 bytes | 148 | 257 | offset | 92.229–93.923 | 42.050–42.968 | 2.199× | 2.152× | 2.176× |
| `absent` | 18,558 bytes | 148 | 263 | start | 91.317–95.807 | 40.954–42.221 | 2.242× | 2.226× | 2.215× |
| `absent` | 18,558 bytes | 148 | 263 | offset | 93.020–94.585 | 41.303–42.295 | 2.214× | 2.202× | 2.222× |
| `absent` | 18,558 bytes | 160 | 257 | start | 90.497–93.649 | 40.798–41.823 | 2.222× | 2.133× | 2.247× |
| `absent` | 18,558 bytes | 160 | 257 | offset | 89.402–93.748 | 41.293–42.037 | 2.193× | 2.156× | 2.181× |
| `absent` | 18,558 bytes | 160 | 263 | start | 91.761–94.605 | 41.490–42.068 | 2.215× | 2.247× | 2.194× |
| `absent` | 18,558 bytes | 160 | 263 | offset | 93.151–94.299 | 41.392–41.996 | 2.182× | 2.213× | 2.209× |
| `clean` | 18,558 bytes | 136 | 257 | start | 90.954–93.449 | 40.250–41.637 | 2.294× | 2.242× | 2.263× |
| `clean` | 18,558 bytes | 136 | 257 | offset | 90.409–92.286 | 39.958–41.147 | 2.249× | 2.228× | 2.212× |
| `clean` | 18,558 bytes | 136 | 263 | start | 92.360–93.665 | 40.782–41.154 | 2.257× | 2.250× | 2.293× |
| `clean` | 18,558 bytes | 136 | 263 | offset | 91.531–92.259 | 40.560–41.075 | 2.221× | 2.266× | 2.242× |
| `clean` | 18,558 bytes | 148 | 257 | start | 90.880–93.407 | 40.329–40.835 | 2.205× | 2.265× | 2.306× |
| `clean` | 18,558 bytes | 148 | 257 | offset | 91.260–93.161 | 40.691–41.364 | 2.259× | 2.231× | 2.245× |
| `clean` | 18,558 bytes | 148 | 263 | start | 90.840–93.046 | 39.729–41.545 | 2.248× | 2.295× | 2.194× |
| `clean` | 18,558 bytes | 148 | 263 | offset | 91.699–92.954 | 40.101–41.355 | 2.248× | 2.235× | 2.287× |
| `clean` | 18,558 bytes | 160 | 257 | start | 90.894–93.705 | 41.339–41.908 | 2.267× | 2.189× | 2.250× |
| `clean` | 18,558 bytes | 160 | 257 | offset | 90.869–93.576 | 40.724–41.541 | 2.256× | 2.223× | 2.290× |
| `clean` | 18,558 bytes | 160 | 263 | start | 92.725–95.321 | 40.762–40.954 | 2.237× | 2.270× | 2.315× |
| `clean` | 18,558 bytes | 160 | 263 | offset | 91.479–94.595 | 40.706–41.970 | 2.229× | 2.242× | 2.224× |
| `other` | 18,558 bytes | 136 | 257 | start | 92.221–95.546 | 40.311–40.977 | 2.261× | 2.258× | 2.284× |
| `other` | 18,558 bytes | 136 | 257 | offset | 92.234–92.607 | 40.644–42.054 | 2.204× | 2.235× | 2.268× |
| `other` | 18,558 bytes | 136 | 263 | start | 93.244–94.484 | 40.706–41.503 | 2.274× | 2.297× | 2.217× |
| `other` | 18,558 bytes | 136 | 263 | offset | 93.434–95.400 | 40.047–41.233 | 2.284× | 2.302× | 2.274× |
| `other` | 18,558 bytes | 148 | 257 | start | 92.026–94.502 | 40.713–41.883 | 2.231× | 2.224× | 2.215× |
| `other` | 18,558 bytes | 148 | 257 | offset | 92.496–93.860 | 40.987–41.804 | 2.261× | 2.222× | 2.210× |
| `other` | 18,558 bytes | 148 | 263 | start | 91.730–93.823 | 40.801–40.924 | 2.258× | 2.244× | 2.285× |
| `other` | 18,558 bytes | 148 | 263 | offset | 92.547–94.424 | 40.829–41.681 | 2.276× | 2.217× | 2.234× |
| `other` | 18,558 bytes | 160 | 257 | start | 90.253–95.746 | 40.587–41.281 | 2.222× | 2.199× | 2.214× |
| `other` | 18,558 bytes | 160 | 257 | offset | 90.820–96.550 | 41.125–42.047 | 2.249× | 2.225× | 2.243× |
| `other` | 18,558 bytes | 160 | 263 | start | 90.700–92.937 | 40.404–40.994 | 2.214× | 2.206× | 2.248× |
| `other` | 18,558 bytes | 160 | 263 | offset | 91.954–95.158 | 41.075–41.754 | 2.282× | 2.199× | 2.248× |

All 432 target cells reached **1.741–2.565×** pooled throughput. The lowest pooled control was 0.962×. The lowest individual control median was 0.854×. Of 16,905 individual control medians, 738 fell below 0.95×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #203 | Workload at the minimum |
| --- | ---: | ---: | --- |
| Uncapped | 951 | 0.969× | `masked257-all-leading-periods-start`, 63 bits |
| 12,378 bytes | 732 | 0.964× | `scan148257-all-leading-periods-offset`, 61 bits |
| 18,558 bytes | 732 | 0.962× | `twelve263-all-leading-periods-offset`, 63 bits |

## Selection and proof

Each four-row window contributes −1 for an exclusive rival match, +1 for an exclusive earlier match, and zero when both nominees match or neither does. A margin of −1 with one exclusive window identifies a sole rival vote and two neutral windows. The selector now compares those nominees against the existing four-mismatch budget. The earlier period replaces the rival only when it alone fits the complete overlap. The existing eight-row continuation remains in use when all three windows vote exclusively and the margin is −1.

The overlap filter nominates a period for the full proof. Both-fit controls omit four equality edges per stride from the two-stride row graph. Assigning distinct valid rows to its path components gives exactly four differences per candidate. An additional valid changed row creates the neither-fit case. Both retain the previous rival nomination. Corrupting the same row in both aligned seed copies preserves the vote and overlap counts while invalidating the proof. A changed suffix result at an existing mismatch is independently rejected.

## Retained replay with two changed seed rows

The four-row overlap budget compares a record with itself at the proposed stride. Across records, replay compares each row with a seed from an earlier record. In the shared-miss/shared-miss family, two lower-row changes can each differ in both copies relative to the stored seed. Two suffix changes add one comparison each. An independent comparison of same-template record pairs found six retained-replay differences in this family, five in both mixed families, and four in the shared-match/shared-match family.

Only aligned long-period replay uses the six-row limit. It compares every span with the verified seed and checks every differing row arithmetically. The overlap filter and initial proof continue to allow four differences. The local array uses one additional row pointer. The staging array stays at 24,720 bytes. The negative control corrupts the sixth difference and confirms that replay rejects the record. The selector-only pilot exposed the five-row limit and was excluded from the final timing pool.

## Verification and limits

The full uncapped affine/UBSan suite and the four-cap focused checks passed. The target grid verified 10,800 stream decisions across all three seeds, all four vote configurations, and caps of 0, 37, 12,378, and 18,558 bytes. Instrumentation checked one proof attempt per refill, both retained slots, the 24,720-byte staging array, rejected hints, shorter cycles, and partial headers, bodies, and pipes. Overlapping unread bytes were exercised in the uncapped and 18,558-byte streams. The 7,245 prior timing-control combinations matched PR #203 results and all probe counters. None reached the new path. All 53 unit tests passed.

To reproduce the broad uncapped suite, run:

```sh
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py \
    --read-ahead --sanitize --checks-only
```

These timings describe the tested synthetic 512-row records, schedules, and read boundaries.

## Next checkpoint

Test a one-to-one split at four rows with a neutral third window. Preserve the earlier witnesses and the four true overlap differences, then independently verify and measure the two baseline fixture families.
