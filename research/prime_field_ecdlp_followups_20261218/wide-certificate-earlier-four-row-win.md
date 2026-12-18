# Exact retention when the earlier nominee wins the four-row scan

The witness at row 186 nominates the rival. The witness at row 217 nominates the true period. The windows between the witnesses and the four-row scan tie. Each of the three scan windows can match only the earlier period, only the later period, both periods, or neither. Exactly 22 ordered configurations give the earlier period a positive margin. The later period has four exact overlap differences and the earlier rival has more than four.

## Baseline and acceptance criteria

Independently verify all 12,672 records and capture PR #206 timings before changing selection. The 792 cells cover the 22 vote patterns, both orders of periods 257 and 263, both changed-row patterns, three field widths, and caps of 0, 12,378, and 18,558 bytes. Require 1.25× pooled throughput in each target and 0.95× per prior control. Verify the full proof, both overlap ties, both retained slots, one proof attempt per refill, and 24,720 staging bytes.

## Baseline observations

All 12,672 records matched their declared positive margin, reversed witnesses, and exact overlap bounds. Every stream passed affine replay. Comparing distinct records of one template found four, five, and six retained replay differences for zero, one, and two shared misses respectively.

All 3,168 direct PR #206 probes preserved the earlier rival. The independent UBSan build matched affine replay on 11,880 decisions across all three caps.

Build the PR #206 verifier at `7bc8529` separately using the final reader from `compile_checks` with reciprocal division and membership, exceptional reciprocal checks, tangent caching, segment policy, streaming, and read-ahead. Use seeds 133–135 and this branch's fixtures. Cell medians pool the three seed medians from 15 groups of eight decisions with rotating reader order. Timing used CPU 2, GCC 14.2.0, and Python 3.12.14 on an Intel Xeon Platinum 8573C.

The 792 cell medians ranged from 43.411 to 67.048 µs per 16-record stream.

| Windows at 136, 148, 160 | Read cap | First period | Changed-row pattern | 61 bits, µs | 62 bits, µs | 63 bits, µs |
| --- | --- | ---: | --- | ---: | ---: | ---: |
| early, early, early | Uncapped | 257 | start | 47.235 | 53.490 | 49.789 |
| early, early, early | Uncapped | 257 | offset | 44.471 | 45.546 | 45.127 |
| early, early, early | Uncapped | 263 | start | 49.376 | 50.437 | 45.398 |
| early, early, early | Uncapped | 263 | offset | 49.398 | 50.887 | 56.317 |
| early, early, early | 12,378 bytes | 257 | start | 52.582 | 59.539 | 51.453 |
| early, early, early | 12,378 bytes | 257 | offset | 50.097 | 49.056 | 52.367 |
| early, early, early | 12,378 bytes | 263 | start | 54.159 | 55.321 | 54.678 |
| early, early, early | 12,378 bytes | 263 | offset | 50.121 | 55.677 | 64.533 |
| early, early, early | 18,558 bytes | 257 | start | 54.607 | 53.585 | 51.377 |
| early, early, early | 18,558 bytes | 257 | offset | 47.489 | 46.390 | 47.868 |
| early, early, early | 18,558 bytes | 263 | start | 48.394 | 50.731 | 51.270 |
| early, early, early | 18,558 bytes | 263 | offset | 48.935 | 54.740 | 54.304 |
| early, early, late | Uncapped | 257 | start | 51.841 | 45.159 | 52.689 |
| early, early, late | Uncapped | 257 | offset | 48.054 | 48.877 | 43.833 |
| early, early, late | Uncapped | 263 | start | 46.065 | 55.525 | 53.442 |
| early, early, late | Uncapped | 263 | offset | 47.811 | 44.604 | 52.608 |
| early, early, late | 12,378 bytes | 257 | start | 58.336 | 49.660 | 54.875 |
| early, early, late | 12,378 bytes | 257 | offset | 49.727 | 51.016 | 50.572 |
| early, early, late | 12,378 bytes | 263 | start | 53.752 | 54.988 | 57.446 |
| early, early, late | 12,378 bytes | 263 | offset | 51.968 | 50.605 | 61.903 |
| early, early, late | 18,558 bytes | 257 | start | 55.757 | 52.255 | 52.975 |
| early, early, late | 18,558 bytes | 257 | offset | 53.645 | 48.439 | 47.694 |
| early, early, late | 18,558 bytes | 263 | start | 51.383 | 52.721 | 53.483 |
| early, early, late | 18,558 bytes | 263 | offset | 48.516 | 46.960 | 53.030 |
| early, early, match | Uncapped | 257 | start | 44.440 | 49.239 | 45.749 |
| early, early, match | Uncapped | 257 | offset | 44.936 | 48.787 | 49.964 |
| early, early, match | Uncapped | 263 | start | 55.550 | 56.556 | 53.533 |
| early, early, match | Uncapped | 263 | offset | 46.182 | 46.485 | 49.171 |
| early, early, match | 12,378 bytes | 257 | start | 48.653 | 59.394 | 50.088 |
| early, early, match | 12,378 bytes | 257 | offset | 49.917 | 59.034 | 58.983 |
| early, early, match | 12,378 bytes | 263 | start | 55.045 | 54.569 | 57.958 |
| early, early, match | 12,378 bytes | 263 | offset | 49.669 | 49.586 | 56.377 |
| early, early, match | 18,558 bytes | 257 | start | 47.471 | 50.474 | 48.639 |
| early, early, match | 18,558 bytes | 257 | offset | 47.221 | 51.831 | 53.597 |
| early, early, match | 18,558 bytes | 263 | start | 47.554 | 57.711 | 56.296 |
| early, early, match | 18,558 bytes | 263 | offset | 47.619 | 48.220 | 48.947 |
| early, early, miss | Uncapped | 257 | start | 45.498 | 48.964 | 47.638 |
| early, early, miss | Uncapped | 257 | offset | 46.936 | 49.230 | 52.666 |
| early, early, miss | Uncapped | 263 | start | 46.620 | 48.273 | 45.369 |
| early, early, miss | Uncapped | 263 | offset | 45.582 | 46.976 | 45.541 |
| early, early, miss | 12,378 bytes | 257 | start | 49.944 | 54.207 | 51.989 |
| early, early, miss | 12,378 bytes | 257 | offset | 58.766 | 51.407 | 54.946 |
| early, early, miss | 12,378 bytes | 263 | start | 49.425 | 49.218 | 52.986 |
| early, early, miss | 12,378 bytes | 263 | offset | 50.594 | 51.966 | 49.699 |
| early, early, miss | 18,558 bytes | 257 | start | 46.211 | 54.059 | 47.796 |
| early, early, miss | 18,558 bytes | 257 | offset | 53.114 | 52.079 | 56.004 |
| early, early, miss | 18,558 bytes | 263 | start | 47.085 | 45.733 | 52.528 |
| early, early, miss | 18,558 bytes | 263 | offset | 47.804 | 48.225 | 46.778 |
| early, late, early | Uncapped | 257 | start | 51.626 | 45.508 | 53.042 |
| early, late, early | Uncapped | 257 | offset | 45.587 | 45.833 | 50.984 |
| early, late, early | Uncapped | 263 | start | 50.111 | 52.288 | 51.948 |
| early, late, early | Uncapped | 263 | offset | 51.077 | 49.726 | 48.767 |
| early, late, early | 12,378 bytes | 257 | start | 55.177 | 55.123 | 52.278 |
| early, late, early | 12,378 bytes | 257 | offset | 49.892 | 48.974 | 56.106 |
| early, late, early | 12,378 bytes | 263 | start | 49.007 | 53.106 | 49.570 |
| early, late, early | 12,378 bytes | 263 | offset | 50.076 | 53.739 | 50.849 |
| early, late, early | 18,558 bytes | 257 | start | 55.650 | 49.026 | 58.113 |
| early, late, early | 18,558 bytes | 257 | offset | 48.802 | 46.968 | 50.998 |
| early, late, early | 18,558 bytes | 263 | start | 48.336 | 50.248 | 52.903 |
| early, late, early | 18,558 bytes | 263 | offset | 55.290 | 55.324 | 51.048 |
| early, match, early | Uncapped | 257 | start | 46.072 | 48.849 | 48.874 |
| early, match, early | Uncapped | 257 | offset | 45.061 | 54.481 | 53.822 |
| early, match, early | Uncapped | 263 | start | 48.737 | 45.318 | 47.774 |
| early, match, early | Uncapped | 263 | offset | 44.784 | 47.588 | 47.540 |
| early, match, early | 12,378 bytes | 257 | start | 49.293 | 53.784 | 56.739 |
| early, match, early | 12,378 bytes | 257 | offset | 55.017 | 59.539 | 50.059 |
| early, match, early | 12,378 bytes | 263 | start | 57.288 | 54.908 | 53.441 |
| early, match, early | 12,378 bytes | 263 | offset | 48.522 | 51.159 | 55.617 |
| early, match, early | 18,558 bytes | 257 | start | 49.297 | 53.136 | 49.036 |
| early, match, early | 18,558 bytes | 257 | offset | 47.447 | 58.491 | 45.993 |
| early, match, early | 18,558 bytes | 263 | start | 56.092 | 50.331 | 48.333 |
| early, match, early | 18,558 bytes | 263 | offset | 47.189 | 52.318 | 50.200 |
| early, match, match | Uncapped | 257 | start | 45.315 | 58.340 | 46.572 |
| early, match, match | Uncapped | 257 | offset | 50.541 | 44.740 | 49.230 |
| early, match, match | Uncapped | 263 | start | 47.185 | 51.518 | 48.549 |
| early, match, match | Uncapped | 263 | offset | 45.852 | 53.945 | 44.194 |
| early, match, match | 12,378 bytes | 257 | start | 53.506 | 55.461 | 54.588 |
| early, match, match | 12,378 bytes | 257 | offset | 58.060 | 49.961 | 49.752 |
| early, match, match | 12,378 bytes | 263 | start | 49.377 | 55.049 | 55.548 |
| early, match, match | 12,378 bytes | 263 | offset | 52.728 | 57.262 | 52.719 |
| early, match, match | 18,558 bytes | 257 | start | 46.808 | 56.984 | 51.242 |
| early, match, match | 18,558 bytes | 257 | offset | 50.018 | 45.235 | 48.227 |
| early, match, match | 18,558 bytes | 263 | start | 53.093 | 49.876 | 49.905 |
| early, match, match | 18,558 bytes | 263 | offset | 49.258 | 51.800 | 49.529 |
| early, match, miss | Uncapped | 257 | start | 46.552 | 45.073 | 50.420 |
| early, match, miss | Uncapped | 257 | offset | 44.758 | 45.628 | 49.917 |
| early, match, miss | Uncapped | 263 | start | 45.474 | 50.262 | 50.611 |
| early, match, miss | Uncapped | 263 | offset | 46.086 | 46.734 | 51.057 |
| early, match, miss | 12,378 bytes | 257 | start | 52.546 | 48.900 | 54.763 |
| early, match, miss | 12,378 bytes | 257 | offset | 49.901 | 49.430 | 51.056 |
| early, match, miss | 12,378 bytes | 263 | start | 53.738 | 51.666 | 50.916 |
| early, match, miss | 12,378 bytes | 263 | offset | 52.729 | 54.266 | 55.756 |
| early, match, miss | 18,558 bytes | 257 | start | 51.475 | 48.438 | 48.616 |
| early, match, miss | 18,558 bytes | 257 | offset | 47.302 | 48.849 | 47.668 |
| early, match, miss | 18,558 bytes | 263 | start | 51.382 | 57.039 | 49.870 |
| early, match, miss | 18,558 bytes | 263 | offset | 50.477 | 48.054 | 51.331 |
| early, miss, early | Uncapped | 257 | start | 45.164 | 45.123 | 45.766 |
| early, miss, early | Uncapped | 257 | offset | 47.327 | 53.733 | 47.382 |
| early, miss, early | Uncapped | 263 | start | 44.359 | 51.179 | 45.556 |
| early, miss, early | Uncapped | 263 | offset | 50.041 | 47.492 | 49.867 |
| early, miss, early | 12,378 bytes | 257 | start | 49.701 | 53.871 | 51.135 |
| early, miss, early | 12,378 bytes | 257 | offset | 51.535 | 53.940 | 50.292 |
| early, miss, early | 12,378 bytes | 263 | start | 53.330 | 53.002 | 53.215 |
| early, miss, early | 12,378 bytes | 263 | offset | 48.964 | 49.310 | 54.353 |
| early, miss, early | 18,558 bytes | 257 | start | 47.870 | 47.271 | 49.044 |
| early, miss, early | 18,558 bytes | 257 | offset | 48.565 | 54.476 | 47.185 |
| early, miss, early | 18,558 bytes | 263 | start | 49.458 | 46.841 | 51.512 |
| early, miss, early | 18,558 bytes | 263 | offset | 48.325 | 49.903 | 47.371 |
| early, miss, match | Uncapped | 257 | start | 53.523 | 54.317 | 45.693 |
| early, miss, match | Uncapped | 257 | offset | 44.463 | 46.034 | 57.273 |
| early, miss, match | Uncapped | 263 | start | 52.248 | 46.439 | 47.890 |
| early, miss, match | Uncapped | 263 | offset | 48.133 | 50.667 | 52.713 |
| early, miss, match | 12,378 bytes | 257 | start | 49.979 | 56.842 | 53.502 |
| early, miss, match | 12,378 bytes | 257 | offset | 49.578 | 51.594 | 57.751 |
| early, miss, match | 12,378 bytes | 263 | start | 57.076 | 51.518 | 54.047 |
| early, miss, match | 12,378 bytes | 263 | offset | 53.529 | 49.850 | 50.797 |
| early, miss, match | 18,558 bytes | 257 | start | 51.020 | 50.308 | 48.411 |
| early, miss, match | 18,558 bytes | 257 | offset | 49.494 | 47.532 | 54.142 |
| early, miss, match | 18,558 bytes | 263 | start | 53.321 | 47.823 | 48.422 |
| early, miss, match | 18,558 bytes | 263 | offset | 47.492 | 51.311 | 50.300 |
| early, miss, miss | Uncapped | 257 | start | 48.964 | 53.908 | 50.064 |
| early, miss, miss | Uncapped | 257 | offset | 58.510 | 45.196 | 52.079 |
| early, miss, miss | Uncapped | 263 | start | 46.889 | 48.116 | 46.195 |
| early, miss, miss | Uncapped | 263 | offset | 47.969 | 51.714 | 46.991 |
| early, miss, miss | 12,378 bytes | 257 | start | 52.227 | 57.398 | 53.587 |
| early, miss, miss | 12,378 bytes | 257 | offset | 54.758 | 52.432 | 53.862 |
| early, miss, miss | 12,378 bytes | 263 | start | 51.126 | 49.664 | 56.562 |
| early, miss, miss | 12,378 bytes | 263 | offset | 58.373 | 59.316 | 62.986 |
| early, miss, miss | 18,558 bytes | 257 | start | 51.506 | 47.054 | 48.298 |
| early, miss, miss | 18,558 bytes | 257 | offset | 52.654 | 48.598 | 46.846 |
| early, miss, miss | 18,558 bytes | 263 | start | 47.327 | 47.569 | 51.363 |
| early, miss, miss | 18,558 bytes | 263 | offset | 51.276 | 52.167 | 52.706 |
| late, early, early | Uncapped | 257 | start | 57.765 | 48.248 | 45.525 |
| late, early, early | Uncapped | 257 | offset | 48.977 | 44.845 | 44.940 |
| late, early, early | Uncapped | 263 | start | 44.383 | 51.298 | 49.249 |
| late, early, early | Uncapped | 263 | offset | 49.433 | 55.142 | 47.095 |
| late, early, early | 12,378 bytes | 257 | start | 60.876 | 48.482 | 49.633 |
| late, early, early | 12,378 bytes | 257 | offset | 53.757 | 53.349 | 54.301 |
| late, early, early | 12,378 bytes | 263 | start | 49.695 | 58.112 | 53.854 |
| late, early, early | 12,378 bytes | 263 | offset | 56.125 | 59.555 | 49.622 |
| late, early, early | 18,558 bytes | 257 | start | 53.805 | 48.706 | 48.217 |
| late, early, early | 18,558 bytes | 257 | offset | 51.962 | 47.442 | 45.205 |
| late, early, early | 18,558 bytes | 263 | start | 48.640 | 49.229 | 50.864 |
| late, early, early | 18,558 bytes | 263 | offset | 50.338 | 52.472 | 48.598 |
| match, early, early | Uncapped | 257 | start | 56.709 | 45.227 | 51.166 |
| match, early, early | Uncapped | 257 | offset | 45.079 | 50.800 | 47.152 |
| match, early, early | Uncapped | 263 | start | 47.222 | 48.418 | 44.736 |
| match, early, early | Uncapped | 263 | offset | 56.312 | 45.519 | 48.933 |
| match, early, early | 12,378 bytes | 257 | start | 50.153 | 50.169 | 51.673 |
| match, early, early | 12,378 bytes | 257 | offset | 49.787 | 51.796 | 50.878 |
| match, early, early | 12,378 bytes | 263 | start | 54.459 | 61.114 | 50.011 |
| match, early, early | 12,378 bytes | 263 | offset | 57.450 | 54.906 | 57.847 |
| match, early, early | 18,558 bytes | 257 | start | 54.474 | 46.610 | 45.282 |
| match, early, early | 18,558 bytes | 257 | offset | 45.331 | 49.046 | 51.304 |
| match, early, early | 18,558 bytes | 263 | start | 47.198 | 49.013 | 47.692 |
| match, early, early | 18,558 bytes | 263 | offset | 49.354 | 48.803 | 56.079 |
| match, early, match | Uncapped | 257 | start | 50.104 | 45.031 | 52.356 |
| match, early, match | Uncapped | 257 | offset | 47.738 | 57.981 | 49.122 |
| match, early, match | Uncapped | 263 | start | 56.962 | 47.218 | 46.716 |
| match, early, match | Uncapped | 263 | offset | 47.419 | 45.735 | 45.637 |
| match, early, match | 12,378 bytes | 257 | start | 52.379 | 49.377 | 56.760 |
| match, early, match | 12,378 bytes | 257 | offset | 52.347 | 50.870 | 60.176 |
| match, early, match | 12,378 bytes | 263 | start | 55.586 | 52.893 | 51.056 |
| match, early, match | 12,378 bytes | 263 | offset | 50.730 | 49.260 | 50.465 |
| match, early, match | 18,558 bytes | 257 | start | 46.925 | 47.158 | 48.712 |
| match, early, match | 18,558 bytes | 257 | offset | 49.115 | 52.416 | 51.813 |
| match, early, match | 18,558 bytes | 263 | start | 51.572 | 51.147 | 47.873 |
| match, early, match | 18,558 bytes | 263 | offset | 46.477 | 48.853 | 48.233 |
| match, early, miss | Uncapped | 257 | start | 44.542 | 55.002 | 51.060 |
| match, early, miss | Uncapped | 257 | offset | 44.959 | 49.640 | 46.857 |
| match, early, miss | Uncapped | 263 | start | 48.992 | 44.606 | 48.828 |
| match, early, miss | Uncapped | 263 | offset | 49.389 | 48.992 | 58.333 |
| match, early, miss | 12,378 bytes | 257 | start | 49.326 | 51.156 | 52.024 |
| match, early, miss | 12,378 bytes | 257 | offset | 55.391 | 55.273 | 52.429 |
| match, early, miss | 12,378 bytes | 263 | start | 53.760 | 50.866 | 51.659 |
| match, early, miss | 12,378 bytes | 263 | offset | 56.724 | 51.899 | 59.629 |
| match, early, miss | 18,558 bytes | 257 | start | 48.338 | 56.822 | 48.242 |
| match, early, miss | 18,558 bytes | 257 | offset | 54.292 | 51.274 | 49.536 |
| match, early, miss | 18,558 bytes | 263 | start | 48.247 | 47.017 | 54.285 |
| match, early, miss | 18,558 bytes | 263 | offset | 47.955 | 52.143 | 56.710 |
| match, match, early | Uncapped | 257 | start | 67.048 | 45.374 | 52.391 |
| match, match, early | Uncapped | 257 | offset | 45.913 | 44.580 | 45.913 |
| match, match, early | Uncapped | 263 | start | 50.798 | 48.126 | 51.915 |
| match, match, early | Uncapped | 263 | offset | 62.136 | 48.215 | 49.961 |
| match, match, early | 12,378 bytes | 257 | start | 59.515 | 49.657 | 52.057 |
| match, match, early | 12,378 bytes | 257 | offset | 54.326 | 49.345 | 51.448 |
| match, match, early | 12,378 bytes | 263 | start | 49.519 | 54.833 | 54.038 |
| match, match, early | 12,378 bytes | 263 | offset | 61.038 | 49.100 | 50.337 |
| match, match, early | 18,558 bytes | 257 | start | 52.994 | 49.645 | 53.412 |
| match, match, early | 18,558 bytes | 257 | offset | 48.941 | 46.629 | 49.511 |
| match, match, early | 18,558 bytes | 263 | start | 53.347 | 53.871 | 55.679 |
| match, match, early | 18,558 bytes | 263 | offset | 61.375 | 48.732 | 52.293 |
| match, miss, early | Uncapped | 257 | start | 47.996 | 50.470 | 45.635 |
| match, miss, early | Uncapped | 257 | offset | 45.696 | 44.591 | 51.586 |
| match, miss, early | Uncapped | 263 | start | 54.956 | 49.089 | 45.898 |
| match, miss, early | Uncapped | 263 | offset | 47.363 | 49.647 | 45.848 |
| match, miss, early | 12,378 bytes | 257 | start | 56.215 | 49.682 | 50.279 |
| match, miss, early | 12,378 bytes | 257 | offset | 54.024 | 49.440 | 59.135 |
| match, miss, early | 12,378 bytes | 263 | start | 51.852 | 48.158 | 53.915 |
| match, miss, early | 12,378 bytes | 263 | offset | 49.861 | 51.188 | 50.764 |
| match, miss, early | 18,558 bytes | 257 | start | 49.246 | 46.819 | 47.547 |
| match, miss, early | 18,558 bytes | 257 | offset | 49.982 | 47.650 | 53.759 |
| match, miss, early | 18,558 bytes | 263 | start | 47.571 | 53.058 | 47.921 |
| match, miss, early | 18,558 bytes | 263 | offset | 51.503 | 49.509 | 46.480 |
| miss, early, early | Uncapped | 257 | start | 49.533 | 48.621 | 57.194 |
| miss, early, early | Uncapped | 257 | offset | 45.607 | 48.350 | 49.760 |
| miss, early, early | Uncapped | 263 | start | 46.548 | 48.394 | 45.565 |
| miss, early, early | Uncapped | 263 | offset | 50.123 | 51.547 | 59.910 |
| miss, early, early | 12,378 bytes | 257 | start | 55.900 | 50.239 | 51.754 |
| miss, early, early | 12,378 bytes | 257 | offset | 50.400 | 52.679 | 48.909 |
| miss, early, early | 12,378 bytes | 263 | start | 50.756 | 56.102 | 51.807 |
| miss, early, early | 12,378 bytes | 263 | offset | 57.187 | 49.286 | 60.029 |
| miss, early, early | 18,558 bytes | 257 | start | 52.282 | 47.593 | 55.233 |
| miss, early, early | 18,558 bytes | 257 | offset | 47.224 | 52.681 | 48.627 |
| miss, early, early | 18,558 bytes | 263 | start | 51.473 | 53.699 | 48.319 |
| miss, early, early | 18,558 bytes | 263 | offset | 47.575 | 48.745 | 57.985 |
| miss, early, match | Uncapped | 257 | start | 45.450 | 45.957 | 45.677 |
| miss, early, match | Uncapped | 257 | offset | 45.619 | 47.639 | 44.309 |
| miss, early, match | Uncapped | 263 | start | 48.262 | 50.878 | 50.527 |
| miss, early, match | Uncapped | 263 | offset | 51.611 | 43.766 | 57.834 |
| miss, early, match | 12,378 bytes | 257 | start | 51.062 | 49.999 | 54.484 |
| miss, early, match | 12,378 bytes | 257 | offset | 53.862 | 53.199 | 53.747 |
| miss, early, match | 12,378 bytes | 263 | start | 55.017 | 54.485 | 56.086 |
| miss, early, match | 12,378 bytes | 263 | offset | 59.148 | 49.118 | 52.332 |
| miss, early, match | 18,558 bytes | 257 | start | 47.174 | 47.880 | 51.896 |
| miss, early, match | 18,558 bytes | 257 | offset | 46.950 | 48.285 | 47.594 |
| miss, early, match | 18,558 bytes | 263 | start | 47.622 | 50.718 | 56.750 |
| miss, early, match | 18,558 bytes | 263 | offset | 48.719 | 46.500 | 47.373 |
| miss, early, miss | Uncapped | 257 | start | 46.465 | 47.400 | 45.245 |
| miss, early, miss | Uncapped | 257 | offset | 46.093 | 46.586 | 51.464 |
| miss, early, miss | Uncapped | 263 | start | 45.579 | 46.663 | 51.668 |
| miss, early, miss | Uncapped | 263 | offset | 49.738 | 51.089 | 46.218 |
| miss, early, miss | 12,378 bytes | 257 | start | 49.585 | 59.330 | 50.095 |
| miss, early, miss | 12,378 bytes | 257 | offset | 56.852 | 53.595 | 52.187 |
| miss, early, miss | 12,378 bytes | 263 | start | 51.469 | 57.171 | 50.267 |
| miss, early, miss | 12,378 bytes | 263 | offset | 51.380 | 54.371 | 50.907 |
| miss, early, miss | 18,558 bytes | 257 | start | 50.877 | 53.181 | 50.894 |
| miss, early, miss | 18,558 bytes | 257 | offset | 50.168 | 53.418 | 49.432 |
| miss, early, miss | 18,558 bytes | 263 | start | 55.014 | 49.553 | 47.636 |
| miss, early, miss | 18,558 bytes | 263 | offset | 50.313 | 48.356 | 50.709 |
| miss, match, early | Uncapped | 257 | start | 45.894 | 49.376 | 58.465 |
| miss, match, early | Uncapped | 257 | offset | 49.786 | 46.704 | 52.848 |
| miss, match, early | Uncapped | 263 | start | 48.599 | 48.711 | 45.069 |
| miss, match, early | Uncapped | 263 | offset | 48.310 | 44.369 | 54.373 |
| miss, match, early | 12,378 bytes | 257 | start | 56.328 | 51.564 | 54.931 |
| miss, match, early | 12,378 bytes | 257 | offset | 55.410 | 49.832 | 49.659 |
| miss, match, early | 12,378 bytes | 263 | start | 49.051 | 56.297 | 50.400 |
| miss, match, early | 12,378 bytes | 263 | offset | 50.152 | 49.028 | 57.170 |
| miss, match, early | 18,558 bytes | 257 | start | 53.090 | 54.944 | 51.193 |
| miss, match, early | 18,558 bytes | 257 | offset | 54.999 | 52.765 | 54.816 |
| miss, match, early | 18,558 bytes | 263 | start | 48.603 | 52.849 | 46.825 |
| miss, match, early | 18,558 bytes | 263 | offset | 46.204 | 48.425 | 51.748 |
| miss, miss, early | Uncapped | 257 | start | 55.348 | 51.870 | 53.758 |
| miss, miss, early | Uncapped | 257 | offset | 45.666 | 50.862 | 46.187 |
| miss, miss, early | Uncapped | 263 | start | 50.512 | 43.411 | 47.096 |
| miss, miss, early | Uncapped | 263 | offset | 47.782 | 49.060 | 47.132 |
| miss, miss, early | 12,378 bytes | 257 | start | 52.351 | 54.963 | 50.772 |
| miss, miss, early | 12,378 bytes | 257 | offset | 54.187 | 60.114 | 50.557 |
| miss, miss, early | 12,378 bytes | 263 | start | 54.624 | 49.465 | 51.561 |
| miss, miss, early | 12,378 bytes | 263 | offset | 58.167 | 52.133 | 52.682 |
| miss, miss, early | 18,558 bytes | 257 | start | 53.218 | 53.625 | 51.583 |
| miss, miss, early | 18,558 bytes | 257 | offset | 47.660 | 61.321 | 47.373 |
| miss, miss, early | 18,558 bytes | 263 | start | 48.987 | 49.159 | 50.922 |
| miss, miss, early | 18,558 bytes | 263 | offset | 55.699 | 49.444 | 48.468 |

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Encoded fixtures were reused across read modes in each pass. Fresh processes varied library load order across passes. Passes a and b ran on CPU 1. Passes d and e ran on CPU 2. Passes c, f, and g ran on CPU 3. The five-vCPU host had a four-CPU cgroup budget, and the parallel exact suites initially shared CPU 0. The 18,558 bytes pool adds two complete cap-specific passes on CPUs 1 and 2, with all previous results included. The pooled ratio is the median of the baseline-to-candidate ratios across three seeds and all complete passes for that cap. Timing includes opening the file, hashing, membership, reads, framing, and replay. GCC 14.2.0 and Python 3.12.14 ran on an x86-64 KVM guest with an Intel Xeon Platinum 8573C.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `7bc8529` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, later-separator, overlapping-period, tied-later-window, masked-witness, misleading-first-witness, misleading-later-witness, unresolved-third-window, moving-witness, misleading-scan, short-window-majority, tied-eight-row, tied-ten-row, empty-eight-row, empty-ten-row, sole-rival ten-row, one- or two-vote eight-row deficit, the one-, two-, and three-vote four-row deficit cases, the split four-row votes, and the neutral four-row patterns. The uncapped grid uses all earlier workloads.

| Windows at 136, 148, 160 | Read mode | First period | Changed-row pattern | #206, µs | Bounded overlap filter, µs | 61-bit ratio | 62-bit ratio | 63-bit ratio |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| early, early, early | Uncapped | 257 | start | 87.005–89.045 | 47.042–48.356 | 1.815× | 1.785× | 1.852× |
| early, early, early | Uncapped | 257 | offset | 84.896–89.764 | 46.764–48.277 | 1.844× | 1.802× | 1.799× |
| early, early, early | Uncapped | 263 | start | 84.024–90.319 | 46.473–48.846 | 1.800× | 1.784× | 1.820× |
| early, early, early | Uncapped | 263 | offset | 86.185–88.187 | 46.343–47.480 | 1.857× | 1.817× | 1.843× |
| early, early, late | Uncapped | 257 | start | 86.385–87.476 | 47.260–47.679 | 1.835× | 1.803× | 1.804× |
| early, early, late | Uncapped | 257 | offset | 85.630–89.545 | 47.030–47.790 | 1.830× | 1.832× | 1.837× |
| early, early, late | Uncapped | 263 | start | 85.084–87.264 | 47.293–47.991 | 1.810× | 1.781× | 1.801× |
| early, early, late | Uncapped | 263 | offset | 86.581–89.365 | 46.988–48.576 | 1.815× | 1.847× | 1.805× |
| early, early, match | Uncapped | 257 | start | 85.714–88.194 | 46.772–46.969 | 1.831× | 1.833× | 1.826× |
| early, early, match | Uncapped | 257 | offset | 86.432–88.929 | 46.997–47.745 | 1.857× | 1.814× | 1.836× |
| early, early, match | Uncapped | 263 | start | 85.413–89.563 | 46.637–48.052 | 1.823× | 1.841× | 1.795× |
| early, early, match | Uncapped | 263 | offset | 85.419–87.510 | 47.157–47.565 | 1.828× | 1.761× | 1.849× |
| early, early, miss | Uncapped | 257 | start | 85.460–86.885 | 47.945–48.720 | 1.791× | 1.776× | 1.773× |
| early, early, miss | Uncapped | 257 | offset | 84.897–89.049 | 48.727–49.869 | 1.781× | 1.784× | 1.742× |
| early, early, miss | Uncapped | 263 | start | 86.129–86.730 | 47.510–49.619 | 1.764× | 1.766× | 1.776× |
| early, early, miss | Uncapped | 263 | offset | 85.559–88.365 | 48.268–48.689 | 1.791× | 1.811× | 1.755× |
| early, late, early | Uncapped | 257 | start | 87.563–88.074 | 46.620–47.857 | 1.836× | 1.824× | 1.811× |
| early, late, early | Uncapped | 257 | offset | 85.922–88.280 | 47.375–47.597 | 1.812× | 1.797× | 1.850× |
| early, late, early | Uncapped | 263 | start | 87.330–89.778 | 47.792–48.334 | 1.814× | 1.831× | 1.829× |
| early, late, early | Uncapped | 263 | offset | 84.852–88.157 | 46.391–47.282 | 1.806× | 1.798× | 1.814× |
| early, match, early | Uncapped | 257 | start | 86.412–87.755 | 47.116–47.330 | 1.827× | 1.823× | 1.832× |
| early, match, early | Uncapped | 257 | offset | 86.665–88.063 | 47.664–47.807 | 1.820× | 1.825× | 1.840× |
| early, match, early | Uncapped | 263 | start | 85.836–87.348 | 46.335–46.841 | 1.851× | 1.834× | 1.803× |
| early, match, early | Uncapped | 263 | offset | 85.335–88.532 | 46.394–48.189 | 1.843× | 1.811× | 1.852× |
| early, match, match | Uncapped | 257 | start | 85.373–87.755 | 47.406–47.721 | 1.824× | 1.817× | 1.814× |
| early, match, match | Uncapped | 257 | offset | 85.670–88.911 | 47.383–49.350 | 1.802× | 1.802× | 1.830× |
| early, match, match | Uncapped | 263 | start | 85.408–87.849 | 46.094–47.376 | 1.792× | 1.824× | 1.820× |
| early, match, match | Uncapped | 263 | offset | 85.845–87.217 | 47.139–47.456 | 1.832× | 1.831× | 1.816× |
| early, match, miss | Uncapped | 257 | start | 86.568–88.281 | 47.412–49.805 | 1.758× | 1.823× | 1.804× |
| early, match, miss | Uncapped | 257 | offset | 85.220–87.773 | 47.903–49.098 | 1.781× | 1.771× | 1.776× |
| early, match, miss | Uncapped | 263 | start | 85.271–87.997 | 48.148–48.835 | 1.756× | 1.796× | 1.766× |
| early, match, miss | Uncapped | 263 | offset | 86.448–88.849 | 48.960–49.766 | 1.760× | 1.799× | 1.775× |
| early, miss, early | Uncapped | 257 | start | 84.725–88.292 | 48.124–48.588 | 1.789× | 1.753× | 1.758× |
| early, miss, early | Uncapped | 257 | offset | 85.689–86.401 | 47.376–49.800 | 1.780× | 1.763× | 1.770× |
| early, miss, early | Uncapped | 263 | start | 84.340–90.753 | 47.922–48.608 | 1.778× | 1.787× | 1.810× |
| early, miss, early | Uncapped | 263 | offset | 86.235–87.917 | 48.177–48.759 | 1.794× | 1.767× | 1.761× |
| early, miss, match | Uncapped | 257 | start | 84.772–87.549 | 47.868–48.880 | 1.782× | 1.769× | 1.766× |
| early, miss, match | Uncapped | 257 | offset | 85.919–87.747 | 48.438–49.548 | 1.749× | 1.756× | 1.776× |
| early, miss, match | Uncapped | 263 | start | 85.855–89.040 | 48.438–49.854 | 1.791× | 1.779× | 1.777× |
| early, miss, match | Uncapped | 263 | offset | 85.421–86.935 | 48.272–48.794 | 1.801× | 1.789× | 1.737× |
| early, miss, miss | Uncapped | 257 | start | 84.893–86.782 | 49.136–49.611 | 1.764× | 1.758× | 1.798× |
| early, miss, miss | Uncapped | 257 | offset | 86.584–91.316 | 49.536–51.053 | 1.825× | 1.733× | 1.735× |
| early, miss, miss | Uncapped | 263 | start | 85.523–88.819 | 48.922–49.804 | 1.745× | 1.730× | 1.745× |
| early, miss, miss | Uncapped | 263 | offset | 86.317–87.909 | 48.712–49.393 | 1.743× | 1.737× | 1.757× |
| late, early, early | Uncapped | 257 | start | 86.683–89.850 | 46.977–48.045 | 1.818× | 1.818× | 1.801× |
| late, early, early | Uncapped | 257 | offset | 86.271–87.195 | 47.281–47.738 | 1.863× | 1.813× | 1.801× |
| late, early, early | Uncapped | 263 | start | 85.757–87.358 | 46.553–47.936 | 1.815× | 1.822× | 1.838× |
| late, early, early | Uncapped | 263 | offset | 87.106–87.803 | 47.025–49.398 | 1.812× | 1.778× | 1.791× |
| match, early, early | Uncapped | 257 | start | 85.091–89.426 | 46.345–47.892 | 1.827× | 1.776× | 1.848× |
| match, early, early | Uncapped | 257 | offset | 86.855–88.558 | 47.567–48.568 | 1.810× | 1.804× | 1.816× |
| match, early, early | Uncapped | 263 | start | 86.344–87.876 | 46.426–47.995 | 1.841× | 1.803× | 1.862× |
| match, early, early | Uncapped | 263 | offset | 85.669–89.452 | 46.565–47.983 | 1.814× | 1.843× | 1.804× |
| match, early, match | Uncapped | 257 | start | 85.763–91.367 | 47.107–49.393 | 1.821× | 1.796× | 1.811× |
| match, early, match | Uncapped | 257 | offset | 86.201–87.927 | 46.130–47.702 | 1.844× | 1.835× | 1.876× |
| match, early, match | Uncapped | 263 | start | 85.741–87.716 | 46.465–47.788 | 1.809× | 1.835× | 1.820× |
| match, early, match | Uncapped | 263 | offset | 86.578–89.057 | 46.391–48.228 | 1.828× | 1.817× | 1.841× |
| match, early, miss | Uncapped | 257 | start | 86.211–89.564 | 48.699–49.426 | 1.781× | 1.779× | 1.789× |
| match, early, miss | Uncapped | 257 | offset | 86.806–87.170 | 48.456–49.098 | 1.734× | 1.765× | 1.739× |
| match, early, miss | Uncapped | 263 | start | 86.608–87.489 | 47.646–49.435 | 1.787× | 1.741× | 1.786× |
| match, early, miss | Uncapped | 263 | offset | 85.716–88.206 | 48.275–49.044 | 1.803× | 1.788× | 1.768× |
| match, match, early | Uncapped | 257 | start | 86.428–88.076 | 46.044–47.863 | 1.855× | 1.807× | 1.851× |
| match, match, early | Uncapped | 257 | offset | 85.385–86.969 | 47.160–48.102 | 1.815× | 1.809× | 1.848× |
| match, match, early | Uncapped | 263 | start | 85.597–86.755 | 46.138–47.441 | 1.805× | 1.817× | 1.823× |
| match, match, early | Uncapped | 263 | offset | 85.538–87.312 | 47.976–48.957 | 1.798× | 1.786× | 1.797× |
| match, miss, early | Uncapped | 257 | start | 85.894–88.470 | 48.300–49.614 | 1.792× | 1.728× | 1.775× |
| match, miss, early | Uncapped | 257 | offset | 85.799–88.032 | 48.245–48.920 | 1.759× | 1.774× | 1.738× |
| match, miss, early | Uncapped | 263 | start | 85.487–87.885 | 47.649–48.249 | 1.804× | 1.773× | 1.778× |
| match, miss, early | Uncapped | 263 | offset | 85.183–85.893 | 48.873–49.320 | 1.757× | 1.787× | 1.730× |
| miss, early, early | Uncapped | 257 | start | 84.811–88.682 | 48.045–51.160 | 1.766× | 1.773× | 1.729× |
| miss, early, early | Uncapped | 257 | offset | 86.465–87.974 | 47.516–48.903 | 1.744× | 1.829× | 1.770× |
| miss, early, early | Uncapped | 263 | start | 85.725–88.339 | 48.746–50.177 | 1.725× | 1.763× | 1.777× |
| miss, early, early | Uncapped | 263 | offset | 85.093–89.085 | 47.371–49.024 | 1.780× | 1.779× | 1.792× |
| miss, early, match | Uncapped | 257 | start | 85.665–89.581 | 47.537–49.596 | 1.825× | 1.807× | 1.797× |
| miss, early, match | Uncapped | 257 | offset | 85.158–88.449 | 48.083–50.183 | 1.773× | 1.759× | 1.765× |
| miss, early, match | Uncapped | 263 | start | 85.075–86.850 | 48.039–48.855 | 1.762× | 1.766× | 1.799× |
| miss, early, match | Uncapped | 263 | offset | 86.955–87.620 | 47.946–48.831 | 1.782× | 1.776× | 1.773× |
| miss, early, miss | Uncapped | 257 | start | 85.297–89.190 | 49.148–49.196 | 1.762× | 1.741× | 1.752× |
| miss, early, miss | Uncapped | 257 | offset | 84.261–89.411 | 48.991–49.551 | 1.782× | 1.740× | 1.765× |
| miss, early, miss | Uncapped | 263 | start | 86.271–90.240 | 47.758–49.632 | 1.766× | 1.744× | 1.757× |
| miss, early, miss | Uncapped | 263 | offset | 86.171–88.860 | 49.007–49.406 | 1.761× | 1.774× | 1.729× |
| miss, match, early | Uncapped | 257 | start | 85.053–87.258 | 46.965–47.813 | 1.792× | 1.791× | 1.797× |
| miss, match, early | Uncapped | 257 | offset | 87.085–89.789 | 48.753–49.434 | 1.829× | 1.777× | 1.761× |
| miss, match, early | Uncapped | 263 | start | 86.174–87.902 | 48.346–48.692 | 1.761× | 1.786× | 1.788× |
| miss, match, early | Uncapped | 263 | offset | 86.801–89.170 | 48.141–49.026 | 1.746× | 1.775× | 1.773× |
| miss, miss, early | Uncapped | 257 | start | 85.483–89.074 | 49.075–49.702 | 1.732× | 1.755× | 1.794× |
| miss, miss, early | Uncapped | 257 | offset | 85.490–86.770 | 48.404–48.958 | 1.748× | 1.717× | 1.753× |
| miss, miss, early | Uncapped | 263 | start | 85.712–88.489 | 48.390–50.161 | 1.754× | 1.752× | 1.779× |
| miss, miss, early | Uncapped | 263 | offset | 85.861–87.880 | 49.214–50.547 | 1.761× | 1.734× | 1.770× |
| early, early, early | 12,378 bytes | 257 | start | 95.526–96.968 | 39.977–40.900 | 2.372× | 2.412× | 2.427× |
| early, early, early | 12,378 bytes | 257 | offset | 96.816–97.721 | 39.635–40.187 | 2.434× | 2.394× | 2.411× |
| early, early, early | 12,378 bytes | 263 | start | 96.467–99.639 | 39.834–41.320 | 2.426× | 2.437× | 2.412× |
| early, early, early | 12,378 bytes | 263 | offset | 97.202–100.189 | 40.277–40.394 | 2.382× | 2.387× | 2.412× |
| early, early, late | 12,378 bytes | 257 | start | 95.816–97.910 | 40.130–40.324 | 2.405× | 2.380× | 2.403× |
| early, early, late | 12,378 bytes | 257 | offset | 95.828–98.286 | 39.529–41.019 | 2.417× | 2.413× | 2.427× |
| early, early, late | 12,378 bytes | 263 | start | 96.222–99.438 | 40.098–40.380 | 2.445× | 2.394× | 2.416× |
| early, early, late | 12,378 bytes | 263 | offset | 97.996–99.375 | 39.894–40.696 | 2.365× | 2.419× | 2.436× |
| early, early, match | 12,378 bytes | 257 | start | 95.785–97.453 | 39.729–40.224 | 2.344× | 2.424× | 2.398× |
| early, early, match | 12,378 bytes | 257 | offset | 97.396–97.897 | 39.864–40.158 | 2.434× | 2.359× | 2.384× |
| early, early, match | 12,378 bytes | 263 | start | 95.691–97.909 | 39.525–39.847 | 2.415× | 2.428× | 2.463× |
| early, early, match | 12,378 bytes | 263 | offset | 96.553–98.778 | 39.478–40.181 | 2.435× | 2.376× | 2.405× |
| early, early, miss | 12,378 bytes | 257 | start | 95.566–98.677 | 40.885–41.360 | 2.316× | 2.307× | 2.364× |
| early, early, miss | 12,378 bytes | 257 | offset | 97.840–99.275 | 41.651–42.818 | 2.338× | 2.323× | 2.273× |
| early, early, miss | 12,378 bytes | 263 | start | 96.577–99.130 | 41.186–41.709 | 2.315× | 2.367× | 2.349× |
| early, early, miss | 12,378 bytes | 263 | offset | 96.702–97.691 | 41.299–41.646 | 2.320× | 2.311× | 2.320× |
| early, late, early | 12,378 bytes | 257 | start | 95.752–97.758 | 39.348–39.743 | 2.459× | 2.451× | 2.428× |
| early, late, early | 12,378 bytes | 257 | offset | 97.167–97.546 | 39.849–40.311 | 2.408× | 2.407× | 2.450× |
| early, late, early | 12,378 bytes | 263 | start | 96.775–97.504 | 40.137–40.957 | 2.420× | 2.410× | 2.406× |
| early, late, early | 12,378 bytes | 263 | offset | 97.556–98.100 | 40.066–40.406 | 2.388× | 2.396× | 2.425× |
| early, match, early | 12,378 bytes | 257 | start | 96.533–98.320 | 39.237–40.677 | 2.466× | 2.393× | 2.351× |
| early, match, early | 12,378 bytes | 257 | offset | 97.178–99.648 | 39.871–40.366 | 2.416× | 2.385× | 2.419× |
| early, match, early | 12,378 bytes | 263 | start | 96.423–98.715 | 39.341–39.934 | 2.457× | 2.448× | 2.415× |
| early, match, early | 12,378 bytes | 263 | offset | 96.899–98.929 | 40.002–41.310 | 2.426× | 2.463× | 2.425× |
| early, match, match | 12,378 bytes | 257 | start | 95.003–97.098 | 39.589–40.469 | 2.396× | 2.363× | 2.393× |
| early, match, match | 12,378 bytes | 257 | offset | 96.972–99.202 | 39.988–40.739 | 2.406× | 2.409× | 2.373× |
| early, match, match | 12,378 bytes | 263 | start | 96.431–98.911 | 39.663–40.557 | 2.382× | 2.437× | 2.440× |
| early, match, match | 12,378 bytes | 263 | offset | 94.623–101.500 | 38.828–40.340 | 2.451× | 2.423× | 2.415× |
| early, match, miss | 12,378 bytes | 257 | start | 96.522–99.080 | 40.731–41.572 | 2.341× | 2.360× | 2.363× |
| early, match, miss | 12,378 bytes | 257 | offset | 95.819–98.583 | 41.146–41.536 | 2.304× | 2.311× | 2.319× |
| early, match, miss | 12,378 bytes | 263 | start | 97.657–98.663 | 40.217–42.273 | 2.364× | 2.351× | 2.371× |
| early, match, miss | 12,378 bytes | 263 | offset | 97.182–98.884 | 41.360–41.768 | 2.337× | 2.349× | 2.341× |
| early, miss, early | 12,378 bytes | 257 | start | 96.055–98.294 | 41.053–42.022 | 2.329× | 2.318× | 2.354× |
| early, miss, early | 12,378 bytes | 257 | offset | 96.540–99.071 | 41.441–42.334 | 2.338× | 2.356× | 2.333× |
| early, miss, early | 12,378 bytes | 263 | start | 97.875–98.735 | 41.298–41.675 | 2.392× | 2.304× | 2.331× |
| early, miss, early | 12,378 bytes | 263 | offset | 95.805–99.737 | 41.408–42.396 | 2.351× | 2.294× | 2.327× |
| early, miss, match | 12,378 bytes | 257 | start | 97.248–99.692 | 41.547–42.188 | 2.306× | 2.357× | 2.333× |
| early, miss, match | 12,378 bytes | 257 | offset | 96.573–99.732 | 40.395–43.478 | 2.322× | 2.367× | 2.342× |
| early, miss, match | 12,378 bytes | 263 | start | 96.994–101.181 | 40.694–41.554 | 2.317× | 2.373× | 2.382× |
| early, miss, match | 12,378 bytes | 263 | offset | 99.023–100.612 | 41.708–42.478 | 2.354× | 2.326× | 2.361× |
| early, miss, miss | 12,378 bytes | 257 | start | 96.550–99.492 | 41.464–43.059 | 2.312× | 2.296× | 2.291× |
| early, miss, miss | 12,378 bytes | 257 | offset | 95.989–98.337 | 42.404–42.542 | 2.259× | 2.259× | 2.265× |
| early, miss, miss | 12,378 bytes | 263 | start | 97.788–98.972 | 41.801–43.100 | 2.317× | 2.283× | 2.284× |
| early, miss, miss | 12,378 bytes | 263 | offset | 97.215–100.083 | 42.491–43.344 | 2.262× | 2.283× | 2.309× |
| late, early, early | 12,378 bytes | 257 | start | 97.100–99.227 | 39.986–40.716 | 2.388× | 2.390× | 2.350× |
| late, early, early | 12,378 bytes | 257 | offset | 97.336–98.312 | 39.851–40.736 | 2.380× | 2.382× | 2.422× |
| late, early, early | 12,378 bytes | 263 | start | 97.947–98.305 | 39.167–40.310 | 2.430× | 2.365× | 2.453× |
| late, early, early | 12,378 bytes | 263 | offset | 95.961–102.877 | 39.667–40.773 | 2.499× | 2.353× | 2.481× |
| match, early, early | 12,378 bytes | 257 | start | 96.126–99.007 | 40.088–41.810 | 2.442× | 2.323× | 2.426× |
| match, early, early | 12,378 bytes | 257 | offset | 97.364–100.232 | 40.166–40.913 | 2.455× | 2.379× | 2.401× |
| match, early, early | 12,378 bytes | 263 | start | 95.788–99.085 | 39.282–40.113 | 2.475× | 2.477× | 2.379× |
| match, early, early | 12,378 bytes | 263 | offset | 97.740–99.319 | 40.438–40.455 | 2.368× | 2.430× | 2.430× |
| match, early, match | 12,378 bytes | 257 | start | 97.567–98.291 | 40.407–40.424 | 2.372× | 2.357× | 2.418× |
| match, early, match | 12,378 bytes | 257 | offset | 96.375–97.462 | 39.513–40.164 | 2.481× | 2.380× | 2.435× |
| match, early, match | 12,378 bytes | 263 | start | 97.663–101.651 | 39.642–41.077 | 2.471× | 2.431× | 2.402× |
| match, early, match | 12,378 bytes | 263 | offset | 96.366–99.653 | 39.531–40.698 | 2.438× | 2.425× | 2.464× |
| match, early, miss | 12,378 bytes | 257 | start | 95.762–97.600 | 41.176–42.641 | 2.280× | 2.300× | 2.339× |
| match, early, miss | 12,378 bytes | 257 | offset | 95.510–97.966 | 40.931–42.126 | 2.321× | 2.287× | 2.355× |
| match, early, miss | 12,378 bytes | 263 | start | 98.837–99.614 | 41.171–41.833 | 2.396× | 2.298× | 2.338× |
| match, early, miss | 12,378 bytes | 263 | offset | 98.405–100.069 | 40.866–42.035 | 2.349× | 2.364× | 2.358× |
| match, match, early | 12,378 bytes | 257 | start | 96.887–99.617 | 39.455–40.324 | 2.362× | 2.407× | 2.454× |
| match, match, early | 12,378 bytes | 257 | offset | 97.406–99.464 | 40.401–41.221 | 2.370× | 2.368× | 2.405× |
| match, match, early | 12,378 bytes | 263 | start | 96.665–97.527 | 39.381–40.219 | 2.484× | 2.432× | 2.397× |
| match, match, early | 12,378 bytes | 263 | offset | 96.309–98.469 | 39.669–41.131 | 2.404× | 2.373× | 2.411× |
| match, miss, early | 12,378 bytes | 257 | start | 96.713–97.654 | 41.633–42.014 | 2.345× | 2.326× | 2.336× |
| match, miss, early | 12,378 bytes | 257 | offset | 97.306–98.511 | 41.264–41.559 | 2.295× | 2.277× | 2.329× |
| match, miss, early | 12,378 bytes | 263 | start | 96.115–99.712 | 40.949–41.657 | 2.322× | 2.376× | 2.342× |
| match, miss, early | 12,378 bytes | 263 | offset | 97.178–100.365 | 41.124–41.893 | 2.321× | 2.379× | 2.355× |
| miss, early, early | 12,378 bytes | 257 | start | 97.743–98.657 | 40.846–41.887 | 2.390× | 2.318× | 2.332× |
| miss, early, early | 12,378 bytes | 257 | offset | 96.336–98.118 | 40.734–42.154 | 2.361× | 2.319× | 2.299× |
| miss, early, early | 12,378 bytes | 263 | start | 97.177–98.609 | 40.350–41.464 | 2.364× | 2.357× | 2.397× |
| miss, early, early | 12,378 bytes | 263 | offset | 96.974–98.194 | 40.909–41.706 | 2.320× | 2.354× | 2.308× |
| miss, early, match | 12,378 bytes | 257 | start | 96.462–96.812 | 41.278–41.802 | 2.321× | 2.313× | 2.344× |
| miss, early, match | 12,378 bytes | 257 | offset | 98.016–98.183 | 41.568–42.241 | 2.361× | 2.350× | 2.327× |
| miss, early, match | 12,378 bytes | 263 | start | 96.277–99.214 | 41.084–41.444 | 2.369× | 2.338× | 2.399× |
| miss, early, match | 12,378 bytes | 263 | offset | 96.515–99.672 | 40.934–41.280 | 2.347× | 2.348× | 2.358× |
| miss, early, miss | 12,378 bytes | 257 | start | 98.039–98.683 | 41.613–43.643 | 2.324× | 2.269× | 2.335× |
| miss, early, miss | 12,378 bytes | 257 | offset | 97.465–98.198 | 42.434–43.701 | 2.272× | 2.278× | 2.273× |
| miss, early, miss | 12,378 bytes | 263 | start | 97.018–99.920 | 42.238–43.146 | 2.260× | 2.254× | 2.321× |
| miss, early, miss | 12,378 bytes | 263 | offset | 96.343–98.870 | 41.739–43.038 | 2.271× | 2.350× | 2.285× |
| miss, match, early | 12,378 bytes | 257 | start | 96.478–99.203 | 41.064–41.779 | 2.382× | 2.301× | 2.385× |
| miss, match, early | 12,378 bytes | 257 | offset | 95.647–98.388 | 41.161–42.606 | 2.324× | 2.320× | 2.340× |
| miss, match, early | 12,378 bytes | 263 | start | 97.200–99.243 | 40.733–41.862 | 2.342× | 2.284× | 2.401× |
| miss, match, early | 12,378 bytes | 263 | offset | 96.204–100.686 | 41.317–42.914 | 2.353× | 2.374× | 2.376× |
| miss, miss, early | 12,378 bytes | 257 | start | 96.660–97.395 | 41.448–41.854 | 2.311× | 2.266× | 2.329× |
| miss, miss, early | 12,378 bytes | 257 | offset | 98.165–99.116 | 41.763–42.302 | 2.285× | 2.303× | 2.368× |
| miss, miss, early | 12,378 bytes | 263 | start | 97.845–100.148 | 41.739–42.275 | 2.352× | 2.306× | 2.346× |
| miss, miss, early | 12,378 bytes | 263 | offset | 97.434–101.377 | 42.230–43.743 | 2.301× | 2.287× | 2.330× |
| early, early, early | 18,558 bytes | 257 | start | 90.265–92.626 | 40.119–41.155 | 2.240× | 2.274× | 2.191× |
| early, early, early | 18,558 bytes | 257 | offset | 90.278–94.276 | 39.806–40.708 | 2.311× | 2.244× | 2.250× |
| early, early, early | 18,558 bytes | 263 | start | 92.715–93.517 | 41.037–41.382 | 2.215× | 2.254× | 2.216× |
| early, early, early | 18,558 bytes | 263 | offset | 90.225–94.116 | 40.343–40.748 | 2.289× | 2.213× | 2.271× |
| early, early, late | 18,558 bytes | 257 | start | 90.505–93.469 | 40.762–40.996 | 2.251× | 2.231× | 2.245× |
| early, early, late | 18,558 bytes | 257 | offset | 90.605–95.018 | 39.763–41.358 | 2.309× | 2.218× | 2.229× |
| early, early, late | 18,558 bytes | 263 | start | 91.505–93.431 | 39.990–40.758 | 2.263× | 2.243× | 2.271× |
| early, early, late | 18,558 bytes | 263 | offset | 91.478–94.312 | 39.236–41.494 | 2.250× | 2.265× | 2.232× |
| early, early, match | 18,558 bytes | 257 | start | 92.179–94.623 | 39.821–41.182 | 2.243× | 2.255× | 2.291× |
| early, early, match | 18,558 bytes | 257 | offset | 91.908–94.540 | 39.440–41.277 | 2.225× | 2.243× | 2.319× |
| early, early, match | 18,558 bytes | 263 | start | 91.464–94.021 | 40.324–41.680 | 2.271× | 2.214× | 2.230× |
| early, early, match | 18,558 bytes | 263 | offset | 90.303–93.014 | 39.338–40.845 | 2.251× | 2.269× | 2.250× |
| early, early, miss | 18,558 bytes | 257 | start | 92.625–93.589 | 42.155–42.800 | 2.204× | 2.146× | 2.202× |
| early, early, miss | 18,558 bytes | 257 | offset | 92.951–93.541 | 41.117–41.953 | 2.203× | 2.187× | 2.186× |
| early, early, miss | 18,558 bytes | 263 | start | 91.817–93.690 | 41.481–42.120 | 2.222× | 2.131× | 2.173× |
| early, early, miss | 18,558 bytes | 263 | offset | 90.825–93.078 | 41.341–42.030 | 2.226× | 2.153× | 2.143× |
| early, late, early | 18,558 bytes | 257 | start | 91.995–94.640 | 39.940–40.802 | 2.293× | 2.196× | 2.290× |
| early, late, early | 18,558 bytes | 257 | offset | 92.272–93.032 | 40.116–40.327 | 2.294× | 2.270× | 2.272× |
| early, late, early | 18,558 bytes | 263 | start | 91.371–93.166 | 40.184–40.705 | 2.281× | 2.232× | 2.243× |
| early, late, early | 18,558 bytes | 263 | offset | 92.130–93.665 | 40.204–40.866 | 2.248× | 2.236× | 2.262× |
| early, match, early | 18,558 bytes | 257 | start | 91.406–93.662 | 40.363–41.773 | 2.225× | 2.236× | 2.265× |
| early, match, early | 18,558 bytes | 257 | offset | 90.206–91.925 | 39.785–40.271 | 2.254× | 2.257× | 2.247× |
| early, match, early | 18,558 bytes | 263 | start | 92.061–93.260 | 39.936–41.862 | 2.308× | 2.252× | 2.310× |
| early, match, early | 18,558 bytes | 263 | offset | 90.085–94.370 | 39.269–41.239 | 2.249× | 2.196× | 2.261× |
| early, match, match | 18,558 bytes | 257 | start | 92.722–95.468 | 40.811–41.104 | 2.231× | 2.270× | 2.280× |
| early, match, match | 18,558 bytes | 257 | offset | 91.142–92.371 | 40.029–40.611 | 2.304× | 2.205× | 2.279× |
| early, match, match | 18,558 bytes | 263 | start | 92.181–92.702 | 40.345–40.674 | 2.236× | 2.258× | 2.255× |
| early, match, match | 18,558 bytes | 263 | offset | 90.723–91.401 | 39.953–41.835 | 2.273× | 2.206× | 2.224× |
| early, match, miss | 18,558 bytes | 257 | start | 90.633–94.047 | 41.784–42.205 | 2.215× | 2.169× | 2.174× |
| early, match, miss | 18,558 bytes | 257 | offset | 89.879–94.790 | 40.824–43.087 | 2.147× | 2.213× | 2.188× |
| early, match, miss | 18,558 bytes | 263 | start | 92.072–95.158 | 41.081–42.630 | 2.182× | 2.211× | 2.225× |
| early, match, miss | 18,558 bytes | 263 | offset | 91.545–94.198 | 41.573–42.101 | 2.180× | 2.213× | 2.200× |
| early, miss, early | 18,558 bytes | 257 | start | 91.189–92.868 | 41.647–41.904 | 2.185× | 2.191× | 2.158× |
| early, miss, early | 18,558 bytes | 257 | offset | 92.579–93.333 | 41.733–42.590 | 2.154× | 2.169× | 2.204× |
| early, miss, early | 18,558 bytes | 263 | start | 91.201–94.200 | 41.838–42.958 | 2.197× | 2.155× | 2.139× |
| early, miss, early | 18,558 bytes | 263 | offset | 92.217–94.919 | 40.833–42.254 | 2.206× | 2.263× | 2.200× |
| early, miss, match | 18,558 bytes | 257 | start | 92.324–94.710 | 42.146–42.758 | 2.203× | 2.159× | 2.190× |
| early, miss, match | 18,558 bytes | 257 | offset | 91.922–95.597 | 41.041–42.116 | 2.213× | 2.179× | 2.199× |
| early, miss, match | 18,558 bytes | 263 | start | 91.965–93.209 | 41.378–42.276 | 2.189× | 2.198× | 2.210× |
| early, miss, match | 18,558 bytes | 263 | offset | 91.590–94.747 | 40.921–42.069 | 2.199× | 2.207× | 2.235× |
| early, miss, miss | 18,558 bytes | 257 | start | 92.841–93.835 | 41.843–43.250 | 2.228× | 2.110× | 2.144× |
| early, miss, miss | 18,558 bytes | 257 | offset | 91.172–93.210 | 41.677–43.014 | 2.165× | 2.116× | 2.186× |
| early, miss, miss | 18,558 bytes | 263 | start | 91.865–93.638 | 42.398–43.040 | 2.140× | 2.146× | 2.102× |
| early, miss, miss | 18,558 bytes | 263 | offset | 90.016–91.444 | 40.779–42.692 | 2.171× | 2.221× | 2.139× |
| late, early, early | 18,558 bytes | 257 | start | 93.183–93.972 | 40.168–40.888 | 2.190× | 2.190× | 2.242× |
| late, early, early | 18,558 bytes | 257 | offset | 91.256–93.965 | 40.126–40.538 | 2.282× | 2.246× | 2.238× |
| late, early, early | 18,558 bytes | 263 | start | 92.505–93.540 | 40.035–40.341 | 2.281× | 2.236× | 2.305× |
| late, early, early | 18,558 bytes | 263 | offset | 91.434–92.882 | 38.516–40.486 | 2.307× | 2.276× | 2.301× |
| match, early, early | 18,558 bytes | 257 | start | 90.753–95.704 | 39.906–41.402 | 2.284× | 2.247× | 2.280× |
| match, early, early | 18,558 bytes | 257 | offset | 91.942–94.379 | 39.960–40.709 | 2.288× | 2.220× | 2.268× |
| match, early, early | 18,558 bytes | 263 | start | 92.730–93.364 | 39.777–40.887 | 2.263× | 2.238× | 2.261× |
| match, early, early | 18,558 bytes | 263 | offset | 90.005–94.184 | 39.649–40.549 | 2.242× | 2.260× | 2.264× |
| match, early, match | 18,558 bytes | 257 | start | 92.670–93.595 | 40.203–41.101 | 2.226× | 2.249× | 2.266× |
| match, early, match | 18,558 bytes | 257 | offset | 91.232–92.677 | 39.551–40.145 | 2.304× | 2.269× | 2.296× |
| match, early, match | 18,558 bytes | 263 | start | 92.017–93.984 | 39.678–40.882 | 2.304× | 2.282× | 2.260× |
| match, early, match | 18,558 bytes | 263 | offset | 90.605–92.510 | 39.594–40.424 | 2.313× | 2.273× | 2.288× |
| match, early, miss | 18,558 bytes | 257 | start | 91.818–94.303 | 41.478–43.037 | 2.170× | 2.184× | 2.191× |
| match, early, miss | 18,558 bytes | 257 | offset | 91.180–91.478 | 41.368–42.087 | 2.202× | 2.164× | 2.156× |
| match, early, miss | 18,558 bytes | 263 | start | 93.105–94.309 | 41.708–41.871 | 2.182× | 2.166× | 2.143× |
| match, early, miss | 18,558 bytes | 263 | offset | 92.079–97.614 | 41.305–42.318 | 2.189× | 2.183× | 2.213× |
| match, match, early | 18,558 bytes | 257 | start | 91.020–93.095 | 40.553–40.738 | 2.258× | 2.214× | 2.289× |
| match, match, early | 18,558 bytes | 257 | offset | 89.879–92.927 | 39.540–40.906 | 2.269× | 2.206× | 2.296× |
| match, match, early | 18,558 bytes | 263 | start | 91.333–93.222 | 38.587–40.813 | 2.252× | 2.240× | 2.310× |
| match, match, early | 18,558 bytes | 263 | offset | 92.366–92.948 | 39.204–41.667 | 2.249× | 2.247× | 2.306× |
| match, miss, early | 18,558 bytes | 257 | start | 93.234–95.015 | 41.848–42.417 | 2.216× | 2.153× | 2.196× |
| match, miss, early | 18,558 bytes | 257 | offset | 91.333–93.577 | 40.670–42.307 | 2.171× | 2.223× | 2.194× |
| match, miss, early | 18,558 bytes | 263 | start | 91.941–92.989 | 41.345–42.281 | 2.211× | 2.208× | 2.159× |
| match, miss, early | 18,558 bytes | 263 | offset | 91.800–94.291 | 41.120–41.585 | 2.161× | 2.166× | 2.218× |
| miss, early, early | 18,558 bytes | 257 | start | 91.429–94.349 | 41.144–42.475 | 2.193× | 2.191× | 2.185× |
| miss, early, early | 18,558 bytes | 257 | offset | 92.935–95.904 | 42.403–42.904 | 2.178× | 2.201× | 2.190× |
| miss, early, early | 18,558 bytes | 263 | start | 91.962–96.851 | 41.074–42.173 | 2.235× | 2.249× | 2.159× |
| miss, early, early | 18,558 bytes | 263 | offset | 92.430–93.263 | 40.988–43.111 | 2.176× | 2.131× | 2.184× |
| miss, early, match | 18,558 bytes | 257 | start | 91.972–93.749 | 41.424–42.861 | 2.194× | 2.155× | 2.239× |
| miss, early, match | 18,558 bytes | 257 | offset | 92.949–94.091 | 42.096–42.461 | 2.233× | 2.149× | 2.181× |
| miss, early, match | 18,558 bytes | 263 | start | 92.267–93.005 | 41.149–42.558 | 2.224× | 2.188× | 2.205× |
| miss, early, match | 18,558 bytes | 263 | offset | 91.210–94.244 | 41.362–42.816 | 2.140× | 2.199× | 2.234× |
| miss, early, miss | 18,558 bytes | 257 | start | 92.872–93.750 | 42.719–43.255 | 2.170× | 2.134× | 2.128× |
| miss, early, miss | 18,558 bytes | 257 | offset | 92.639–93.684 | 42.529–42.689 | 2.190× | 2.121× | 2.172× |
| miss, early, miss | 18,558 bytes | 263 | start | 92.382–93.698 | 42.839–43.104 | 2.130× | 2.194× | 2.176× |
| miss, early, miss | 18,558 bytes | 263 | offset | 93.480–94.025 | 43.055–44.012 | 2.142× | 2.082× | 2.100× |
| miss, match, early | 18,558 bytes | 257 | start | 92.722–93.843 | 41.004–42.522 | 2.248× | 2.129× | 2.221× |
| miss, match, early | 18,558 bytes | 257 | offset | 92.372–92.647 | 41.730–42.977 | 2.198× | 2.151× | 2.195× |
| miss, match, early | 18,558 bytes | 263 | start | 91.040–92.028 | 41.056–41.655 | 2.220× | 2.185× | 2.210× |
| miss, match, early | 18,558 bytes | 263 | offset | 91.297–94.762 | 40.987–41.453 | 2.210× | 2.211× | 2.203× |
| miss, miss, early | 18,558 bytes | 257 | start | 91.616–93.336 | 42.059–43.468 | 2.144× | 2.116× | 2.143× |
| miss, miss, early | 18,558 bytes | 257 | offset | 91.995–94.401 | 41.910–43.547 | 2.135× | 2.149× | 2.103× |
| miss, miss, early | 18,558 bytes | 263 | start | 91.593–94.210 | 41.696–43.120 | 2.178× | 2.154× | 2.149× |
| miss, miss, early | 18,558 bytes | 263 | offset | 92.332–94.970 | 42.301–42.844 | 2.144× | 2.131× | 2.135× |

All 792 target cells reached **1.717–2.499×** pooled throughput. The lowest pooled control was 0.955×. The lowest individual control median was 0.589×. Of 25,545 individual control medians, 1638 fell below 0.95×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #206 | Workload at the minimum |
| --- | ---: | ---: | --- |
| Uncapped | 1263 | 0.964× | `scan160257-all-leading-periods-start`, 62 bits |
| 12,378 bytes | 1044 | 0.957× | `scan148263-all-leading-periods-start`, 61 bits |
| 18,558 bytes | 1044 | 0.955× | `vote160263-all-leading-periods-start`, 63 bits |

## Selection and exact proof

A positive four-row margin is possible in 22 of the 64 ordered patterns. Twelve patterns have one exclusive earlier vote and two neutral windows. Six have two exclusive earlier votes and one neutral window. Four have three exclusive windows, with either three earlier votes or two earlier votes and one later vote.

The reversed witnesses nominate the rival first and the true period later. The selector compares both full overlaps after a positive margin. It supplies the earlier period as the default to the existing bounded comparison. The later period replaces it only when the later overlap has at most four differences and the earlier overlap has more than four. Both-fit and neither-fit ties keep the earlier period. The selected period still goes through full arithmetic proof of its seed and each changed row.

Independent comparisons of distinct records of the same template found four, five, and six retained replay differences with zero, one, and two shared misses respectively. All fit within the current seven-row retained replay bound. The staging array uses 24,720 bytes.

## Verification and limits

All 19,008 target stream decisions agreed with affine replay across all seeds, 22 patterns, and request caps of 0, 37, 12,378, and 18,558 bytes. The focused and broad uncapped UBSan suites passed at 61, 62, and 63 bits. Instrumentation checked both overlap ties, invalid seed and changed rows, rejected hints, shorter cycles, partial pipes, both retained slots, and one proof attempt per refill. Overlapping unread bytes were observed at caps of 0 and 18,558 bytes.

All 10,053 prior control decisions matched PR #206. The new branch added exact comparison work in 648 streams, with 216 at each timing cap and 324 each in the earlier `scan` and `vote` families. Only the overlap-check counters differed. The proof, staging, and retained-replay counters matched. All 53 repository unit tests passed.

To reproduce the full uncapped exact suite, run:

```sh
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py \
    --read-ahead --sanitize --checks-only
```

The 18,558-byte pool initially had a 0.9466× control in `vote160263-all-leading-periods-start` at 63 bits. The checkpoint rule called for two additional full, matched passes at a cap that missed 0.95× by at most one percentage point. Pooling both follow-up passes with every original 18,558-byte measurement moved that control to 0.9550×. The lowest control among the 3,135 cells that did not exercise the new branch was 0.960×.

These timing results apply to the tested synthetic 512-row records, fields, schedules, and read boundaries.

## Next checkpoint

Test the cases where a unique earlier rival nomination survives because both periods match the later witness or both miss it. Cross both later-witness outcomes with both shared outcomes at the intervening deciding window. An independent fixture check verified all 2,304 records. Capture the 144-cell baseline before testing bounded overlap recovery at the later witness.
