# Exact retention with two exclusive rival votes at four rows

Start from the three-rival-vote fixtures. In the `share` family, move the selected upper change to offset four just beyond the counted window so that both nominees agree there. In the `miss` family, put the selected change in the lower row so that both nominees disagree. The other two scan windows vote exclusively for the rival throughout. The earlier witnesses and exact overlap counts stay fixed.

## Baseline and acceptance criteria

Verify 3,456 records across rows 136, 148, and 160, both period orders, changed-row patterns, field widths, and seeds 133–135. Independently build PR #202 and predeclare 216 timing cells including read caps 0, 12,378, and 18,558. Record the baseline before changing selection. Require at least 1.25× pooled throughput in every target and a 0.95× floor across prior controls. Preserve both overlap ties, full seed and record verification, one proof attempt per refill, both retained slots, and the 24,720-byte staging array.

## Baseline observations

All 3,456 records matched the declared vote margins, the earlier witnesses, and the exact overlap counts. The two templates in each stream shared only the six-row leading motif. The instrumented PR #202 selector chose the rival after the four-row scan when the third window matched both nominees or neither in all 864 direct probes. The eight- and ten-row extensions and the full-overlap comparison were skipped on these paths.

Affine replay and the independent UBSan reader agreed at all three caps on valid streams, an invalid changed row, a shorter first record, a partial final header, and a partial final body.

Build the PR #202 sources at `1e10ad3` separately. Use the last reader returned by `compile_checks` with reciprocal division and membership, exceptional reciprocal checks, tangent caching, segment policy, streaming, and read-ahead. Encode this branch's fixtures once per seed, and pass the same file to each reader with caps 0, 12,378, and 18,558. Use the existing `measure` function with its 15 groups of eight decisions and rotating method order. Each cell shows the median of the three seed medians. Timing ran on CPU 2 with GCC 14.2.0 and Python 3.12.14 on an Intel Xeon Platinum 8573C.

The 216 baseline cell medians ranged from 45.295 to 60.756 µs per 16-record stream.

| Family | Read cap | Clean row | First period | Changed-row pattern | 61 bits, µs | 62 bits, µs | 63 bits, µs |
| --- | --- | ---: | ---: | --- | ---: | ---: | ---: |
| `share` | Uncapped | 136 | 257 | start | 46.642 | 45.938 | 52.245 |
| `share` | Uncapped | 136 | 257 | offset | 46.043 | 51.992 | 52.853 |
| `share` | Uncapped | 136 | 263 | start | 46.589 | 50.912 | 54.176 |
| `share` | Uncapped | 136 | 263 | offset | 47.589 | 53.895 | 46.608 |
| `share` | Uncapped | 148 | 257 | start | 50.045 | 46.267 | 46.184 |
| `share` | Uncapped | 148 | 257 | offset | 45.690 | 47.962 | 48.252 |
| `share` | Uncapped | 148 | 263 | start | 50.594 | 45.295 | 51.960 |
| `share` | Uncapped | 148 | 263 | offset | 46.158 | 47.001 | 46.750 |
| `share` | Uncapped | 160 | 257 | start | 48.010 | 46.312 | 49.126 |
| `share` | Uncapped | 160 | 257 | offset | 49.334 | 47.968 | 51.475 |
| `share` | Uncapped | 160 | 263 | start | 46.593 | 51.823 | 51.946 |
| `share` | Uncapped | 160 | 263 | offset | 52.409 | 49.095 | 47.914 |
| `share` | 12,378 bytes | 136 | 257 | start | 54.240 | 50.929 | 51.477 |
| `share` | 12,378 bytes | 136 | 257 | offset | 53.728 | 52.196 | 57.684 |
| `share` | 12,378 bytes | 136 | 263 | start | 54.124 | 56.639 | 51.529 |
| `share` | 12,378 bytes | 136 | 263 | offset | 50.613 | 56.616 | 51.621 |
| `share` | 12,378 bytes | 148 | 257 | start | 54.719 | 53.879 | 53.597 |
| `share` | 12,378 bytes | 148 | 257 | offset | 52.328 | 50.387 | 55.556 |
| `share` | 12,378 bytes | 148 | 263 | start | 51.690 | 50.438 | 57.048 |
| `share` | 12,378 bytes | 148 | 263 | offset | 50.363 | 54.075 | 52.288 |
| `share` | 12,378 bytes | 160 | 257 | start | 50.757 | 50.797 | 52.927 |
| `share` | 12,378 bytes | 160 | 257 | offset | 53.840 | 49.906 | 54.620 |
| `share` | 12,378 bytes | 160 | 263 | start | 52.209 | 53.906 | 60.756 |
| `share` | 12,378 bytes | 160 | 263 | offset | 55.744 | 56.426 | 52.919 |
| `share` | 18,558 bytes | 136 | 257 | start | 49.473 | 48.692 | 53.194 |
| `share` | 18,558 bytes | 136 | 257 | offset | 49.638 | 49.423 | 51.976 |
| `share` | 18,558 bytes | 136 | 263 | start | 51.533 | 51.286 | 55.093 |
| `share` | 18,558 bytes | 136 | 263 | offset | 50.566 | 50.881 | 48.658 |
| `share` | 18,558 bytes | 148 | 257 | start | 48.487 | 50.162 | 49.332 |
| `share` | 18,558 bytes | 148 | 257 | offset | 48.115 | 48.857 | 53.575 |
| `share` | 18,558 bytes | 148 | 263 | start | 49.481 | 48.232 | 48.427 |
| `share` | 18,558 bytes | 148 | 263 | offset | 48.004 | 51.308 | 50.561 |
| `share` | 18,558 bytes | 160 | 257 | start | 53.372 | 48.597 | 49.023 |
| `share` | 18,558 bytes | 160 | 257 | offset | 55.275 | 47.532 | 50.714 |
| `share` | 18,558 bytes | 160 | 263 | start | 48.788 | 51.311 | 50.400 |
| `share` | 18,558 bytes | 160 | 263 | offset | 52.443 | 50.514 | 54.130 |
| `miss` | Uncapped | 136 | 257 | start | 45.870 | 50.891 | 53.114 |
| `miss` | Uncapped | 136 | 257 | offset | 46.962 | 60.705 | 46.523 |
| `miss` | Uncapped | 136 | 263 | start | 46.078 | 45.815 | 50.966 |
| `miss` | Uncapped | 136 | 263 | offset | 51.914 | 46.579 | 46.923 |
| `miss` | Uncapped | 148 | 257 | start | 54.271 | 46.647 | 45.462 |
| `miss` | Uncapped | 148 | 257 | offset | 47.096 | 48.771 | 48.519 |
| `miss` | Uncapped | 148 | 263 | start | 51.463 | 46.348 | 47.277 |
| `miss` | Uncapped | 148 | 263 | offset | 48.426 | 45.485 | 49.910 |
| `miss` | Uncapped | 160 | 257 | start | 49.736 | 46.119 | 59.068 |
| `miss` | Uncapped | 160 | 257 | offset | 51.067 | 50.120 | 47.077 |
| `miss` | Uncapped | 160 | 263 | start | 45.448 | 49.845 | 49.682 |
| `miss` | Uncapped | 160 | 263 | offset | 46.669 | 45.387 | 46.037 |
| `miss` | 12,378 bytes | 136 | 257 | start | 54.188 | 56.692 | 51.103 |
| `miss` | 12,378 bytes | 136 | 257 | offset | 52.126 | 57.066 | 51.886 |
| `miss` | 12,378 bytes | 136 | 263 | start | 51.201 | 51.901 | 58.489 |
| `miss` | 12,378 bytes | 136 | 263 | offset | 58.709 | 52.105 | 59.682 |
| `miss` | 12,378 bytes | 148 | 257 | start | 58.137 | 51.102 | 53.936 |
| `miss` | 12,378 bytes | 148 | 257 | offset | 52.143 | 55.766 | 56.743 |
| `miss` | 12,378 bytes | 148 | 263 | start | 57.467 | 56.407 | 53.013 |
| `miss` | 12,378 bytes | 148 | 263 | offset | 50.357 | 54.170 | 53.636 |
| `miss` | 12,378 bytes | 160 | 257 | start | 57.284 | 54.245 | 58.846 |
| `miss` | 12,378 bytes | 160 | 257 | offset | 57.459 | 55.416 | 53.695 |
| `miss` | 12,378 bytes | 160 | 263 | start | 50.548 | 53.546 | 51.645 |
| `miss` | 12,378 bytes | 160 | 263 | offset | 52.296 | 53.650 | 51.751 |
| `miss` | 18,558 bytes | 136 | 257 | start | 48.661 | 52.299 | 50.543 |
| `miss` | 18,558 bytes | 136 | 257 | offset | 52.457 | 49.191 | 48.354 |
| `miss` | 18,558 bytes | 136 | 263 | start | 50.037 | 56.647 | 55.453 |
| `miss` | 18,558 bytes | 136 | 263 | offset | 51.329 | 49.363 | 53.132 |
| `miss` | 18,558 bytes | 148 | 257 | start | 51.748 | 48.025 | 49.213 |
| `miss` | 18,558 bytes | 148 | 257 | offset | 49.033 | 52.708 | 54.021 |
| `miss` | 18,558 bytes | 148 | 263 | start | 53.964 | 47.917 | 52.426 |
| `miss` | 18,558 bytes | 148 | 263 | offset | 51.821 | 48.922 | 49.627 |
| `miss` | 18,558 bytes | 160 | 257 | start | 54.285 | 49.881 | 49.779 |
| `miss` | 18,558 bytes | 160 | 257 | offset | 50.461 | 50.007 | 49.302 |
| `miss` | 18,558 bytes | 160 | 263 | start | 48.852 | 50.604 | 49.377 |
| `miss` | 18,558 bytes | 160 | 263 | offset | 52.329 | 49.071 | 48.415 |

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Encoded fixtures were reused across read modes in each pass. Fresh processes varied library load order across passes. Passes a and b ran on CPU 1. Passes d and e ran on CPU 2. Passes c, f, and g ran on CPU 3. The five-vCPU host had a four-CPU cgroup budget, and the parallel exact suites initially shared CPU 0. Each pooled throughput ratio is the median of 21 baseline-to-candidate ratios from three seeds and seven matched passes. Timing includes opening the file, hashing, membership, reads, framing, and replay. GCC 14.2.0 and Python 3.12.14 ran on an x86-64 KVM guest with an Intel Xeon Platinum 8573C.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `1e10ad3` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, later-separator, overlapping-period, tied-later-window, masked-witness, misleading-first-witness, misleading-later-witness, unresolved-third-window, moving-witness, misleading-scan, short-window-majority, tied-eight-row, tied-ten-row, empty-eight-row, empty-ten-row, sole-rival ten-row, one- or two-vote eight-row deficit, and three-vote four-row sweep cases. The uncapped grid uses all earlier workloads.

| Family | Read mode | Clean row | First period | Changed-row pattern | #202, µs | Bounded overlap filter, µs | 61-bit ratio | 62-bit ratio | 63-bit ratio |
| --- | --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| `share` | Uncapped | 136 | 257 | start | 82.734–85.507 | 44.263–44.676 | 1.776× | 1.814× | 1.860× |
| `share` | Uncapped | 136 | 257 | offset | 83.586–85.584 | 45.015–45.509 | 1.787× | 1.822× | 1.792× |
| `share` | Uncapped | 136 | 263 | start | 82.986–84.505 | 43.867–45.021 | 1.780× | 1.843× | 1.848× |
| `share` | Uncapped | 136 | 263 | offset | 83.415–84.955 | 44.023–45.119 | 1.798× | 1.845× | 1.826× |
| `share` | Uncapped | 148 | 257 | start | 82.599–84.516 | 43.490–45.191 | 1.801× | 1.798× | 1.825× |
| `share` | Uncapped | 148 | 257 | offset | 83.477–86.999 | 44.580–45.729 | 1.837× | 1.837× | 1.824× |
| `share` | Uncapped | 148 | 263 | start | 85.280–86.108 | 44.121–44.481 | 1.827× | 1.857× | 1.811× |
| `share` | Uncapped | 148 | 263 | offset | 82.828–85.828 | 43.667–45.033 | 1.818× | 1.824× | 1.856× |
| `share` | Uncapped | 160 | 257 | start | 82.630–87.285 | 44.180–46.113 | 1.847× | 1.792× | 1.805× |
| `share` | Uncapped | 160 | 257 | offset | 82.413–86.292 | 44.849–45.965 | 1.796× | 1.806× | 1.872× |
| `share` | Uncapped | 160 | 263 | start | 83.360–83.966 | 44.061–45.626 | 1.857× | 1.733× | 1.793× |
| `share` | Uncapped | 160 | 263 | offset | 83.061–85.304 | 44.566–45.811 | 1.816× | 1.755× | 1.822× |
| `miss` | Uncapped | 136 | 257 | start | 82.676–85.481 | 44.841–46.518 | 1.810× | 1.785× | 1.706× |
| `miss` | Uncapped | 136 | 257 | offset | 83.545–85.156 | 45.282–47.361 | 1.791× | 1.757× | 1.774× |
| `miss` | Uncapped | 136 | 263 | start | 84.586–85.202 | 45.908–46.712 | 1.768× | 1.782× | 1.765× |
| `miss` | Uncapped | 136 | 263 | offset | 82.546–85.460 | 45.148–46.060 | 1.775× | 1.781× | 1.752× |
| `miss` | Uncapped | 148 | 257 | start | 81.264–85.127 | 45.006–46.899 | 1.752× | 1.802× | 1.763× |
| `miss` | Uncapped | 148 | 257 | offset | 83.169–85.613 | 46.565–48.512 | 1.794× | 1.758× | 1.771× |
| `miss` | Uncapped | 148 | 263 | start | 82.993–86.509 | 45.297–46.649 | 1.753× | 1.801× | 1.781× |
| `miss` | Uncapped | 148 | 263 | offset | 82.307–86.062 | 44.742–46.655 | 1.774× | 1.752× | 1.791× |
| `miss` | Uncapped | 160 | 257 | start | 83.779–85.153 | 45.050–47.160 | 1.733× | 1.736× | 1.803× |
| `miss` | Uncapped | 160 | 257 | offset | 81.349–85.026 | 45.015–46.181 | 1.787× | 1.780× | 1.770× |
| `miss` | Uncapped | 160 | 263 | start | 83.550–85.249 | 45.276–45.983 | 1.765× | 1.783× | 1.768× |
| `miss` | Uncapped | 160 | 263 | offset | 81.748–86.350 | 45.880–47.098 | 1.780× | 1.770× | 1.747× |
| `share` | 12,378 bytes | 136 | 257 | start | 92.314–93.580 | 37.271–37.554 | 2.411× | 2.305× | 2.424× |
| `share` | 12,378 bytes | 136 | 257 | offset | 91.871–94.619 | 37.092–37.471 | 2.377× | 2.337× | 2.445× |
| `share` | 12,378 bytes | 136 | 263 | start | 93.510–97.000 | 36.938–37.325 | 2.451× | 2.467× | 2.463× |
| `share` | 12,378 bytes | 136 | 263 | offset | 95.014–95.711 | 37.011–37.892 | 2.393× | 2.472× | 2.460× |
| `share` | 12,378 bytes | 148 | 257 | start | 93.259–93.749 | 37.000–37.525 | 2.443× | 2.381× | 2.477× |
| `share` | 12,378 bytes | 148 | 257 | offset | 90.131–95.827 | 36.889–38.289 | 2.416× | 2.365× | 2.406× |
| `share` | 12,378 bytes | 148 | 263 | start | 92.560–94.841 | 36.478–37.224 | 2.440× | 2.412× | 2.338× |
| `share` | 12,378 bytes | 148 | 263 | offset | 93.883–96.233 | 36.739–38.348 | 2.396× | 2.407× | 2.401× |
| `share` | 12,378 bytes | 160 | 257 | start | 93.795–94.661 | 37.495–38.336 | 2.354× | 2.335× | 2.383× |
| `share` | 12,378 bytes | 160 | 257 | offset | 90.849–94.823 | 37.173–37.461 | 2.423× | 2.345× | 2.362× |
| `share` | 12,378 bytes | 160 | 263 | start | 92.877–94.401 | 37.393–38.112 | 2.322× | 2.389× | 2.473× |
| `share` | 12,378 bytes | 160 | 263 | offset | 93.733–93.973 | 37.019–38.049 | 2.416× | 2.429× | 2.424× |
| `miss` | 12,378 bytes | 136 | 257 | start | 92.855–94.856 | 38.104–39.244 | 2.309× | 2.259× | 2.217× |
| `miss` | 12,378 bytes | 136 | 257 | offset | 92.998–94.545 | 38.225–39.588 | 2.366× | 2.297× | 2.319× |
| `miss` | 12,378 bytes | 136 | 263 | start | 92.659–94.819 | 37.683–38.136 | 2.367× | 2.337× | 2.309× |
| `miss` | 12,378 bytes | 136 | 263 | offset | 92.720–95.821 | 37.866–38.621 | 2.350× | 2.287× | 2.354× |
| `miss` | 12,378 bytes | 148 | 257 | start | 92.626–95.004 | 38.078–38.411 | 2.356× | 2.311× | 2.367× |
| `miss` | 12,378 bytes | 148 | 257 | offset | 93.187–95.533 | 38.381–38.628 | 2.348× | 2.327× | 2.301× |
| `miss` | 12,378 bytes | 148 | 263 | start | 92.749–95.179 | 37.999–38.529 | 2.342× | 2.362× | 2.330× |
| `miss` | 12,378 bytes | 148 | 263 | offset | 92.684–93.750 | 38.037–38.700 | 2.401× | 2.324× | 2.343× |
| `miss` | 12,378 bytes | 160 | 257 | start | 91.606–94.264 | 37.756–39.170 | 2.348× | 2.225× | 2.339× |
| `miss` | 12,378 bytes | 160 | 257 | offset | 90.587–95.548 | 38.490–39.417 | 2.324× | 2.287× | 2.279× |
| `miss` | 12,378 bytes | 160 | 263 | start | 92.342–95.387 | 38.447–38.904 | 2.292× | 2.402× | 2.301× |
| `miss` | 12,378 bytes | 160 | 263 | offset | 90.428–92.646 | 37.747–38.394 | 2.268× | 2.272× | 2.356× |
| `share` | 18,558 bytes | 136 | 257 | start | 88.032–89.203 | 37.552–38.453 | 2.201× | 2.236× | 2.246× |
| `share` | 18,558 bytes | 136 | 257 | offset | 87.615–89.440 | 37.463–37.943 | 2.259× | 2.168× | 2.244× |
| `share` | 18,558 bytes | 136 | 263 | start | 89.068–90.987 | 37.393–38.292 | 2.269× | 2.186× | 2.340× |
| `share` | 18,558 bytes | 136 | 263 | offset | 88.232–90.833 | 37.262–38.448 | 2.268× | 2.252× | 2.280× |
| `share` | 18,558 bytes | 148 | 257 | start | 88.240–89.177 | 37.555–38.283 | 2.274× | 2.192× | 2.294× |
| `share` | 18,558 bytes | 148 | 257 | offset | 87.854–89.234 | 37.820–38.213 | 2.211× | 2.204× | 2.256× |
| `share` | 18,558 bytes | 148 | 263 | start | 88.706–90.460 | 37.424–38.277 | 2.220× | 2.235× | 2.279× |
| `share` | 18,558 bytes | 148 | 263 | offset | 87.771–89.657 | 37.655–38.154 | 2.266× | 2.206× | 2.278× |
| `share` | 18,558 bytes | 160 | 257 | start | 86.797–89.453 | 36.289–37.983 | 2.288× | 2.219× | 2.222× |
| `share` | 18,558 bytes | 160 | 257 | offset | 87.746–88.620 | 37.625–37.978 | 2.302× | 2.173× | 2.193× |
| `share` | 18,558 bytes | 160 | 263 | start | 87.472–89.888 | 37.459–37.954 | 2.187× | 2.269× | 2.259× |
| `share` | 18,558 bytes | 160 | 263 | offset | 86.985–88.873 | 37.303–39.001 | 2.186× | 2.250× | 2.227× |
| `miss` | 18,558 bytes | 136 | 257 | start | 85.785–89.834 | 37.886–39.105 | 2.155× | 2.166× | 2.138× |
| `miss` | 18,558 bytes | 136 | 257 | offset | 87.592–89.468 | 38.316–39.267 | 2.214× | 2.181× | 2.152× |
| `miss` | 18,558 bytes | 136 | 263 | start | 87.513–89.994 | 38.354–38.587 | 2.205× | 2.231× | 2.175× |
| `miss` | 18,558 bytes | 136 | 263 | offset | 87.934–90.026 | 39.021–39.264 | 2.234× | 2.176× | 2.153× |
| `miss` | 18,558 bytes | 148 | 257 | start | 86.675–90.301 | 38.484–39.044 | 2.239× | 2.229× | 2.137× |
| `miss` | 18,558 bytes | 148 | 257 | offset | 88.934–91.035 | 38.356–40.592 | 2.174× | 2.154× | 2.185× |
| `miss` | 18,558 bytes | 148 | 263 | start | 87.754–88.497 | 38.452–38.769 | 2.232× | 2.187× | 2.196× |
| `miss` | 18,558 bytes | 148 | 263 | offset | 86.649–92.012 | 38.662–39.478 | 2.199× | 2.155× | 2.196× |
| `miss` | 18,558 bytes | 160 | 257 | start | 86.213–88.509 | 38.073–38.342 | 2.164× | 2.130× | 2.164× |
| `miss` | 18,558 bytes | 160 | 257 | offset | 86.935–91.644 | 38.894–39.943 | 2.165× | 2.097× | 2.124× |
| `miss` | 18,558 bytes | 160 | 263 | start | 86.686–89.254 | 38.094–38.971 | 2.237× | 2.153× | 2.165× |
| `miss` | 18,558 bytes | 160 | 263 | offset | 86.837–90.784 | 38.913–41.088 | 2.126× | 2.149× | 2.176× |

All 216 target cells reached **1.706–2.477×** pooled throughput. The lowest pooled control was 0.964×. The lowest individual control median was 0.630×. Of 15,393 individual control medians, 562 fell below 0.95×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #202 | Workload at the minimum |
| --- | ---: | ---: | --- |
| Uncapped | 879 | 0.964× | `alternating97-all-leading-periods-start`, 62 bits |
| 12,378 bytes | 660 | 0.967× | `reverse263-all-leading-periods-start`, 63 bits |
| 18,558 bytes | 660 | 0.968× | `full136263-all-leading-periods-start`, 63 bits |

## Selection and proof

A four-row window contributes −1 when only the rival matches, +1 when only the earlier nominee matches, and 0 when both or neither match. With a margin of −2, two windows match only the rival and the third contributes zero. The selector now uses the four-mismatch comparison for that margin as well as for the existing three-vote deficit. The earlier period replaces the rival only when its complete overlap alone fits. The comparison examines at most five suffixes and locates at most four differences per nominee.

The comparison nominates a period for the full proof. Both-fit controls omit four equality edges per stride from the two-stride row graph. Distinct valid rows on the graph's path components impose exactly the four mismatches. Both-fit and neither-fit controls keep the rival nomination. Corrupting both aligned copies of row 30 preserves the votes and the true overlap count while invalidating the seed. A second corruption changes a result at an existing suffix mismatch. The full verifier rejects both.

## Exact checks and limits

The full uncapped affine/UBSan suite and the four-cap focused checks passed. The targeted grid checked 5,184 stream decisions across all seeds and both fixture families. Instrumentation verified at most one proof attempt per refill, intact unread and retained bytes after rejection, both retained slots, and 24,720 staging bytes. The exact controls covered both overlap ties, false hints, shorter cycles, and partial body, header, and pipe input. The 6,597 prior timing-control combinations preserved results and probe counters, with zero visits to the new two-vote path. All 53 unit tests passed.

To reproduce the broad uncapped suite, run:

```sh
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py \
    --read-ahead --sanitize --checks-only
```

The ordinary `.text` sections were byte-identical across the matched builds. The cold period-selection section shrank by four bytes.

These timings cover synthetic 512-row records and the tested stream schedules and read caps.

## Next checkpoint

Test a single exclusive rival vote and two neutral four-row windows. Exercise both shared matches, both shared misses, and both mixed configurations. Verify the complete overlap counts and capture the independent baseline before changing selection.
