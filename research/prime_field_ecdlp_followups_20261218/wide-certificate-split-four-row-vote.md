# Exact retention when the four-row scan splits one vote each

The short scan has one exclusive vote for each period, and a third window contributes zero. In `splitmatch` the neutral window matches both nominees. In `splitmiss` it misses both. At the earlier nominee's winning window, put the valid change in the rival's aligned copy inside its four-row window. Because the two periods differ by six, this falls outside the earlier nominee's counted rows. The earlier witnesses and tied intervening windows remain fixed. The exact true overlap has four differences and the rival has more than four.

## Baseline and acceptance criteria

Verify all 3,456 generated records and independently measure the PR #204 baseline before changing selection. The 216 timing cells cover both neutral cases, all three scan locations, both period orders, both changed-row patterns, 61–63-bit fields, and read caps of 0, 12,378, and 18,558. Require at least 1.25× pooled throughput per target and 0.95× across prior controls. Preserve the full proof, one attempt per refill, both retained slots, and 24,720 staging bytes.

## Baseline observations

All 3,456 records matched the declared four-row split, earlier witnesses, tied intervening windows, and overlap counts. The two templates shared only the leading six-row motif. Every 16-record stream passed affine replay.

The instrumented PR #204 selector retained the rival nomination in all 864 direct probes. Each probe reached the three four-row windows and skipped both the extensions and the full-overlap comparison. The separately built PR #204 UBSan reader agreed with affine replay on 3,240 valid, malformed, and short-stream decisions across all three caps.

Build the final reader from PR #204 at `d9ddf96` separately with reciprocal division and membership, exceptional reciprocal checks, tangent caching, segment policy, streaming, and read-ahead. Use this branch's fixtures for all readers with seeds 133–135. Each timing cell is the median of the three seed medians, with 15 groups of eight decisions per method and alternating reader order. Timing used CPU 2, GCC 14.2.0, and Python 3.12.14 on an Intel Xeon Platinum 8573C.

The 216 cell medians ranged from 45.215 to 64.203 µs per 16-record stream.

| Family | Read cap | Clean row | First period | Changed-row pattern | 61 bits, µs | 62 bits, µs | 63 bits, µs |
| --- | --- | ---: | ---: | --- | ---: | ---: | ---: |
| `splitmatch` | Uncapped | 136 | 257 | start | 45.638 | 51.930 | 50.935 |
| `splitmatch` | Uncapped | 136 | 257 | offset | 48.421 | 56.525 | 47.234 |
| `splitmatch` | Uncapped | 136 | 263 | start | 47.240 | 50.754 | 55.492 |
| `splitmatch` | Uncapped | 136 | 263 | offset | 49.196 | 47.320 | 48.700 |
| `splitmatch` | Uncapped | 148 | 257 | start | 47.028 | 48.329 | 48.811 |
| `splitmatch` | Uncapped | 148 | 257 | offset | 54.317 | 48.648 | 50.668 |
| `splitmatch` | Uncapped | 148 | 263 | start | 46.363 | 47.902 | 47.260 |
| `splitmatch` | Uncapped | 148 | 263 | offset | 46.191 | 47.714 | 48.436 |
| `splitmatch` | Uncapped | 160 | 257 | start | 53.824 | 45.787 | 47.752 |
| `splitmatch` | Uncapped | 160 | 257 | offset | 46.738 | 47.195 | 47.450 |
| `splitmatch` | Uncapped | 160 | 263 | start | 48.936 | 56.360 | 47.754 |
| `splitmatch` | Uncapped | 160 | 263 | offset | 49.418 | 45.215 | 52.037 |
| `splitmatch` | 12,378 bytes | 136 | 257 | start | 51.898 | 54.056 | 55.828 |
| `splitmatch` | 12,378 bytes | 136 | 257 | offset | 51.532 | 58.855 | 53.569 |
| `splitmatch` | 12,378 bytes | 136 | 263 | start | 60.968 | 51.157 | 58.795 |
| `splitmatch` | 12,378 bytes | 136 | 263 | offset | 52.393 | 51.741 | 59.288 |
| `splitmatch` | 12,378 bytes | 148 | 257 | start | 51.737 | 56.943 | 53.386 |
| `splitmatch` | 12,378 bytes | 148 | 257 | offset | 59.909 | 57.334 | 55.500 |
| `splitmatch` | 12,378 bytes | 148 | 263 | start | 55.319 | 52.383 | 52.733 |
| `splitmatch` | 12,378 bytes | 148 | 263 | offset | 52.303 | 52.531 | 53.201 |
| `splitmatch` | 12,378 bytes | 160 | 257 | start | 51.377 | 51.612 | 53.198 |
| `splitmatch` | 12,378 bytes | 160 | 257 | offset | 52.293 | 56.985 | 51.617 |
| `splitmatch` | 12,378 bytes | 160 | 263 | start | 55.154 | 57.100 | 55.447 |
| `splitmatch` | 12,378 bytes | 160 | 263 | offset | 61.536 | 50.880 | 59.339 |
| `splitmatch` | 18,558 bytes | 136 | 257 | start | 51.867 | 48.488 | 51.184 |
| `splitmatch` | 18,558 bytes | 136 | 257 | offset | 48.812 | 51.124 | 51.944 |
| `splitmatch` | 18,558 bytes | 136 | 263 | start | 49.301 | 48.976 | 54.570 |
| `splitmatch` | 18,558 bytes | 136 | 263 | offset | 49.373 | 53.443 | 49.179 |
| `splitmatch` | 18,558 bytes | 148 | 257 | start | 53.793 | 48.792 | 49.041 |
| `splitmatch` | 18,558 bytes | 148 | 257 | offset | 54.020 | 52.871 | 51.060 |
| `splitmatch` | 18,558 bytes | 148 | 263 | start | 49.640 | 48.379 | 49.270 |
| `splitmatch` | 18,558 bytes | 148 | 263 | offset | 50.404 | 49.337 | 50.306 |
| `splitmatch` | 18,558 bytes | 160 | 257 | start | 52.661 | 48.197 | 49.423 |
| `splitmatch` | 18,558 bytes | 160 | 257 | offset | 47.733 | 48.227 | 49.948 |
| `splitmatch` | 18,558 bytes | 160 | 263 | start | 50.149 | 53.837 | 57.100 |
| `splitmatch` | 18,558 bytes | 160 | 263 | offset | 64.203 | 47.873 | 55.019 |
| `splitmiss` | Uncapped | 136 | 257 | start | 46.011 | 48.471 | 49.507 |
| `splitmiss` | Uncapped | 136 | 257 | offset | 47.697 | 54.102 | 49.997 |
| `splitmiss` | Uncapped | 136 | 263 | start | 53.573 | 46.317 | 55.460 |
| `splitmiss` | Uncapped | 136 | 263 | offset | 46.179 | 53.607 | 46.354 |
| `splitmiss` | Uncapped | 148 | 257 | start | 52.270 | 50.539 | 46.522 |
| `splitmiss` | Uncapped | 148 | 257 | offset | 56.386 | 48.212 | 54.859 |
| `splitmiss` | Uncapped | 148 | 263 | start | 45.783 | 45.866 | 46.198 |
| `splitmiss` | Uncapped | 148 | 263 | offset | 53.828 | 49.848 | 53.298 |
| `splitmiss` | Uncapped | 160 | 257 | start | 55.000 | 47.824 | 51.832 |
| `splitmiss` | Uncapped | 160 | 257 | offset | 46.119 | 46.684 | 47.102 |
| `splitmiss` | Uncapped | 160 | 263 | start | 49.872 | 53.852 | 54.537 |
| `splitmiss` | Uncapped | 160 | 263 | offset | 54.760 | 45.969 | 49.167 |
| `splitmiss` | 12,378 bytes | 136 | 257 | start | 51.721 | 52.500 | 51.629 |
| `splitmiss` | 12,378 bytes | 136 | 257 | offset | 54.251 | 58.734 | 53.973 |
| `splitmiss` | 12,378 bytes | 136 | 263 | start | 55.599 | 52.052 | 56.983 |
| `splitmiss` | 12,378 bytes | 136 | 263 | offset | 50.509 | 55.586 | 60.031 |
| `splitmiss` | 12,378 bytes | 148 | 257 | start | 58.183 | 50.789 | 57.326 |
| `splitmiss` | 12,378 bytes | 148 | 257 | offset | 54.875 | 50.761 | 52.023 |
| `splitmiss` | 12,378 bytes | 148 | 263 | start | 53.221 | 50.645 | 51.814 |
| `splitmiss` | 12,378 bytes | 148 | 263 | offset | 52.333 | 54.540 | 59.627 |
| `splitmiss` | 12,378 bytes | 160 | 257 | start | 54.995 | 49.946 | 53.677 |
| `splitmiss` | 12,378 bytes | 160 | 257 | offset | 51.656 | 51.007 | 49.927 |
| `splitmiss` | 12,378 bytes | 160 | 263 | start | 52.123 | 52.239 | 57.360 |
| `splitmiss` | 12,378 bytes | 160 | 263 | offset | 57.743 | 50.623 | 60.514 |
| `splitmiss` | 18,558 bytes | 136 | 257 | start | 49.408 | 49.464 | 49.733 |
| `splitmiss` | 18,558 bytes | 136 | 257 | offset | 56.041 | 51.334 | 49.602 |
| `splitmiss` | 18,558 bytes | 136 | 263 | start | 50.063 | 51.639 | 51.520 |
| `splitmiss` | 18,558 bytes | 136 | 263 | offset | 48.608 | 55.469 | 49.859 |
| `splitmiss` | 18,558 bytes | 148 | 257 | start | 53.926 | 53.468 | 51.455 |
| `splitmiss` | 18,558 bytes | 148 | 257 | offset | 48.632 | 50.693 | 55.015 |
| `splitmiss` | 18,558 bytes | 148 | 263 | start | 48.954 | 57.487 | 48.672 |
| `splitmiss` | 18,558 bytes | 148 | 263 | offset | 49.575 | 51.543 | 54.355 |
| `splitmiss` | 18,558 bytes | 160 | 257 | start | 59.736 | 48.465 | 50.860 |
| `splitmiss` | 18,558 bytes | 160 | 257 | offset | 49.450 | 51.549 | 49.794 |
| `splitmiss` | 18,558 bytes | 160 | 263 | start | 48.607 | 52.883 | 49.084 |
| `splitmiss` | 18,558 bytes | 160 | 263 | offset | 57.282 | 49.252 | 55.685 |

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Encoded fixtures were reused across read modes in each pass. Fresh processes varied library load order across passes. Passes a and b ran on CPU 1. Passes d and e ran on CPU 2. Passes c, f, and g ran on CPU 3. The five-vCPU host had a four-CPU cgroup budget, and the parallel exact suites initially shared CPU 0. The pooled ratio is the median of the baseline-to-candidate ratios across three seeds and all complete passes for that cap. Timing includes opening the file, hashing, membership, reads, framing, and replay. GCC 14.2.0 and Python 3.12.14 ran on an x86-64 KVM guest with an Intel Xeon Platinum 8573C.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `d9ddf96` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, later-separator, overlapping-period, tied-later-window, masked-witness, misleading-first-witness, misleading-later-witness, unresolved-third-window, moving-witness, misleading-scan, short-window-majority, tied-eight-row, tied-ten-row, empty-eight-row, empty-ten-row, sole-rival ten-row, one- or two-vote eight-row deficit, and the one-, two-, and three-vote four-row deficit cases. The uncapped grid uses all earlier workloads.

| Family | Read mode | Clean row | First period | Changed-row pattern | #204, µs | Bounded overlap filter, µs | 61-bit ratio | 62-bit ratio | 63-bit ratio |
| --- | --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| `splitmatch` | Uncapped | 136 | 257 | start | 87.076–90.448 | 46.701–48.184 | 1.836× | 1.852× | 1.859× |
| `splitmatch` | Uncapped | 136 | 257 | offset | 87.238–90.425 | 46.605–48.364 | 1.901× | 1.852× | 1.869× |
| `splitmatch` | Uncapped | 136 | 263 | start | 88.592–92.121 | 47.555–49.163 | 1.900× | 1.862× | 1.863× |
| `splitmatch` | Uncapped | 136 | 263 | offset | 88.309–89.931 | 47.397–48.000 | 1.863× | 1.871× | 1.870× |
| `splitmatch` | Uncapped | 148 | 257 | start | 88.233–90.223 | 46.479–48.299 | 1.871× | 1.879× | 1.835× |
| `splitmatch` | Uncapped | 148 | 257 | offset | 87.530–91.268 | 46.919–48.210 | 1.821× | 1.832× | 1.873× |
| `splitmatch` | Uncapped | 148 | 263 | start | 89.279–90.393 | 47.803–48.294 | 1.856× | 1.868× | 1.882× |
| `splitmatch` | Uncapped | 148 | 263 | offset | 88.706–90.748 | 47.213–47.801 | 1.862× | 1.819× | 1.850× |
| `splitmatch` | Uncapped | 160 | 257 | start | 87.215–90.803 | 46.689–48.180 | 1.867× | 1.822× | 1.852× |
| `splitmatch` | Uncapped | 160 | 257 | offset | 87.538–91.011 | 46.115–48.115 | 1.892× | 1.850× | 1.845× |
| `splitmatch` | Uncapped | 160 | 263 | start | 88.689–90.890 | 47.581–49.739 | 1.851× | 1.836× | 1.828× |
| `splitmatch` | Uncapped | 160 | 263 | offset | 88.474–90.122 | 47.504–48.978 | 1.817× | 1.835× | 1.839× |
| `splitmiss` | Uncapped | 136 | 257 | start | 87.960–89.558 | 47.643–49.368 | 1.828× | 1.807× | 1.824× |
| `splitmiss` | Uncapped | 136 | 257 | offset | 87.567–89.165 | 47.769–48.998 | 1.821× | 1.847× | 1.793× |
| `splitmiss` | Uncapped | 136 | 263 | start | 87.425–90.398 | 47.711–49.523 | 1.839× | 1.825× | 1.854× |
| `splitmiss` | Uncapped | 136 | 263 | offset | 88.613–90.284 | 48.942–49.772 | 1.816× | 1.791× | 1.810× |
| `splitmiss` | Uncapped | 148 | 257 | start | 89.076–89.915 | 48.456–49.900 | 1.814× | 1.810× | 1.814× |
| `splitmiss` | Uncapped | 148 | 257 | offset | 86.542–89.730 | 48.008–49.154 | 1.827× | 1.794× | 1.825× |
| `splitmiss` | Uncapped | 148 | 263 | start | 89.221–89.728 | 48.178–48.803 | 1.815× | 1.842× | 1.830× |
| `splitmiss` | Uncapped | 148 | 263 | offset | 87.869–88.889 | 48.615–49.757 | 1.831× | 1.803× | 1.770× |
| `splitmiss` | Uncapped | 160 | 257 | start | 87.445–90.823 | 48.545–49.547 | 1.803× | 1.780× | 1.812× |
| `splitmiss` | Uncapped | 160 | 257 | offset | 86.617–88.642 | 47.696–48.243 | 1.841× | 1.754× | 1.810× |
| `splitmiss` | Uncapped | 160 | 263 | start | 87.072–90.328 | 48.582–49.046 | 1.810× | 1.814× | 1.829× |
| `splitmiss` | Uncapped | 160 | 263 | offset | 88.838–92.496 | 48.718–49.302 | 1.835× | 1.836× | 1.824× |
| `splitmatch` | 12,378 bytes | 136 | 257 | start | 98.528–98.855 | 38.983–39.544 | 2.510× | 2.492× | 2.479× |
| `splitmatch` | 12,378 bytes | 136 | 257 | offset | 98.840–102.016 | 38.989–40.630 | 2.513× | 2.497× | 2.463× |
| `splitmatch` | 12,378 bytes | 136 | 263 | start | 99.682–100.157 | 39.308–40.556 | 2.471× | 2.455× | 2.452× |
| `splitmatch` | 12,378 bytes | 136 | 263 | offset | 100.693–102.287 | 39.673–40.436 | 2.470× | 2.471× | 2.519× |
| `splitmatch` | 12,378 bytes | 148 | 257 | start | 98.671–99.375 | 38.667–40.740 | 2.516× | 2.423× | 2.505× |
| `splitmatch` | 12,378 bytes | 148 | 257 | offset | 99.267–100.660 | 39.635–40.161 | 2.483× | 2.433× | 2.475× |
| `splitmatch` | 12,378 bytes | 148 | 263 | start | 99.118–100.995 | 39.376–40.568 | 2.463× | 2.483× | 2.512× |
| `splitmatch` | 12,378 bytes | 148 | 263 | offset | 99.422–101.828 | 39.940–40.352 | 2.523× | 2.489× | 2.468× |
| `splitmatch` | 12,378 bytes | 160 | 257 | start | 98.516–100.675 | 39.392–40.388 | 2.491× | 2.392× | 2.450× |
| `splitmatch` | 12,378 bytes | 160 | 257 | offset | 96.646–102.632 | 39.368–40.522 | 2.493× | 2.458× | 2.479× |
| `splitmatch` | 12,378 bytes | 160 | 263 | start | 99.100–102.536 | 38.836–40.964 | 2.461× | 2.459× | 2.489× |
| `splitmatch` | 12,378 bytes | 160 | 263 | offset | 97.005–99.897 | 38.789–39.772 | 2.472× | 2.477× | 2.519× |
| `splitmiss` | 12,378 bytes | 136 | 257 | start | 97.512–98.452 | 40.455–41.583 | 2.431× | 2.332× | 2.384× |
| `splitmiss` | 12,378 bytes | 136 | 257 | offset | 98.312–100.289 | 40.824–41.618 | 2.414× | 2.332× | 2.446× |
| `splitmiss` | 12,378 bytes | 136 | 263 | start | 99.878–101.473 | 41.600–41.914 | 2.368× | 2.379× | 2.452× |
| `splitmiss` | 12,378 bytes | 136 | 263 | offset | 100.135–101.083 | 41.172–41.635 | 2.392× | 2.344× | 2.429× |
| `splitmiss` | 12,378 bytes | 148 | 257 | start | 98.523–98.998 | 40.552–42.350 | 2.431× | 2.317× | 2.425× |
| `splitmiss` | 12,378 bytes | 148 | 257 | offset | 99.796–100.232 | 40.304–41.419 | 2.404× | 2.432× | 2.375× |
| `splitmiss` | 12,378 bytes | 148 | 263 | start | 98.445–99.695 | 40.371–41.389 | 2.458× | 2.387× | 2.405× |
| `splitmiss` | 12,378 bytes | 148 | 263 | offset | 98.413–99.090 | 41.062–41.913 | 2.340× | 2.419× | 2.381× |
| `splitmiss` | 12,378 bytes | 160 | 257 | start | 99.061–100.375 | 40.565–41.845 | 2.471× | 2.313× | 2.424× |
| `splitmiss` | 12,378 bytes | 160 | 257 | offset | 97.695–102.290 | 41.077–41.883 | 2.408× | 2.383× | 2.348× |
| `splitmiss` | 12,378 bytes | 160 | 263 | start | 98.136–100.282 | 41.082–42.103 | 2.374× | 2.379× | 2.406× |
| `splitmiss` | 12,378 bytes | 160 | 263 | offset | 98.447–100.622 | 40.693–41.805 | 2.433× | 2.387× | 2.441× |
| `splitmatch` | 18,558 bytes | 136 | 257 | start | 94.639–95.468 | 40.769–41.365 | 2.293× | 2.332× | 2.316× |
| `splitmatch` | 18,558 bytes | 136 | 257 | offset | 95.570–97.788 | 41.209–42.803 | 2.279× | 2.299× | 2.332× |
| `splitmatch` | 18,558 bytes | 136 | 263 | start | 94.953–96.589 | 39.829–41.482 | 2.327× | 2.317× | 2.314× |
| `splitmatch` | 18,558 bytes | 136 | 263 | offset | 93.195–96.593 | 39.984–41.004 | 2.296× | 2.310× | 2.345× |
| `splitmatch` | 18,558 bytes | 148 | 257 | start | 93.538–99.737 | 40.511–41.540 | 2.335× | 2.275× | 2.292× |
| `splitmatch` | 18,558 bytes | 148 | 257 | offset | 94.121–98.730 | 39.935–41.536 | 2.343× | 2.318× | 2.281× |
| `splitmatch` | 18,558 bytes | 148 | 263 | start | 94.139–96.678 | 40.367–41.439 | 2.359× | 2.315× | 2.335× |
| `splitmatch` | 18,558 bytes | 148 | 263 | offset | 94.065–95.967 | 40.645–41.441 | 2.333× | 2.292× | 2.348× |
| `splitmatch` | 18,558 bytes | 160 | 257 | start | 93.328–96.085 | 40.608–41.536 | 2.282× | 2.251× | 2.321× |
| `splitmatch` | 18,558 bytes | 160 | 257 | offset | 93.393–96.832 | 39.648–41.023 | 2.382× | 2.270× | 2.397× |
| `splitmatch` | 18,558 bytes | 160 | 263 | start | 92.613–98.272 | 40.468–41.313 | 2.260× | 2.294× | 2.378× |
| `splitmatch` | 18,558 bytes | 160 | 263 | offset | 95.227–96.893 | 40.707–41.019 | 2.328× | 2.397× | 2.368× |
| `splitmiss` | 18,558 bytes | 136 | 257 | start | 94.444–96.354 | 41.445–41.954 | 2.263× | 2.259× | 2.236× |
| `splitmiss` | 18,558 bytes | 136 | 257 | offset | 94.837–96.783 | 41.885–42.841 | 2.220× | 2.226× | 2.262× |
| `splitmiss` | 18,558 bytes | 136 | 263 | start | 94.273–97.322 | 41.437–43.108 | 2.233× | 2.210× | 2.236× |
| `splitmiss` | 18,558 bytes | 136 | 263 | offset | 95.500–97.626 | 41.305–43.007 | 2.275× | 2.287× | 2.283× |
| `splitmiss` | 18,558 bytes | 148 | 257 | start | 94.007–95.397 | 41.882–41.931 | 2.229× | 2.225× | 2.288× |
| `splitmiss` | 18,558 bytes | 148 | 257 | offset | 94.455–96.426 | 41.525–42.840 | 2.262× | 2.218× | 2.278× |
| `splitmiss` | 18,558 bytes | 148 | 263 | start | 94.313–99.299 | 42.068–43.548 | 2.224× | 2.227× | 2.283× |
| `splitmiss` | 18,558 bytes | 148 | 263 | offset | 93.898–97.728 | 40.917–42.448 | 2.253× | 2.278× | 2.277× |
| `splitmiss` | 18,558 bytes | 160 | 257 | start | 92.925–96.832 | 41.140–42.848 | 2.245× | 2.209× | 2.276× |
| `splitmiss` | 18,558 bytes | 160 | 257 | offset | 92.972–95.987 | 42.051–43.140 | 2.266× | 2.179× | 2.256× |
| `splitmiss` | 18,558 bytes | 160 | 263 | start | 95.816–96.312 | 41.913–42.486 | 2.239× | 2.240× | 2.274× |
| `splitmiss` | 18,558 bytes | 160 | 263 | offset | 93.398–97.134 | 41.805–42.952 | 2.218× | 2.199× | 2.274× |

All 216 target cells reached **1.754–2.523×** pooled throughput. The lowest pooled control was 0.953×. The lowest individual control median was 0.848×. Of 19,929 individual control medians, 915 fell below 0.95×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #204 | Workload at the minimum |
| --- | ---: | ---: | --- |
| Uncapped | 1095 | 0.964× | `clean148263-all-leading-periods-offset`, 63 bits |
| 12,378 bytes | 876 | 0.966× | `absent160263-all-leading-periods-start`, 63 bits |
| 18,558 bytes | 876 | 0.953× | `wide148257-all-leading-periods-offset`, 63 bits |

## Selection and exact replay

Each exclusive window contributes one vote to its matching period. If the margin is zero and exactly two windows vote exclusively, each nominee has one vote. The third window contributes zero whether both periods match there or both miss. The selector uses the existing full-overlap comparison against the four-mismatch bound for this split. It replaces the rival only if the earlier period alone fits. The rival remains nominated when both periods fit or both exceed the bound.

The selected period still goes through exact seed and changed-row verification. Distinct records of the same template differed from an earlier stored seed at four replay rows in `splitmatch` and five in `splitmiss`. The current six-row budget for aligned long-period retained replay covers both cases. The initial proof keeps the four-row bound.

## Verification and limits

The full uncapped UBSan suite and the four-cap focused UBSan suite passed at all three field widths. The target grid verified 5,184 decisions across all seeds and four read caps, including 37-byte reads. The instrumented checks preserved the prior nomination when both filters fit or both exceeded the bound. They exercised malformed seed and changed rows, shorter recurrences, rejected hints, one proof attempt per refill, both retained slots, and 24,720 staging bytes. Partial pipes passed, and overlapping unread bytes were observed in the uncapped and 18,558-byte streams.

All 8,541 prior control decisions and recorded path counters matched PR #204. None took the split-vote branch. All 53 unit tests passed.

To reproduce the full uncapped exact suite, run:

```sh
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py \
    --read-ahead --sanitize --checks-only
```

The timings apply to these synthetic 512-row records, period schedules, field widths, and read boundaries.

## Next checkpoint

Test the eight combinations of shared matches and shared misses when all three four-row windows are neutral. Preserve the earlier witnesses, the intervening ties, and the exact four-mismatch overlap. Verify 4,608 synthetic records and measure 288 baseline timing cells before changing selection. A shared miss can add one replay difference relative to a retained seed. Check the three-miss case explicitly against the current six-row retained replay bound.
