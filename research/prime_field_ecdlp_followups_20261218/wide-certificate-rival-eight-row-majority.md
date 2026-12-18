# Exact retention when the rival wins the eight-row vote

The four-row comparison splits one-to-two between the earlier witness and the rival. This experiment extends the three windows to eight rows and tests two ways the rival wins. In `lose`, the true vote becomes a mismatch at `clean + 4` and only the last rival window survives. In `dual`, the earlier window survives and both rival windows survive. The complete true overlap has four differences and the rival has more than four.

For `dual`, each copied eight-row window uses a six-row recurrence, the difference of the two periods. Adjacent copy intervals with the same difference combine into one interval. Include the earlier tied witness at row 171 in this construction to preserve its four-row agreement at both periods. The valid changes at offsets 2 or 3 of each decoy fit outside the rival's compared rows once the six-row displacement is applied.

## Baseline and acceptance criteria

Predeclare 216 timing cells across both families, clean rows 136, 148, and 160, both period orders, both changed-row patterns, 61–63-bit fields, and uncapped, 12,378-byte, and 18,558-byte reads. Use 16-record schedules with disjoint tails. Check all 3,456 generated records across seeds 133–135. Capture an independent PR #199 baseline before modifying the verifier.

Require at least 1.25× pooled throughput per target and a 0.95× floor on prior pooled controls. Verify the existing full proof, one proof attempt per refill, and the 24,720-byte staging array. Exercise failed hints, both overlap ties, invalid seed and changed rows, shorter recurrences, overlapping unread bytes, and partial input.

## Baseline observations

All 3,456 records matched the declared vote margins, the earlier witnesses, and the exact overlap counts. The two templates in each stream shared only the six-row leading motif. The instrumented PR #199 selector chose the rival just after the eight-row comparison in all 864 direct probes. The ten-row comparison and full-overlap filter were bypassed on these paths.

Affine replay and the independent UBSan reader agreed at all three caps on valid streams, an invalid seed result, a shorter first record, a partial final header, and a partial final body.

Build the PR #199 sources at `dff1d6f` separately. Use the last reader returned by `compile_checks` with reciprocal division and membership, exceptional reciprocal checks, tangent caching, segment policy, streaming, and read-ahead. Encode this branch's fixtures once per seed, and pass the same file to each reader with caps 0, 12,378, and 18,558. Use the existing `measure` function with its 15 groups of eight decisions and rotating method order. Each cell shows the median of the three seed medians. Timing ran on CPU 2 with GCC 14.2.0 and Python 3.12.14 on an Intel Xeon Platinum 8573C.

The 216 baseline cell medians ranged from 46.750 to 81.427 µs per 16-record stream.

| Family | Read cap | Clean row | First period | Changed-row pattern | 61 bits, µs | 62 bits, µs | 63 bits, µs |
| --- | --- | ---: | ---: | --- | ---: | ---: | ---: |
| `lose` | Uncapped | 136 | 257 | start | 50.262 | 47.879 | 47.962 |
| `lose` | Uncapped | 136 | 257 | offset | 53.467 | 46.831 | 50.312 |
| `lose` | Uncapped | 136 | 263 | start | 48.819 | 49.491 | 47.361 |
| `lose` | Uncapped | 136 | 263 | offset | 47.709 | 49.623 | 47.024 |
| `lose` | Uncapped | 148 | 257 | start | 47.996 | 47.369 | 47.916 |
| `lose` | Uncapped | 148 | 257 | offset | 49.304 | 49.097 | 48.531 |
| `lose` | Uncapped | 148 | 263 | start | 49.273 | 47.736 | 53.300 |
| `lose` | Uncapped | 148 | 263 | offset | 48.518 | 49.851 | 50.059 |
| `lose` | Uncapped | 160 | 257 | start | 51.058 | 46.750 | 53.197 |
| `lose` | Uncapped | 160 | 257 | offset | 53.115 | 47.245 | 47.856 |
| `lose` | Uncapped | 160 | 263 | start | 47.503 | 48.594 | 47.409 |
| `lose` | Uncapped | 160 | 263 | offset | 53.420 | 50.666 | 48.374 |
| `lose` | 12,378 bytes | 136 | 257 | start | 58.142 | 56.497 | 55.592 |
| `lose` | 12,378 bytes | 136 | 257 | offset | 60.551 | 54.890 | 59.479 |
| `lose` | 12,378 bytes | 136 | 263 | start | 54.018 | 56.646 | 53.763 |
| `lose` | 12,378 bytes | 136 | 263 | offset | 53.112 | 52.533 | 52.655 |
| `lose` | 12,378 bytes | 148 | 257 | start | 53.599 | 51.189 | 54.010 |
| `lose` | 12,378 bytes | 148 | 257 | offset | 53.468 | 54.347 | 53.308 |
| `lose` | 12,378 bytes | 148 | 263 | start | 55.470 | 53.076 | 61.038 |
| `lose` | 12,378 bytes | 148 | 263 | offset | 52.733 | 58.471 | 59.129 |
| `lose` | 12,378 bytes | 160 | 257 | start | 58.349 | 51.952 | 55.435 |
| `lose` | 12,378 bytes | 160 | 257 | offset | 53.669 | 52.123 | 53.744 |
| `lose` | 12,378 bytes | 160 | 263 | start | 53.414 | 54.204 | 53.093 |
| `lose` | 12,378 bytes | 160 | 263 | offset | 55.518 | 54.846 | 52.717 |
| `lose` | 18,558 bytes | 136 | 257 | start | 60.139 | 50.459 | 52.414 |
| `lose` | 18,558 bytes | 136 | 257 | offset | 51.861 | 50.778 | 55.026 |
| `lose` | 18,558 bytes | 136 | 263 | start | 50.967 | 51.953 | 50.950 |
| `lose` | 18,558 bytes | 136 | 263 | offset | 51.291 | 50.754 | 49.974 |
| `lose` | 18,558 bytes | 148 | 257 | start | 50.515 | 50.305 | 51.827 |
| `lose` | 18,558 bytes | 148 | 257 | offset | 50.785 | 52.715 | 50.841 |
| `lose` | 18,558 bytes | 148 | 263 | start | 56.841 | 52.150 | 52.695 |
| `lose` | 18,558 bytes | 148 | 263 | offset | 51.291 | 50.949 | 54.759 |
| `lose` | 18,558 bytes | 160 | 257 | start | 52.870 | 49.071 | 51.048 |
| `lose` | 18,558 bytes | 160 | 257 | offset | 52.603 | 50.501 | 51.047 |
| `lose` | 18,558 bytes | 160 | 263 | start | 50.590 | 51.300 | 49.705 |
| `lose` | 18,558 bytes | 160 | 263 | offset | 51.152 | 52.869 | 50.758 |
| `dual` | Uncapped | 136 | 257 | start | 59.483 | 61.962 | 65.096 |
| `dual` | Uncapped | 136 | 257 | offset | 71.549 | 68.962 | 60.062 |
| `dual` | Uncapped | 136 | 263 | start | 62.696 | 60.393 | 68.094 |
| `dual` | Uncapped | 136 | 263 | offset | 63.204 | 61.922 | 63.140 |
| `dual` | Uncapped | 148 | 257 | start | 62.650 | 67.243 | 60.140 |
| `dual` | Uncapped | 148 | 257 | offset | 66.354 | 59.589 | 66.518 |
| `dual` | Uncapped | 148 | 263 | start | 61.869 | 65.074 | 59.983 |
| `dual` | Uncapped | 148 | 263 | offset | 61.086 | 60.019 | 60.643 |
| `dual` | Uncapped | 160 | 257 | start | 61.389 | 62.558 | 63.458 |
| `dual` | Uncapped | 160 | 257 | offset | 60.809 | 68.369 | 59.741 |
| `dual` | Uncapped | 160 | 263 | start | 71.313 | 64.483 | 64.201 |
| `dual` | Uncapped | 160 | 263 | offset | 62.630 | 59.716 | 65.992 |
| `dual` | 12,378 bytes | 136 | 257 | start | 66.619 | 69.616 | 66.627 |
| `dual` | 12,378 bytes | 136 | 257 | offset | 68.373 | 68.326 | 66.664 |
| `dual` | 12,378 bytes | 136 | 263 | start | 68.392 | 66.931 | 72.219 |
| `dual` | 12,378 bytes | 136 | 263 | offset | 67.987 | 72.342 | 75.294 |
| `dual` | 12,378 bytes | 148 | 257 | start | 67.702 | 81.427 | 69.682 |
| `dual` | 12,378 bytes | 148 | 257 | offset | 76.552 | 66.440 | 76.447 |
| `dual` | 12,378 bytes | 148 | 263 | start | 66.341 | 66.933 | 67.397 |
| `dual` | 12,378 bytes | 148 | 263 | offset | 70.064 | 68.477 | 71.095 |
| `dual` | 12,378 bytes | 160 | 257 | start | 69.995 | 65.970 | 67.650 |
| `dual` | 12,378 bytes | 160 | 257 | offset | 65.835 | 72.096 | 66.383 |
| `dual` | 12,378 bytes | 160 | 263 | start | 77.701 | 70.571 | 71.267 |
| `dual` | 12,378 bytes | 160 | 263 | offset | 68.218 | 67.280 | 71.405 |
| `dual` | 18,558 bytes | 136 | 257 | start | 64.306 | 65.081 | 66.236 |
| `dual` | 18,558 bytes | 136 | 257 | offset | 69.593 | 66.759 | 70.784 |
| `dual` | 18,558 bytes | 136 | 263 | start | 66.172 | 63.968 | 74.210 |
| `dual` | 18,558 bytes | 136 | 263 | offset | 63.772 | 66.583 | 68.797 |
| `dual` | 18,558 bytes | 148 | 257 | start | 70.470 | 72.670 | 65.482 |
| `dual` | 18,558 bytes | 148 | 257 | offset | 65.776 | 65.709 | 63.652 |
| `dual` | 18,558 bytes | 148 | 263 | start | 64.074 | 70.594 | 64.536 |
| `dual` | 18,558 bytes | 148 | 263 | offset | 69.837 | 65.187 | 69.497 |
| `dual` | 18,558 bytes | 160 | 257 | start | 65.193 | 65.211 | 67.505 |
| `dual` | 18,558 bytes | 160 | 257 | offset | 63.971 | 75.758 | 64.680 |
| `dual` | 18,558 bytes | 160 | 263 | start | 80.049 | 65.422 | 68.797 |
| `dual` | 18,558 bytes | 160 | 263 | offset | 66.976 | 64.902 | 67.244 |

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Encoded fixtures were reused across read modes in each pass. Fresh processes varied library load order across passes. Passes a, b, and c ran on CPU 2. Passes d and e ran on CPU 1. The five-vCPU host had a four-CPU cgroup budget. Parallel UBSan suites shared CPUs 0 and 3. The expanded pool includes two further complete sweeps, f on CPU 1 and g on CPU 3. The 12,378 bytes pool adds two complete cap-specific passes on CPUs 1 and 2, with all previous results included. The pooled ratio is the median of the baseline-to-candidate ratios across three seeds and all complete passes for that cap. Each uncapped and 18,558-byte cell has 21 paired ratios, and each 12,378-byte cell has 27. Timing includes opening the file, hashing, membership, reads, framing, and replay. GCC 14.2.0 and Python 3.12.14 ran on an x86-64 KVM guest with an Intel Xeon Platinum 8573C.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `dff1d6f` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, later-separator, overlapping-period, tied-later-window, masked-witness, misleading-first-witness, misleading-later-witness, unresolved-third-window, moving-witness, misleading-scan, short-window-majority, tied-eight-row, tied-ten-row, empty-eight-row, empty-ten-row, and sole-rival ten-row cases. The uncapped grid uses all earlier workloads.

| Family | Read mode | Clean row | First period | Changed-row pattern | #199, µs | Bounded overlap filter, µs | Throughput ratio |
| --- | --- | --- | ---: | --- | ---: | ---: | ---: |
| `lose` | Uncapped | 136 | 257 | start | 92.146–94.472 | 48.207–49.945 | 1.836–1.916× |
| `lose` | Uncapped | 136 | 257 | offset | 91.415–93.203 | 47.903–49.345 | 1.882–1.895× |
| `lose` | Uncapped | 136 | 263 | start | 91.173–96.040 | 49.296–51.475 | 1.870–1.896× |
| `lose` | Uncapped | 136 | 263 | offset | 91.331–93.489 | 47.691–49.908 | 1.846–1.903× |
| `lose` | Uncapped | 148 | 257 | start | 89.258–91.870 | 48.877–50.339 | 1.812–1.863× |
| `lose` | Uncapped | 148 | 257 | offset | 90.077–95.865 | 48.846–51.279 | 1.825–1.907× |
| `lose` | Uncapped | 148 | 263 | start | 92.074–94.547 | 47.467–50.063 | 1.848–1.883× |
| `lose` | Uncapped | 148 | 263 | offset | 90.259–93.618 | 47.617–49.961 | 1.861–1.901× |
| `lose` | Uncapped | 160 | 257 | start | 89.350–92.971 | 47.729–50.598 | 1.833–1.861× |
| `lose` | Uncapped | 160 | 257 | offset | 89.949–94.677 | 48.806–49.612 | 1.844–1.871× |
| `lose` | Uncapped | 160 | 263 | start | 92.256–92.814 | 48.467–50.395 | 1.866–1.911× |
| `lose` | Uncapped | 160 | 263 | offset | 90.517–92.529 | 48.983–49.822 | 1.862–1.882× |
| `dual` | Uncapped | 136 | 257 | start | 115.955–118.587 | 48.957–51.178 | 2.344–2.391× |
| `dual` | Uncapped | 136 | 257 | offset | 118.457–121.877 | 50.329–52.944 | 2.300–2.376× |
| `dual` | Uncapped | 136 | 263 | start | 117.266–120.244 | 50.030–50.707 | 2.340–2.353× |
| `dual` | Uncapped | 136 | 263 | offset | 119.014–123.191 | 50.417–51.469 | 2.291–2.380× |
| `dual` | Uncapped | 148 | 257 | start | 118.397–122.627 | 50.156–51.169 | 2.338–2.396× |
| `dual` | Uncapped | 148 | 257 | offset | 117.898–122.814 | 50.466–52.445 | 2.295–2.368× |
| `dual` | Uncapped | 148 | 263 | start | 117.590–123.826 | 49.994–51.646 | 2.330–2.347× |
| `dual` | Uncapped | 148 | 263 | offset | 116.662–120.059 | 49.848–52.258 | 2.313–2.380× |
| `dual` | Uncapped | 160 | 257 | start | 116.267–121.463 | 49.790–51.344 | 2.315–2.374× |
| `dual` | Uncapped | 160 | 257 | offset | 119.101–121.333 | 50.189–50.674 | 2.343–2.371× |
| `dual` | Uncapped | 160 | 263 | start | 117.867–121.312 | 51.065–51.498 | 2.295–2.329× |
| `dual` | Uncapped | 160 | 263 | offset | 118.869–122.769 | 50.437–52.280 | 2.289–2.323× |
| `lose` | 12,378 bytes | 136 | 257 | start | 108.095–109.631 | 42.882–44.014 | 2.449–2.497× |
| `lose` | 12,378 bytes | 136 | 257 | offset | 105.634–107.467 | 42.133–42.549 | 2.411–2.569× |
| `lose` | 12,378 bytes | 136 | 263 | start | 106.515–108.842 | 43.174–43.864 | 2.480–2.517× |
| `lose` | 12,378 bytes | 136 | 263 | offset | 106.079–109.219 | 42.096–43.243 | 2.478–2.500× |
| `lose` | 12,378 bytes | 148 | 257 | start | 104.449–107.351 | 42.292–42.744 | 2.417–2.485× |
| `lose` | 12,378 bytes | 148 | 257 | offset | 106.682–107.150 | 42.627–43.687 | 2.473–2.506× |
| `lose` | 12,378 bytes | 148 | 263 | start | 106.345–109.621 | 42.689–44.220 | 2.456–2.535× |
| `lose` | 12,378 bytes | 148 | 263 | offset | 106.454–109.082 | 42.406–42.696 | 2.483–2.520× |
| `lose` | 12,378 bytes | 160 | 257 | start | 105.553–107.311 | 42.049–43.445 | 2.455–2.519× |
| `lose` | 12,378 bytes | 160 | 257 | offset | 105.381–110.004 | 43.575–44.368 | 2.468–2.475× |
| `lose` | 12,378 bytes | 160 | 263 | start | 106.107–108.382 | 42.528–43.706 | 2.394–2.514× |
| `lose` | 12,378 bytes | 160 | 263 | offset | 105.367–107.990 | 42.683–43.370 | 2.462–2.489× |
| `dual` | 12,378 bytes | 136 | 257 | start | 135.607–139.399 | 42.030–43.062 | 3.205–3.262× |
| `dual` | 12,378 bytes | 136 | 257 | offset | 135.904–140.043 | 42.688–43.094 | 3.138–3.232× |
| `dual` | 12,378 bytes | 136 | 263 | start | 137.299–139.196 | 42.365–43.476 | 3.169–3.250× |
| `dual` | 12,378 bytes | 136 | 263 | offset | 135.611–136.906 | 41.970–43.400 | 3.130–3.232× |
| `dual` | 12,378 bytes | 148 | 257 | start | 136.218–136.981 | 41.527–42.109 | 3.217–3.256× |
| `dual` | 12,378 bytes | 148 | 257 | offset | 134.972–137.003 | 42.125–42.894 | 3.102–3.258× |
| `dual` | 12,378 bytes | 148 | 263 | start | 136.801–138.144 | 41.823–43.142 | 3.179–3.241× |
| `dual` | 12,378 bytes | 148 | 263 | offset | 136.986–141.376 | 42.065–43.958 | 3.135–3.246× |
| `dual` | 12,378 bytes | 160 | 257 | start | 134.483–138.113 | 41.998–43.139 | 3.163–3.240× |
| `dual` | 12,378 bytes | 160 | 257 | offset | 137.773–138.800 | 42.602–42.848 | 3.194–3.235× |
| `dual` | 12,378 bytes | 160 | 263 | start | 136.466–137.383 | 41.379–43.216 | 3.194–3.278× |
| `dual` | 12,378 bytes | 160 | 263 | offset | 137.008–137.444 | 41.895–43.167 | 3.208–3.271× |
| `lose` | 18,558 bytes | 136 | 257 | start | 103.169–108.591 | 43.118–45.177 | 2.278–2.381× |
| `lose` | 18,558 bytes | 136 | 257 | offset | 102.463–106.028 | 43.855–45.322 | 2.295–2.376× |
| `lose` | 18,558 bytes | 136 | 263 | start | 101.518–105.308 | 42.184–45.896 | 2.293–2.383× |
| `lose` | 18,558 bytes | 136 | 263 | offset | 102.591–106.753 | 43.212–44.929 | 2.280–2.312× |
| `lose` | 18,558 bytes | 148 | 257 | start | 102.018–104.854 | 43.616–44.144 | 2.282–2.351× |
| `lose` | 18,558 bytes | 148 | 257 | offset | 100.362–106.985 | 43.778–44.593 | 2.278–2.321× |
| `lose` | 18,558 bytes | 148 | 263 | start | 99.303–103.936 | 43.264–44.377 | 2.278–2.342× |
| `lose` | 18,558 bytes | 148 | 263 | offset | 101.258–105.099 | 43.488–44.120 | 2.266–2.302× |
| `lose` | 18,558 bytes | 160 | 257 | start | 98.838–104.542 | 42.898–44.916 | 2.290–2.325× |
| `lose` | 18,558 bytes | 160 | 257 | offset | 102.103–107.190 | 43.421–44.875 | 2.298–2.411× |
| `lose` | 18,558 bytes | 160 | 263 | start | 101.175–102.636 | 43.025–44.022 | 2.311–2.334× |
| `lose` | 18,558 bytes | 160 | 263 | offset | 100.692–102.466 | 42.374–43.932 | 2.263–2.393× |
| `dual` | 18,558 bytes | 136 | 257 | start | 130.938–132.460 | 41.397–43.224 | 3.022–3.121× |
| `dual` | 18,558 bytes | 136 | 257 | offset | 132.889–137.782 | 42.359–44.061 | 3.027–3.081× |
| `dual` | 18,558 bytes | 136 | 263 | start | 130.984–133.739 | 42.741–43.387 | 3.017–3.061× |
| `dual` | 18,558 bytes | 136 | 263 | offset | 131.754–137.434 | 42.256–42.631 | 3.063–3.265× |
| `dual` | 18,558 bytes | 148 | 257 | start | 129.916–140.919 | 41.488–43.612 | 3.039–3.160× |
| `dual` | 18,558 bytes | 148 | 257 | offset | 130.235–133.921 | 41.891–43.023 | 3.072–3.097× |
| `dual` | 18,558 bytes | 148 | 263 | start | 133.223–137.351 | 42.508–43.137 | 3.038–3.126× |
| `dual` | 18,558 bytes | 148 | 263 | offset | 133.700–136.085 | 42.454–43.826 | 3.048–3.185× |
| `dual` | 18,558 bytes | 160 | 257 | start | 131.502–137.967 | 41.418–42.558 | 3.030–3.212× |
| `dual` | 18,558 bytes | 160 | 257 | offset | 133.257–134.615 | 41.074–42.901 | 3.012–3.166× |
| `dual` | 18,558 bytes | 160 | 263 | start | 133.519–136.217 | 41.846–44.247 | 2.992–3.137× |
| `dual` | 18,558 bytes | 160 | 263 | offset | 132.620–137.019 | 41.753–44.577 | 3.080–3.130× |

All 216 target cells reached **1.812–3.278×** pooled throughput. The lowest pooled control was 0.953×. The lowest individual control median was 0.471×. Of 13,401 individual control medians, 1,298 fell below 0.95×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #199 | Workload at the minimum |
| --- | ---: | ---: | --- |
| Uncapped | 735 | 0.953× | `wide136263-all-leading-periods-start`, 62 bits |
| 12,378 bytes | 516 | 0.956× | `neither257-all-leading-periods-start`, 61 bits |
| 18,558 bytes | 516 | 0.953× | `span160263-all-leading-periods-start`, 61 bits |

After seven complete sweeps, the uncapped and 18,558-byte control pools cleared the 0.95× floor. The 63-bit `eight263-all-leading-periods-offset` control at 12,378 bytes measured 0.949781×. That cap's final pool includes two more complete sweeps across every target and control at 12,378 bytes. All seven original sweeps remain included.

## Selection and proof

The earlier nominee receives one four-row vote and the rival receives two. After extension to eight rows, the vote counts can be zero to one or one to two. Both are one-vote deficits for the earlier nominee. The selector uses the exact four-mismatch filter in either case. A two-vote deficit keeps the previous rival nomination. Only a uniquely compatible earlier period changes the nomination. Each overlap comparison checks at most five suffixes and locates at most four differences.

The comparison selects a period for the existing proof. The proof verifies the whole seed and every changed row. An invalid seed result at the lower change location and an independent invalid suffix result both preserve votes and overlap counts. The affine and native verifiers reject both when replayed at the seed position and within a stream.

## Exact controls and limits

The both-compatible controls omit four edges per period from the two strides' equality graphs, leaving the declared eight-row votes. A vertex has at most one edge at each period because both periods exceed half the record length. Along any alternating path, the low endpoints step by six rows in the same direction. The graph is a collection of paths, and assigning a distinct valid row to each component makes every omitted edge an exact mismatch. An extra valid change gives the both-incompatible control five true mismatches. The old rival nomination survives in both controls.

Instrumentation checked the two retained slots, one complete proof attempt per actual refill, the 24,720-byte staging array, overlapping unread bytes during compaction, and atomic state preservation after a rejected hint. It also checked invalid seed and suffix results, shorter recurrences, and partial pipe reads. The 5,301 prior timing-control combinations matched the PR #199 result and every probe counter. None reached the new overlap comparison. All 53 unit tests passed.

The full streaming suites agreed with affine replay at all three read caps. The focused overlap tests also cover 37-byte reads. To reproduce the full suites, run:

```sh
for cap in 0 12378 18558; do
    python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py \
        --read-ahead --sanitize --checks-only --timing-chunk-cap "$cap"
done
```

The two compiler outputs had byte-identical ordinary `.text` sections. The cold period-selection section grew by 10 bytes.

These results describe synthetic 512-row certificates and the tested stream schedules and caps.

## Next checkpoint

Cover the two-vote deficit at eight rows. Start with two surviving rival windows and move the earlier valid change to `clean + 4` so the earlier vote cannot extend. Check both overlap counts and collect an independent baseline before changing the selector.
