# Exact retention when the rival wins both eight-row votes

Start from the `dual` fixtures, where both rival windows survive. Move the first valid change from row zero to `clean + 4` inside the first period. The earlier four-row witness survives and both rival four-row witnesses extend through eight, while the true eight-row window differs. All earlier witnesses must agree with the declared schedule. The full true overlap has exactly four differences and the rival has more than four.

## Baseline and acceptance criteria

Independently build PR #200 before changing the selector. Check 1,728 generated records and profile 108 target cells across both period orders, three clean locations, both changed-row patterns, 61–63-bit fields, and read caps 0, 12,378, and 18,558. Require at least 1.25× pooled throughput per target and at least 0.95× per prior control. Keep the full proof, one attempt per refill, both retained slots, and 24,720 staging bytes. Compare malformed inputs, overlap ties, shorter cycles, and partial reads against affine replay and UBSan.

## Baseline observations

All 1,728 records matched the declared vote counts, the earlier witnesses, and the exact overlap counts. The two templates in each stream shared only the six-row leading motif. The instrumented PR #200 selector chose the rival just after the eight-row comparison in all 432 direct probes. The ten-row comparison and full-overlap filter were bypassed on these paths.

Affine replay and the independent UBSan reader agreed at all three caps on valid streams, an invalid seed result, a shorter first record, a partial final header, and a partial final body.

Build the PR #200 sources at `e33144a` separately. Use the last reader returned by `compile_checks` with reciprocal division and membership, exceptional reciprocal checks, tangent caching, segment policy, streaming, and read-ahead. Encode this branch's fixtures once per seed, and pass the same file to each reader with caps 0, 12,378, and 18,558. Use the existing `measure` function with its 15 groups of eight decisions and rotating method order. Each cell shows the median of the three seed medians. Timing ran on CPU 2 with GCC 14.2.0 and Python 3.12.14 on an Intel Xeon Platinum 8573C.

The 108 baseline cell medians ranged from 46.374 to 78.976 µs per 16-record stream.

| Family | Read cap | Clean row | First period | Changed-row pattern | 61 bits, µs | 62 bits, µs | 63 bits, µs |
| --- | --- | ---: | ---: | --- | ---: | ---: | ---: |
| `zero` | Uncapped | 136 | 257 | start | 48.956 | 48.799 | 51.911 |
| `zero` | Uncapped | 136 | 257 | offset | 54.961 | 53.231 | 53.383 |
| `zero` | Uncapped | 136 | 263 | start | 46.374 | 49.439 | 54.141 |
| `zero` | Uncapped | 136 | 263 | offset | 53.536 | 49.383 | 55.891 |
| `zero` | Uncapped | 148 | 257 | start | 53.091 | 55.123 | 57.237 |
| `zero` | Uncapped | 148 | 257 | offset | 47.327 | 48.910 | 52.897 |
| `zero` | Uncapped | 148 | 263 | start | 50.214 | 58.124 | 55.826 |
| `zero` | Uncapped | 148 | 263 | offset | 48.948 | 57.553 | 60.620 |
| `zero` | Uncapped | 160 | 257 | start | 54.134 | 49.236 | 78.976 |
| `zero` | Uncapped | 160 | 257 | offset | 52.112 | 47.792 | 52.982 |
| `zero` | Uncapped | 160 | 263 | start | 50.487 | 51.400 | 48.056 |
| `zero` | Uncapped | 160 | 263 | offset | 49.642 | 48.586 | 52.161 |
| `zero` | 12,378 bytes | 136 | 257 | start | 52.633 | 60.885 | 58.059 |
| `zero` | 12,378 bytes | 136 | 257 | offset | 57.033 | 54.147 | 55.042 |
| `zero` | 12,378 bytes | 136 | 263 | start | 55.618 | 56.408 | 71.425 |
| `zero` | 12,378 bytes | 136 | 263 | offset | 59.302 | 55.684 | 56.608 |
| `zero` | 12,378 bytes | 148 | 257 | start | 60.529 | 52.125 | 60.770 |
| `zero` | 12,378 bytes | 148 | 257 | offset | 52.043 | 53.147 | 59.424 |
| `zero` | 12,378 bytes | 148 | 263 | start | 55.607 | 66.206 | 62.258 |
| `zero` | 12,378 bytes | 148 | 263 | offset | 57.056 | 61.147 | 63.908 |
| `zero` | 12,378 bytes | 160 | 257 | start | 56.848 | 52.911 | 60.435 |
| `zero` | 12,378 bytes | 160 | 257 | offset | 52.844 | 56.722 | 55.289 |
| `zero` | 12,378 bytes | 160 | 263 | start | 57.132 | 57.527 | 58.919 |
| `zero` | 12,378 bytes | 160 | 263 | offset | 55.533 | 51.979 | 54.551 |
| `zero` | 18,558 bytes | 136 | 257 | start | 49.878 | 52.268 | 57.959 |
| `zero` | 18,558 bytes | 136 | 257 | offset | 51.867 | 60.774 | 50.358 |
| `zero` | 18,558 bytes | 136 | 263 | start | 51.672 | 52.517 | 52.749 |
| `zero` | 18,558 bytes | 136 | 263 | offset | 51.425 | 50.431 | 55.129 |
| `zero` | 18,558 bytes | 148 | 257 | start | 53.292 | 51.372 | 56.165 |
| `zero` | 18,558 bytes | 148 | 257 | offset | 52.226 | 51.681 | 55.359 |
| `zero` | 18,558 bytes | 148 | 263 | start | 59.154 | 59.068 | 58.670 |
| `zero` | 18,558 bytes | 148 | 263 | offset | 52.824 | 55.060 | 62.194 |
| `zero` | 18,558 bytes | 160 | 257 | start | 54.724 | 50.529 | 65.400 |
| `zero` | 18,558 bytes | 160 | 257 | offset | 50.322 | 50.705 | 55.333 |
| `zero` | 18,558 bytes | 160 | 263 | start | 50.481 | 57.614 | 52.752 |
| `zero` | 18,558 bytes | 160 | 263 | offset | 50.992 | 49.913 | 54.866 |

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Encoded fixtures were reused across read modes in each pass. Fresh processes varied library load order across passes. Passes a and b ran on CPU 1. Passes d and e ran on CPU 2. Passes c, f, and g ran on CPU 3. The five-vCPU host had a four-CPU cgroup budget, and the parallel exact suites initially shared CPU 0. Each pooled throughput ratio is the median of 21 baseline-to-candidate ratios across three seeds and seven matched passes. Timing includes opening the file, hashing, membership, reads, framing, and replay. GCC 14.2.0 and Python 3.12.14 ran on an x86-64 KVM guest with an Intel Xeon Platinum 8573C.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `e33144a` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, later-separator, overlapping-period, tied-later-window, masked-witness, misleading-first-witness, misleading-later-witness, unresolved-third-window, moving-witness, misleading-scan, short-window-majority, tied-eight-row, tied-ten-row, empty-eight-row, empty-ten-row, sole-rival ten-row, and one-vote eight-row deficit cases. The uncapped grid uses all earlier workloads.

| Read mode | Clean row | First period | Changed-row pattern | #200, µs | Bounded overlap filter, µs | 61-bit ratio | 62-bit ratio | 63-bit ratio |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 136 | 257 | start | 89.605–90.573 | 45.527–48.944 | 1.719× | 1.778× | 1.836× |
| Uncapped | 136 | 257 | offset | 87.207–89.896 | 48.350–48.715 | 1.765× | 1.786× | 1.799× |
| Uncapped | 136 | 263 | start | 86.876–94.984 | 48.015–49.121 | 1.750× | 1.826× | 1.775× |
| Uncapped | 136 | 263 | offset | 87.208–93.583 | 46.396–50.259 | 1.732× | 1.825× | 1.823× |
| Uncapped | 148 | 257 | start | 86.781–92.093 | 46.232–50.200 | 1.827× | 1.811× | 1.798× |
| Uncapped | 148 | 257 | offset | 86.734–90.040 | 47.422–48.837 | 1.772× | 1.772× | 1.726× |
| Uncapped | 148 | 263 | start | 90.990–92.740 | 48.621–49.630 | 1.844× | 1.838× | 1.799× |
| Uncapped | 148 | 263 | offset | 87.423–91.356 | 47.220–49.734 | 1.702× | 1.788× | 1.793× |
| Uncapped | 160 | 257 | start | 87.322–92.062 | 47.388–49.352 | 1.799× | 1.816× | 1.794× |
| Uncapped | 160 | 257 | offset | 88.082–92.930 | 48.043–49.776 | 1.798× | 1.752× | 1.770× |
| Uncapped | 160 | 263 | start | 86.975–91.662 | 46.613–50.333 | 1.734× | 1.786× | 1.808× |
| Uncapped | 160 | 263 | offset | 90.793–92.165 | 48.490–50.784 | 1.769× | 1.775× | 1.801× |
| 12,378 bytes | 136 | 257 | start | 96.804–97.227 | 39.204–41.667 | 2.316× | 2.279× | 2.282× |
| 12,378 bytes | 136 | 257 | offset | 97.109–101.174 | 39.400–42.579 | 2.290× | 2.324× | 2.319× |
| 12,378 bytes | 136 | 263 | start | 98.608–100.918 | 39.604–42.116 | 2.362× | 2.332× | 2.241× |
| 12,378 bytes | 136 | 263 | offset | 97.287–103.951 | 38.812–42.048 | 2.408× | 2.267× | 2.359× |
| 12,378 bytes | 148 | 257 | start | 97.129–100.423 | 39.565–39.904 | 2.307× | 2.333× | 2.456× |
| 12,378 bytes | 148 | 257 | offset | 97.079–99.111 | 40.041–41.785 | 2.332× | 2.323× | 2.321× |
| 12,378 bytes | 148 | 263 | start | 100.024–102.427 | 40.422–42.019 | 2.380× | 2.253× | 2.397× |
| 12,378 bytes | 148 | 263 | offset | 99.387–102.387 | 39.690–41.129 | 2.286× | 2.380× | 2.377× |
| 12,378 bytes | 160 | 257 | start | 99.698–100.629 | 40.322–41.822 | 2.343× | 2.373× | 2.328× |
| 12,378 bytes | 160 | 257 | offset | 99.145–104.798 | 40.521–41.808 | 2.409× | 2.307× | 2.365× |
| 12,378 bytes | 160 | 263 | start | 98.976–101.582 | 39.694–41.622 | 2.312× | 2.356× | 2.291× |
| 12,378 bytes | 160 | 263 | offset | 100.134–101.722 | 40.166–41.093 | 2.323× | 2.377× | 2.332× |
| 18,558 bytes | 136 | 257 | start | 90.765–94.418 | 39.971–42.089 | 2.228× | 2.235× | 2.111× |
| 18,558 bytes | 136 | 257 | offset | 91.533–95.680 | 41.159–42.367 | 2.130× | 2.191× | 2.145× |
| 18,558 bytes | 136 | 263 | start | 93.029–97.959 | 40.835–42.044 | 2.237× | 2.213× | 2.237× |
| 18,558 bytes | 136 | 263 | offset | 93.966–94.916 | 40.097–41.515 | 2.180× | 2.209× | 2.181× |
| 18,558 bytes | 148 | 257 | start | 92.351–96.905 | 40.412–42.794 | 2.218× | 2.158× | 2.149× |
| 18,558 bytes | 148 | 257 | offset | 94.101–95.502 | 41.030–42.033 | 2.238× | 2.228× | 2.137× |
| 18,558 bytes | 148 | 263 | start | 93.524–98.653 | 41.740–43.293 | 2.171× | 2.224× | 2.160× |
| 18,558 bytes | 148 | 263 | offset | 66.017–96.528 | 38.193–41.235 | 2.211× | 2.115× | 2.198× |
| 18,558 bytes | 160 | 257 | start | 91.714–95.703 | 41.034–42.474 | 2.153× | 2.197× | 2.134× |
| 18,558 bytes | 160 | 257 | offset | 95.268–96.166 | 41.496–43.026 | 2.113× | 2.180× | 2.094× |
| 18,558 bytes | 160 | 263 | start | 93.593–98.149 | 41.059–42.762 | 2.168× | 2.179× | 2.100× |
| 18,558 bytes | 160 | 263 | offset | 92.996–93.278 | 39.161–43.279 | 2.156× | 2.181× | 2.141× |

All 108 target cells reached **1.702–2.456×** pooled throughput. The lowest pooled control was 0.951×. The lowest individual control median was 0.781×. Of 13,881 individual control medians, 875 fell below 0.95×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #200 | Workload at the minimum |
| --- | ---: | ---: | --- |
| Uncapped | 807 | 0.951× | `cycle128-all-leading-periods-offset`, 61 bits |
| 12,378 bytes | 588 | 0.963× | `lose136263-all-leading-periods-offset`, 63 bits |
| 18,558 bytes | 588 | 0.967× | `tie263-all-leading-periods-offset`, 63 bits |

## Selection and proof

The earlier nomination wins one of the three four-row windows. The rival wins the other two. At eight rows the earlier vote disappears and both rival votes survive. The selector now uses the same bounded comparison as the one-vote cases in PR #200. It changes the nomination only when the earlier period alone fits the full overlap within four mismatches. Both-fit and neither-fit cases keep the rival nomination. The comparison checks at most five suffixes and locates at most four changes per overlap.

The bounded comparison nominates a period for the existing proof. The full seed and each changed row still need verification. Instrumentation checked at most one proof attempt per refill, 24,720 staging bytes, two retained periods, intact unread bytes when regions overlap, and unchanged retained data if proof fails.

## Exact checks

A graph joins equal rows at the two candidate strides. Since both strides exceed half a record, the low endpoints of an alternating path move by six rows and cannot cycle. Assign a distinct valid row to each component and omit four edges per candidate to construct the both-fit fixture without changing either eight-row vote. The neither-fit fixture adds a fifth true difference.

The full uncapped UBSan regression suite and focused new fixtures agreed with affine replay. The focused checks use caps 0, 37, 12,378, and 18,558 and include false hints, shortened cycles, invalid seed and suffix results, partial headers and bodies, and partial pipe reads. The targeted grid independently checked 2,592 stream decisions across all seeds, both scheduling patterns, and all four caps. The prior timing-control grid matched all 5,949 baseline results and probe counters. None of those inputs reached the new two-vote branch.

All 53 unit tests passed. The compiled ordinary `.text` section was byte-identical across the matched builds, and the cold selector was six bytes smaller.

The measurements describe these synthetic 512-row records and the tested read boundaries.

## Next checkpoint

Test the case where the rival wins all three four-row scan windows. Preserve the earlier witnesses and the four-mismatch true overlap, verify the fixture geometry, and capture the independent baseline before changing selection.
