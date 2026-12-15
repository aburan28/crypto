# Rotating templates with later separating rows

PR #174 resolves phase ambiguity by comparing the separator and its neighbor. These fixtures repeat both rows and place a distinct row later in each block.

The two templates have the same period, either 257 or 263. The first fixture repeats 28 blocks of nine rows. Each block has eight shared rows and one unique separator. The second repeats 19 blocks of 13 rows with twelve shared rows and one unique separator. Separators and suffixes are disjoint across the templates. The 16-record schedule uses A,A,A,B twice and then A,B four times. For block length `L` and block count `N`, record `i` rotates by `L * ((N - 1) * i % N)`. The second record begins at phase 243 or 234, after 27 or 18 equivalent early anchors. The variants change row 17 and either `period + 17` or `period + 19` for the nine-row blocks. For the 13-row blocks they change row 25 and either `period + 25` or `period + 27`.

## Independent baseline

A separate build from PR #174 at `317e7f6` used GCC 14.2.0 and CPython 3.12.14. Each observation was the median of 15 groups of eight decisions on warm files on CPU 2. The table gives ranges in microseconds per stream across seeds 133–135.

| Separator index | Period | Other changed row | Bits | Uncapped | 12,378 bytes | 18,558 bytes |
| ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 8 | 257 | period + 19 | 61 | 55.223–58.020 | 56.446–61.755 | 57.909–64.746 |
| 8 | 257 | period + 19 | 62 | 54.487–65.560 | 57.417–65.759 | 56.879–64.701 |
| 8 | 257 | period + 19 | 63 | 55.288–60.520 | 58.761–59.830 | 56.257–59.940 |
| 8 | 257 | period + 17 | 61 | 55.424–59.216 | 57.819–67.050 | 55.245–62.232 |
| 8 | 257 | period + 17 | 62 | 55.212–66.043 | 58.131–61.552 | 58.253–63.446 |
| 8 | 257 | period + 17 | 63 | 58.239–60.582 | 56.829–63.782 | 59.781–63.624 |
| 8 | 263 | period + 19 | 61 | 37.152–43.453 | 39.079–42.081 | 36.739–37.507 |
| 8 | 263 | period + 19 | 62 | 37.777–39.034 | 37.900–39.988 | 36.780–39.724 |
| 8 | 263 | period + 19 | 63 | 36.893–43.709 | 38.306–42.551 | 37.102–40.093 |
| 8 | 263 | period + 17 | 61 | 36.297–38.898 | 38.707–40.253 | 37.338–38.624 |
| 8 | 263 | period + 17 | 62 | 36.514–52.115 | 39.735–40.905 | 36.812–47.019 |
| 8 | 263 | period + 17 | 63 | 36.973–38.979 | 37.725–39.826 | 37.037–39.573 |
| 12 | 257 | period + 27 | 61 | 64.772–75.026 | 66.472–69.474 | 65.403–71.744 |
| 12 | 257 | period + 27 | 62 | 62.909–63.991 | 66.437–71.034 | 66.140–74.036 |
| 12 | 257 | period + 27 | 63 | 65.169–69.743 | 67.806–78.381 | 65.649–75.489 |
| 12 | 257 | period + 25 | 61 | 66.495–69.697 | 68.163–75.382 | 66.581–74.918 |
| 12 | 257 | period + 25 | 62 | 64.149–69.420 | 66.346–72.111 | 65.645–71.553 |
| 12 | 257 | period + 25 | 63 | 63.650–69.438 | 67.301–72.352 | 65.355–69.305 |
| 12 | 263 | period + 27 | 61 | 63.474–66.286 | 66.677–67.267 | 66.770–67.169 |
| 12 | 263 | period + 27 | 62 | 64.167–70.660 | 70.098–74.199 | 70.240–72.549 |
| 12 | 263 | period + 27 | 63 | 64.347–66.567 | 66.224–68.126 | 66.476–70.975 |
| 12 | 263 | period + 25 | 61 | 61.461–69.351 | 70.190–74.241 | 67.073–71.135 |
| 12 | 263 | period + 25 | 62 | 63.036–67.837 | 66.501–67.251 | 66.133–71.503 |
| 12 | 263 | period + 25 | 63 | 64.204–71.992 | 64.657–73.948 | 66.991–77.839 |

The separate UBSan reader agreed with affine replay on complete and short valid streams, an invalid sum, a partial header, and a partial body at all caps and field widths. The verifier sources at fixture checkpoint `a4c5ef4` are identical to `317e7f6`. Run `wide-certificate-streaming.py` with `--read-ahead --timing-chunk-cap CAP` and select `eight257-*`, `eight263-*`, `twelve257-*`, and `twelve263-*` to reproduce the workloads.

## Matched verification results

The matched run alternated binaries within each of 15 groups of 24 decisions per observation. The source at `317e7f6` and the candidate used the same flags and warm files. The independent builds alternated library load order across passes. The first three passes were pinned to CPU 0 and the last two to CPU 2, with both builds on the same CPU in each pass. One pooled field and workload cell contains 15 paired observations across three seeds and five passes in separate processes. Each timing includes open, hashing, membership, framing, reads, and replay.

Use the reader returned last by `compile_checks` in each source tree with read-ahead, reciprocal arithmetic, membership, exceptional reciprocity, tangent caching, and the segment row policy enabled. Use the fixtures from this branch for both readers. At each cap use the target fixtures. For the uncapped comparison include all prior workloads. For both capped comparisons include the prior interleaved, paired, cold, same-period, crowded-anchor, repeated-row, pair, six-row, and neighboring-row workloads.

| Read mode | Separator index | Shared period | Changed rows | #174, µs | Later-pair recovery, µs | Throughput ratio |
| --- | ---: | ---: | --- | ---: | ---: | ---: |
| Uncapped | 8 | 257 | 17 and period + 17 | 58.272–61.601 | 26.593–27.386 | 2.287–2.305× |
| Uncapped | 8 | 257 | 17 and period + 19 | 58.384–61.672 | 27.130–28.788 | 2.270–2.342× |
| Uncapped | 8 | 263 | 17 and period + 17 | 39.138–40.258 | 25.928–27.866 | 1.508–1.578× |
| Uncapped | 8 | 263 | 17 and period + 19 | 40.013–42.331 | 26.629–27.564 | 1.543–1.545× |
| Uncapped | 12 | 257 | 25 and period + 25 | 65.082–69.154 | 28.017–28.773 | 2.366–2.468× |
| Uncapped | 12 | 257 | 25 and period + 27 | 66.383–66.917 | 27.689–28.395 | 2.365–2.429× |
| Uncapped | 12 | 263 | 25 and period + 25 | 66.456–67.377 | 28.029–30.132 | 2.318–2.378× |
| Uncapped | 12 | 263 | 25 and period + 27 | 67.031–69.848 | 27.902–29.046 | 2.377–2.401× |
| 12,378 bytes | 8 | 257 | 17 and period + 17 | 62.958–64.893 | 25.575–26.289 | 2.410–2.476× |
| 12,378 bytes | 8 | 257 | 17 and period + 19 | 61.395–67.815 | 25.776–28.383 | 2.420–2.453× |
| 12,378 bytes | 8 | 263 | 17 and period + 17 | 42.346–43.881 | 26.688–26.872 | 1.615–1.633× |
| 12,378 bytes | 8 | 263 | 17 and period + 19 | 40.326–43.174 | 26.113–26.603 | 1.594–1.623× |
| 12,378 bytes | 12 | 257 | 25 and period + 25 | 70.733–72.045 | 26.469–27.447 | 2.673–2.752× |
| 12,378 bytes | 12 | 257 | 25 and period + 27 | 68.554–71.012 | 26.103–27.261 | 2.593–2.723× |
| 12,378 bytes | 12 | 263 | 25 and period + 25 | 69.670–75.184 | 26.290–27.081 | 2.653–2.745× |
| 12,378 bytes | 12 | 263 | 25 and period + 27 | 70.404–72.804 | 25.982–27.509 | 2.651–2.734× |
| 18,558 bytes | 8 | 257 | 17 and period + 17 | 60.717–63.168 | 25.488–26.078 | 2.378–2.430× |
| 18,558 bytes | 8 | 257 | 17 and period + 19 | 61.219–62.834 | 25.958–27.410 | 2.384–2.432× |
| 18,558 bytes | 8 | 263 | 17 and period + 17 | 39.373–40.675 | 25.968–26.764 | 1.525–1.549× |
| 18,558 bytes | 8 | 263 | 17 and period + 19 | 40.278–41.407 | 25.862–26.345 | 1.535–1.576× |
| 18,558 bytes | 12 | 257 | 25 and period + 25 | 68.465–69.908 | 25.968–26.727 | 2.667–2.717× |
| 18,558 bytes | 12 | 257 | 25 and period + 27 | 68.822–71.004 | 25.989–26.200 | 2.644–2.732× |
| 18,558 bytes | 12 | 263 | 25 and period + 25 | 69.575–71.291 | 26.514–26.956 | 2.630–2.647× |
| 18,558 bytes | 12 | 263 | 25 and period + 27 | 67.369–70.420 | 25.900–27.166 | 2.573–2.624× |

All 72 target cells reached **1.508–2.752×** pooled throughput against PR #174. Each pooled ratio is the median of paired baseline-to-candidate, per-batch timings. The lowest individual control median was 0.887×. Of 2,895 individual control medians, 95 fell below 0.95×.

| Control suite | Field and workload cells | Lowest pooled ratio vs. #174 |
| --- | ---: | ---: |
| Uncapped workloads | 339 | 0.956× |
| 12,378-byte capped controls | 120 | 0.958× |
| 18,558-byte capped controls | 120 | 0.955× |

## Search bounds and exact verification

If the early pairs nominate the same failed phase, the retry checks the exact pair at row six. Repeated matches or agreement with the failed phase can trigger the pairs at rows eight and twelve in order. A pair with no match ends the retry. Each pair examines at most one retained period. A unique pair can nominate one alternate phase, which still requires complete sparse replay. Each slot retains its limit of two full replay attempts.

Same-period admission uses the later pairs after one plausible rotation has failed a full comparison. Every true rotated duplicate must match each sampled pair. The complete comparison decides equality, and the reader declines admission after 32 failed full comparisons.

A short repeated block can produce an early prefix hint even when the complete new seed has the same long period as a retained template. If ordinary refresh finds a short hint and the most recent held period exceeds 256, two four-row windows starting at record rows four and twelve can corroborate the held period. Refresh spends its one discovery attempt on the selected period. Acceptance still requires the complete seed and record proof. The staging array remains 24,720 bytes. The first matched revision put the lowest uncapped control at 0.931×. Moving long-period corroboration into a separate cold routine keeps those checks out of ordinary refresh.

The affine comparison suite with UBSan covered all three read modes. Focused checks across the three field widths confirmed both slots were installed and exercised the later exact anchors, a wraparound pair, ties that persist at later rows, equal failed phases, exact rotated duplicates, rejected proofs, overlapping input, and short and partial pipe reads. The baseline and candidate recorded identical proof, reuse, and refill counts on six sampled prior control cases across three seeds. All 53 unit tests passed. Run the exact checks with `--read-ahead --sanitize --checks-only --timing-chunk-cap CAP`. These throughput measurements cover the synthetic certificate verifier and its selected record schedules.

## Next checkpoint

Two long periods can both agree with the early sampled windows when their difference coincides with a repeating motif. Test disambiguation between those periods with later recurrence evidence before the sole full seed proof.
