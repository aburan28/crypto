# Exact retention when an intervening window favors the later rival

Row 186 uniquely nominates the intended period. Row 217 uniquely nominates the rival. Either row 202 or row 171 matches the rival alone, and the other window matches both periods or misses both. The intended period has four exact overlap differences and the rival has more than four.

## Baseline and acceptance criteria

Independently verify 2,304 records and capture the PR #212 baseline before changing the selector. The 144 timing cells cover four witness patterns, both orders of periods 257 and 263, both changed-row patterns, 61–63-bit fields, and caps of 0, 12,378, and 18,558 bytes. Require at least 1.25× pooled target throughput and 0.95× per pooled prior control. The prior controls include all 144 fitting later-witness cells from PR #212. Preserve the baseline later nomination on both ties, the full proof, both retained slots, one proof attempt per refill, and 24,720 staging bytes.

## Baseline observations

All 2,304 records matched the distinct witness nominations, the intervening windows, and exact overlap bounds. Every stream passed affine replay. Comparing distinct records of one template found four retained replay differences for a shared match and five for a shared miss.

All 576 direct PR #212 probes selected the later rival across both misleading intervening windows. The independent UBSan build matched affine replay on 2,160 decisions across all three caps.

Build the PR #212 verifier at `7c8827f` separately using the final reader from `compile_checks` with reciprocal division and membership, exceptional reciprocal checks, tangent caching, segment policy, streaming, and read-ahead. Use seeds 133–135 and this branch's fixtures. Time the three caps together in one invocation of `measure` per fixture. For each cap, take the median across 15 groups of eight decisions with rotating reader order, then take the median of those values across the three seeds. Capture fresh paired measurements of the same fixtures for the candidate comparison. Timing used CPU 2, GCC 14.2.0, and Python 3.12.14 on an Intel Xeon Platinum 8573C.

In the table, decision denotes row 202 and extra denotes row 171. The match or miss refers to the other window. The 144 cell medians ranged from 49.007 to 64.287 µs per 16-record stream.

| Misleading window and shared outcome | Read cap | First period | Changed-row pattern | 61 bits, µs | 62 bits, µs | 63 bits, µs |
| --- | --- | ---: | --- | ---: | ---: | ---: |
| decision, match | Uncapped | 257 | start | 50.548 | 55.194 | 55.990 |
| decision, match | Uncapped | 257 | offset | 50.809 | 49.720 | 51.656 |
| decision, match | Uncapped | 263 | start | 51.363 | 55.537 | 54.336 |
| decision, match | Uncapped | 263 | offset | 50.066 | 51.123 | 57.590 |
| decision, match | 12,378 bytes | 257 | start | 55.778 | 58.804 | 55.051 |
| decision, match | 12,378 bytes | 257 | offset | 61.164 | 59.796 | 62.600 |
| decision, match | 12,378 bytes | 263 | start | 55.781 | 55.807 | 56.198 |
| decision, match | 12,378 bytes | 263 | offset | 64.287 | 55.504 | 63.224 |
| decision, match | 18,558 bytes | 257 | start | 51.580 | 57.583 | 55.629 |
| decision, match | 18,558 bytes | 257 | offset | 54.993 | 54.910 | 52.669 |
| decision, match | 18,558 bytes | 263 | start | 54.380 | 56.385 | 57.692 |
| decision, match | 18,558 bytes | 263 | offset | 54.689 | 53.986 | 59.627 |
| decision, miss | Uncapped | 257 | start | 53.269 | 49.829 | 51.356 |
| decision, miss | Uncapped | 257 | offset | 51.164 | 53.570 | 50.441 |
| decision, miss | Uncapped | 263 | start | 50.072 | 49.763 | 56.026 |
| decision, miss | Uncapped | 263 | offset | 53.351 | 49.021 | 51.473 |
| decision, miss | 12,378 bytes | 257 | start | 55.316 | 55.947 | 64.090 |
| decision, miss | 12,378 bytes | 257 | offset | 55.584 | 57.504 | 55.775 |
| decision, miss | 12,378 bytes | 263 | start | 55.153 | 56.491 | 60.934 |
| decision, miss | 12,378 bytes | 263 | offset | 56.200 | 54.421 | 55.824 |
| decision, miss | 18,558 bytes | 257 | start | 53.129 | 53.603 | 55.326 |
| decision, miss | 18,558 bytes | 257 | offset | 52.133 | 52.269 | 52.335 |
| decision, miss | 18,558 bytes | 263 | start | 52.135 | 55.322 | 61.582 |
| decision, miss | 18,558 bytes | 263 | offset | 55.907 | 52.163 | 53.269 |
| extra, match | Uncapped | 257 | start | 49.450 | 54.223 | 55.615 |
| extra, match | Uncapped | 257 | offset | 49.321 | 49.725 | 54.624 |
| extra, match | Uncapped | 263 | start | 51.270 | 49.007 | 50.586 |
| extra, match | Uncapped | 263 | offset | 49.968 | 54.663 | 51.300 |
| extra, match | 12,378 bytes | 257 | start | 55.513 | 54.734 | 55.169 |
| extra, match | 12,378 bytes | 257 | offset | 55.099 | 54.312 | 57.093 |
| extra, match | 12,378 bytes | 263 | start | 58.672 | 53.858 | 58.963 |
| extra, match | 12,378 bytes | 263 | offset | 54.438 | 59.209 | 55.732 |
| extra, match | 18,558 bytes | 257 | start | 52.330 | 50.961 | 53.070 |
| extra, match | 18,558 bytes | 257 | offset | 52.411 | 52.738 | 54.853 |
| extra, match | 18,558 bytes | 263 | start | 57.925 | 52.080 | 52.947 |
| extra, match | 18,558 bytes | 263 | offset | 53.755 | 57.584 | 52.154 |
| extra, miss | Uncapped | 257 | start | 51.405 | 54.961 | 52.323 |
| extra, miss | Uncapped | 257 | offset | 55.513 | 56.077 | 50.160 |
| extra, miss | Uncapped | 263 | start | 50.593 | 57.575 | 50.447 |
| extra, miss | Uncapped | 263 | offset | 50.014 | 50.462 | 54.300 |
| extra, miss | 12,378 bytes | 257 | start | 56.100 | 62.127 | 58.218 |
| extra, miss | 12,378 bytes | 257 | offset | 60.163 | 59.513 | 60.901 |
| extra, miss | 12,378 bytes | 263 | start | 54.607 | 60.453 | 55.772 |
| extra, miss | 12,378 bytes | 263 | offset | 57.252 | 54.758 | 59.710 |
| extra, miss | 18,558 bytes | 257 | start | 53.530 | 52.345 | 53.429 |
| extra, miss | 18,558 bytes | 257 | offset | 53.248 | 53.871 | 55.513 |
| extra, miss | 18,558 bytes | 263 | start | 52.848 | 60.377 | 55.554 |
| extra, miss | 18,558 bytes | 263 | offset | 52.257 | 52.898 | 55.379 |

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Encoded fixtures were reused across read modes in each pass. Fresh processes varied library load order across passes. Pass a ran on CPU 1. Pass b ran on CPU 1. Pass c ran on CPU 3. Pass d ran on CPU 2. Pass e ran on CPU 2. Pass f ran on CPU 3. Pass g ran on CPU 1. The five-vCPU host had a four-CPU cgroup budget, and the exact suites ran on CPU 0. The pooled ratio is the median of the baseline-to-candidate ratios across three seeds and all complete passes for that cap. Timing includes opening the file, hashing, membership, reads, framing, and replay. GCC 14.2.0 and Python 3.12.14 ran on an x86-64 KVM guest with an Intel Xeon Platinum 8573C.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `7c8827f` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, later-separator, overlapping-period, tied-later-window, masked-witness, misleading-first-witness, misleading-later-witness, unresolved-third-window, moving-witness, misleading-scan, short-window-majority, tied-eight-row, tied-ten-row, empty-eight-row, empty-ten-row, sole-rival ten-row, one- or two-vote eight-row deficit, the one-, two-, and three-vote four-row deficit cases, the split four-row votes, the neutral four-row patterns, the positive four-row patterns, the shared later-witness patterns, the misleading intervening-witness patterns, the shared earlier and later witness patterns, the misleading sole later-witness patterns, and the overlooked fitting later-witness patterns. The uncapped grid uses all earlier workloads.

| Misleading window and shared outcome | Read mode | First period | Changed-row pattern | #212, µs | Bounded overlap filter, µs | 61-bit ratio | 62-bit ratio | 63-bit ratio |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| decision, match | Uncapped | 257 | start | 97.394–99.274 | 49.611–51.032 | 1.908× | 1.933× | 1.968× |
| decision, match | Uncapped | 257 | offset | 99.329–100.712 | 49.834–50.458 | 1.968× | 1.971× | 1.985× |
| decision, match | Uncapped | 263 | start | 98.293–101.517 | 49.225–50.343 | 2.036× | 1.982× | 1.982× |
| decision, match | Uncapped | 263 | offset | 99.303–100.902 | 50.480–52.158 | 1.993× | 1.938× | 1.967× |
| decision, miss | Uncapped | 257 | start | 98.174–101.389 | 50.176–50.744 | 1.927× | 1.972× | 1.948× |
| decision, miss | Uncapped | 257 | offset | 99.346–100.565 | 50.746–51.724 | 1.968× | 1.975× | 1.909× |
| decision, miss | Uncapped | 263 | start | 100.018–101.352 | 51.140–51.999 | 1.959× | 1.943× | 1.918× |
| decision, miss | Uncapped | 263 | offset | 98.356–99.476 | 50.030–51.514 | 1.931× | 1.929× | 1.940× |
| extra, match | Uncapped | 257 | start | 97.231–100.646 | 48.584–50.631 | 1.991× | 2.026× | 2.048× |
| extra, match | Uncapped | 257 | offset | 97.258–100.612 | 49.430–50.822 | 1.975× | 1.937× | 2.012× |
| extra, match | Uncapped | 263 | start | 96.539–99.595 | 49.171–50.310 | 2.001× | 1.979× | 1.997× |
| extra, match | Uncapped | 263 | offset | 95.948–100.589 | 49.302–50.244 | 1.969× | 1.967× | 1.938× |
| extra, miss | Uncapped | 257 | start | 96.304–103.085 | 50.400–51.479 | 1.973× | 1.955× | 1.992× |
| extra, miss | Uncapped | 257 | offset | 98.920–101.230 | 50.176–51.290 | 1.969× | 1.951× | 1.983× |
| extra, miss | Uncapped | 263 | start | 98.291–103.086 | 50.369–51.935 | 2.039× | 1.912× | 1.945× |
| extra, miss | Uncapped | 263 | offset | 97.842–100.190 | 49.819–50.882 | 1.982× | 1.922× | 1.951× |
| decision, match | 12,378 bytes | 257 | start | 109.879–111.984 | 41.503–41.794 | 2.656× | 2.697× | 2.604× |
| decision, match | 12,378 bytes | 257 | offset | 106.899–110.231 | 41.293–42.611 | 2.601× | 2.610× | 2.601× |
| decision, match | 12,378 bytes | 263 | start | 109.676–111.089 | 41.156–41.714 | 2.664× | 2.646× | 2.679× |
| decision, match | 12,378 bytes | 263 | offset | 108.128–112.365 | 41.802–42.088 | 2.678× | 2.660× | 2.658× |
| decision, miss | 12,378 bytes | 257 | start | 109.541–111.800 | 42.545–43.340 | 2.645× | 2.615× | 2.563× |
| decision, miss | 12,378 bytes | 257 | offset | 109.809–111.531 | 42.505–43.645 | 2.539× | 2.561× | 2.636× |
| decision, miss | 12,378 bytes | 263 | start | 107.241–111.290 | 41.669–43.103 | 2.572× | 2.590× | 2.640× |
| decision, miss | 12,378 bytes | 263 | offset | 108.661–110.565 | 42.207–42.444 | 2.598× | 2.617× | 2.588× |
| extra, match | 12,378 bytes | 257 | start | 109.527–111.641 | 40.833–41.872 | 2.651× | 2.576× | 2.656× |
| extra, match | 12,378 bytes | 257 | offset | 105.798–109.829 | 40.965–42.124 | 2.627× | 2.599× | 2.638× |
| extra, match | 12,378 bytes | 263 | start | 109.186–110.472 | 41.246–42.494 | 2.696× | 2.646× | 2.662× |
| extra, match | 12,378 bytes | 263 | offset | 109.554–112.192 | 40.956–42.369 | 2.702× | 2.677× | 2.623× |
| extra, miss | 12,378 bytes | 257 | start | 107.979–111.695 | 42.325–42.920 | 2.574× | 2.530× | 2.673× |
| extra, miss | 12,378 bytes | 257 | offset | 107.446–108.830 | 42.410–42.560 | 2.583× | 2.540× | 2.603× |
| extra, miss | 12,378 bytes | 263 | start | 109.820–110.591 | 43.183–43.498 | 2.571× | 2.599× | 2.567× |
| extra, miss | 12,378 bytes | 263 | offset | 109.793–110.650 | 42.495–43.240 | 2.623× | 2.588× | 2.600× |
| decision, match | 18,558 bytes | 257 | start | 102.583–106.588 | 40.946–43.582 | 2.496× | 2.449× | 2.490× |
| decision, match | 18,558 bytes | 257 | offset | 102.640–106.518 | 41.029–43.962 | 2.498× | 2.447× | 2.417× |
| decision, match | 18,558 bytes | 263 | start | 102.450–103.646 | 41.712–42.402 | 2.496× | 2.467× | 2.477× |
| decision, match | 18,558 bytes | 263 | offset | 102.087–104.809 | 41.419–42.763 | 2.509× | 2.452× | 2.408× |
| decision, miss | 18,558 bytes | 257 | start | 101.719–104.371 | 42.082–44.090 | 2.410× | 2.423× | 2.395× |
| decision, miss | 18,558 bytes | 257 | offset | 104.451–105.753 | 43.147–44.013 | 2.384× | 2.385× | 2.421× |
| decision, miss | 18,558 bytes | 263 | start | 101.515–105.405 | 42.079–42.975 | 2.367× | 2.391× | 2.413× |
| decision, miss | 18,558 bytes | 263 | offset | 102.770–104.166 | 43.209–44.051 | 2.446× | 2.352× | 2.352× |
| extra, match | 18,558 bytes | 257 | start | 103.937–105.210 | 41.736–42.775 | 2.478× | 2.440× | 2.486× |
| extra, match | 18,558 bytes | 257 | offset | 103.190–106.047 | 41.354–42.449 | 2.526× | 2.464× | 2.507× |
| extra, match | 18,558 bytes | 263 | start | 103.251–104.560 | 41.841–41.919 | 2.413× | 2.492× | 2.460× |
| extra, match | 18,558 bytes | 263 | offset | 101.568–105.192 | 41.285–42.079 | 2.523× | 2.481× | 2.443× |
| extra, miss | 18,558 bytes | 257 | start | 101.995–105.365 | 42.509–44.327 | 2.389× | 2.375× | 2.385× |
| extra, miss | 18,558 bytes | 257 | offset | 101.337–105.486 | 41.768–43.465 | 2.529× | 2.361× | 2.397× |
| extra, miss | 18,558 bytes | 263 | start | 103.908–105.229 | 42.307–43.402 | 2.394× | 2.453× | 2.462× |
| extra, miss | 18,558 bytes | 263 | offset | 102.448–105.629 | 42.752–44.468 | 2.368× | 2.414× | 2.352× |

All 144 target cells reached **1.908–2.702×** pooled throughput. The lowest of 4,863 pooled prior controls was 0.9542×. The lowest individual control median was 0.645×. Of 34,041 individual control medians, 2,166 fell below 0.95×. The minimum came from pass b, 12,378 bytes, `full160257-all-leading-periods-offset` at 61 bits. That cell pooled to 1.0157×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #212 | Workload at the minimum |
| --- | ---: | ---: | --- |
| Uncapped | 1,767 | 0.965× | `interleaved97-all-leading-periods-offset`, 61 bits |
| 12,378 bytes | 1,548 | 0.963× | `dual136257-all-leading-periods-offset`, 62 bits |
| 18,558 bytes | 1,548 | 0.954× | `witnessmatchmatch257-all-leading-periods-offset`, 62 bits |

## Selection and exact proof

An exclusive intervening vote still nominates its matching period first. Check that period against the four-change aligned overlap budget. Consider the alternate only if the nominated period fails. Both-fit and neither-fit cases preserve the intervening nominee, which was the later witness on the target workloads.

The overlap check compares complete aligned rows. The retained seed and changed rows still require arithmetic proof. The target streams exercised four or five retained replay differences, according to whether the other intervening window was a shared match or miss.

## Verification and limits

All 4,032 instrumented UBSan target decisions agreed with affine replay at caps of 0, 37, 12,378, and 18,558 bytes. The 1,728 paired direct probes covered the sole fit, both-fit and neither-fit cases, both held periods, and all three seeds. Instrumentation checked both retained slots, one proof attempt per refill, rejection without changes to the stream state, seed and changed-row proof, shorter recurrences, and the 24,720-byte staging array. Partial pipe reads passed. Overlapping unread bytes were exercised at caps 0 and 18,558.

All 14,589 prior stream decisions agreed with PR #212. The 108 counter differences came from the `conflict257` and `conflict263` controls, where the already-fitting later nominee now passes an explicit overlap check. Their nominations and proof counters were preserved. All 108 prior streams that exercised seven retained replay differences still did so. All 53 repository and tracking-tool unit tests passed.

The full uncapped UBSan replay suite passed. Run it with this command.

```sh
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py \
    --read-ahead --sanitize --checks-only
```

These timing ratios describe synthetic 512-row streams at the tested field widths, period schedules, and read caps. Matched ratios compare the two readers using the same fixture within each sweep. Absolute timings can vary between the standalone baseline and the matched sweeps.

## Next checkpoint

Construct synthetic streams where rows 186 and 217 both uniquely nominate the same rival, while rows 202 and 171 independently match both periods or miss both. Give the overlooked period exactly four aligned differences and the nominated rival more than four. Verify the geometry and capture a PR #213 baseline before changing the shared-rescue path.
