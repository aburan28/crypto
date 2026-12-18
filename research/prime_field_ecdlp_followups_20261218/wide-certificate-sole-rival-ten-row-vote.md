# Exact retention when the rival is the sole ten-row vote

Use 16-record streams with disjoint tails at periods 257 and 263. Preserve the `full` series' earlier windows and leading motif. Row 186 favors the true period and row 217 favors the rival. The clean location supports the true period alone through four and eight rows. The other two locations support the rival alone at four, and just one extends through eight and ten rows.

Move the leading valid change to row `clean + 8` inside the first period. That lower row is outside the rival voting windows and before the tied window at row 171. The true eight-row vote remains and fails at ten. The rival's ten-row vote remains. Require exactly four differences at the true complete overlap and more than four at the rival.

## Baseline and acceptance criteria

Capture a separate PR #188 build before changing the verifier. Check all 16 records in every scheduled stream at seeds 133–135. The 108 performance cells cross clean locations 136, 148, and 160, both template orders, both changed-row patterns, 61–63-bit fields, and uncapped, 12,378-byte, and 18,558-byte reads.

Require at least 1.25× pooled throughput on every target and at least 95% of prior throughput on every pooled control. Use the bounded overlap check when only the later nominee has a ten-row vote. Preserve the earlier choice if both or neither nominee meets the limit. Keep full seed and record verification, one complete proof per refill, and the 24,720-byte staging array. Check tied filters, invalid seed and changed rows, shorter recurrences, rejected hints, overlapping unread bytes, and partial reads against affine replay and UBSan.

## Selector and baseline observations

Every one of the 1,728 generated records had the declared short votes, one eight-row vote for each period, and a sole ten-row vote for the rival. Complete overlaps had exactly four true differences and more than four rival differences. The two templates shared only the six-row leading motif. An instrumented build selected the rival in all 432 direct probes across both template positions, with and without a held stride and a shorter hint.

Affine replay and the separately built UBSan reader agreed at all three caps on each valid stream, an invalid seed result, a shorter first record, a partial final header, and a partial final body. The focused overlap suite also passed at all three widths, including both overlap ties, an invalid changed result, shorter recurrences, and 37-byte partial reads.

Build the PR #188 sources at `d05514a` independently using `compile_checks` with reciprocal division and membership, exceptional reciprocal checks, tangent caching, segment policy, streaming, and read-ahead enabled. Use the final reader in the returned sequence and encode this branch's `only` fixtures. Measure the three read caps on the same file with `native-packed-batches.py`'s `measure` function. Each seed uses 15 groups of eight decisions per cap with rotating method order. Each table cell is the median of the three seed medians, in microseconds per 16-record stream. The build used GCC 14.2.0 and Python 3.12.14 on an Intel Xeon Platinum 8573C, with the measurement process pinned to CPU 2. This pass establishes the prior selector's timing and geometry. The acceptance run will compare freshly built baseline and candidate readers in the same timing groups.

The 108 baseline cell medians ranged from 47.696 to 67.268 µs per 16-record stream.

| Read cap | Clean row | First period | Changed-row pattern | 61 bits, µs | 62 bits, µs | 63 bits, µs |
| --- | ---: | ---: | --- | ---: | ---: | ---: |
| Uncapped | 136 | 257 | start | 48.832 | 50.960 | 52.314 |
| Uncapped | 136 | 257 | offset | 50.017 | 49.007 | 48.649 |
| Uncapped | 136 | 263 | start | 48.719 | 50.702 | 48.918 |
| Uncapped | 136 | 263 | offset | 54.059 | 48.311 | 51.581 |
| Uncapped | 148 | 257 | start | 55.209 | 47.696 | 50.494 |
| Uncapped | 148 | 257 | offset | 48.850 | 51.172 | 55.576 |
| Uncapped | 148 | 263 | start | 50.464 | 48.462 | 56.367 |
| Uncapped | 148 | 263 | offset | 48.653 | 50.577 | 57.508 |
| Uncapped | 160 | 257 | start | 49.253 | 50.973 | 50.946 |
| Uncapped | 160 | 257 | offset | 57.794 | 49.225 | 49.830 |
| Uncapped | 160 | 263 | start | 48.417 | 54.946 | 54.352 |
| Uncapped | 160 | 263 | offset | 56.119 | 50.781 | 48.775 |
| 12,378 bytes | 136 | 257 | start | 54.559 | 56.593 | 60.181 |
| 12,378 bytes | 136 | 257 | offset | 56.831 | 55.472 | 56.862 |
| 12,378 bytes | 136 | 263 | start | 53.811 | 67.268 | 53.387 |
| 12,378 bytes | 136 | 263 | offset | 55.756 | 54.004 | 53.447 |
| 12,378 bytes | 148 | 257 | start | 63.396 | 56.474 | 55.109 |
| 12,378 bytes | 148 | 257 | offset | 53.602 | 62.433 | 56.628 |
| 12,378 bytes | 148 | 263 | start | 53.682 | 54.489 | 61.427 |
| 12,378 bytes | 148 | 263 | offset | 54.957 | 54.947 | 54.267 |
| 12,378 bytes | 160 | 257 | start | 53.090 | 59.615 | 53.396 |
| 12,378 bytes | 160 | 257 | offset | 58.246 | 54.250 | 60.898 |
| 12,378 bytes | 160 | 263 | start | 54.024 | 58.022 | 53.158 |
| 12,378 bytes | 160 | 263 | offset | 56.512 | 54.958 | 52.096 |
| 18,558 bytes | 136 | 257 | start | 51.104 | 53.058 | 51.523 |
| 18,558 bytes | 136 | 257 | offset | 51.096 | 54.001 | 52.355 |
| 18,558 bytes | 136 | 263 | start | 51.390 | 51.211 | 52.352 |
| 18,558 bytes | 136 | 263 | offset | 51.703 | 54.498 | 57.202 |
| 18,558 bytes | 148 | 257 | start | 61.245 | 57.768 | 57.041 |
| 18,558 bytes | 148 | 257 | offset | 51.572 | 54.458 | 55.105 |
| 18,558 bytes | 148 | 263 | start | 50.925 | 51.574 | 64.358 |
| 18,558 bytes | 148 | 263 | offset | 55.474 | 54.144 | 52.063 |
| 18,558 bytes | 160 | 257 | start | 56.877 | 56.216 | 51.256 |
| 18,558 bytes | 160 | 257 | offset | 66.962 | 51.372 | 50.602 |
| 18,558 bytes | 160 | 263 | start | 51.188 | 56.285 | 51.250 |
| 18,558 bytes | 160 | 263 | offset | 51.886 | 56.719 | 54.282 |

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Encoded fixtures were reused across read modes in each pass. Fresh processes varied library load order across passes. Passes a and b ran on CPU 2. Passes c, d, and e ran on CPU 1. The five-vCPU host had a four-CPU cgroup budget. The first uncapped passes overlapped with more work than that budget could sustain, so two UBSan suites were moved onto one CPU. An interrupted pass b was discarded in full and repeated. After the first five passes missed the control floor, two additional complete sweeps ran on CPUs 2 and 3. The final pool retains all completed passes. The pooled ratio is the median of 21 paired baseline-to-candidate ratios across three seeds and 7 passes. Timing includes opening the file, hashing, membership, reads, framing, and replay. GCC 14.2.0 and Python 3.12.14 ran on an x86-64 KVM guest with an Intel Xeon Platinum 8573C.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `d05514a` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, later-separator, overlapping-period, tied-later-window, masked-witness, misleading-first-witness, misleading-later-witness, unresolved-third-window, moving-witness, misleading-scan, short-window-majority, tied-eight-row, tied-ten-row, empty-eight-row, and empty-ten-row cases. The uncapped grid uses all earlier workloads.

| Read mode | Clean row | First period | Changed-row pattern | #188, µs | Bounded overlap filter, µs | Throughput ratio |
| --- | --- | ---: | --- | ---: | ---: | ---: |
| Uncapped | 136 | 257 | start | 89.937–94.727 | 47.067–49.958 | 1.808–1.895× |
| Uncapped | 136 | 257 | offset | 89.273–94.401 | 47.452–50.383 | 1.860–1.889× |
| Uncapped | 136 | 263 | start | 88.467–91.895 | 47.725–48.369 | 1.823–1.848× |
| Uncapped | 136 | 263 | offset | 89.684–94.042 | 47.976–48.752 | 1.767–1.857× |
| Uncapped | 148 | 257 | start | 91.880–95.355 | 47.522–48.391 | 1.854–1.900× |
| Uncapped | 148 | 257 | offset | 91.756–94.343 | 47.532–49.371 | 1.794–1.924× |
| Uncapped | 148 | 263 | start | 88.479–93.172 | 46.599–49.851 | 1.794–1.837× |
| Uncapped | 148 | 263 | offset | 88.872–96.803 | 47.027–49.775 | 1.797–1.906× |
| Uncapped | 160 | 257 | start | 90.668–91.440 | 48.147–48.804 | 1.754–1.863× |
| Uncapped | 160 | 257 | offset | 89.379–96.250 | 47.566–50.223 | 1.777–1.852× |
| Uncapped | 160 | 263 | start | 89.065–95.639 | 46.628–49.261 | 1.754–1.927× |
| Uncapped | 160 | 263 | offset | 89.805–96.018 | 47.565–50.494 | 1.769–1.885× |
| 12,378 bytes | 136 | 257 | start | 99.498–103.540 | 39.062–41.149 | 2.375–2.475× |
| 12,378 bytes | 136 | 257 | offset | 100.618–101.686 | 39.121–41.345 | 2.307–2.437× |
| 12,378 bytes | 136 | 263 | start | 99.378–102.052 | 39.614–40.154 | 2.263–2.465× |
| 12,378 bytes | 136 | 263 | offset | 100.857–104.301 | 39.993–40.984 | 2.322–2.432× |
| 12,378 bytes | 148 | 257 | start | 100.283–103.800 | 38.841–41.075 | 2.370–2.464× |
| 12,378 bytes | 148 | 257 | offset | 98.807–103.365 | 39.810–41.525 | 2.321–2.363× |
| 12,378 bytes | 148 | 263 | start | 100.236–103.240 | 39.478–40.695 | 2.385–2.453× |
| 12,378 bytes | 148 | 263 | offset | 99.017–100.563 | 38.913–41.375 | 2.342–2.379× |
| 12,378 bytes | 160 | 257 | start | 100.334–103.920 | 40.099–40.754 | 2.389–2.416× |
| 12,378 bytes | 160 | 257 | offset | 100.702–102.730 | 40.109–41.063 | 2.335–2.436× |
| 12,378 bytes | 160 | 263 | start | 102.140–103.904 | 39.596–41.016 | 2.333–2.438× |
| 12,378 bytes | 160 | 263 | offset | 101.849–103.734 | 39.714–40.705 | 2.337–2.433× |
| 18,558 bytes | 136 | 257 | start | 96.447–97.997 | 39.098–41.412 | 2.265–2.344× |
| 18,558 bytes | 136 | 257 | offset | 95.331–97.864 | 38.919–42.359 | 2.308–2.330× |
| 18,558 bytes | 136 | 263 | start | 94.279–98.310 | 39.210–42.651 | 2.282–2.319× |
| 18,558 bytes | 136 | 263 | offset | 94.811–99.621 | 39.536–41.217 | 2.242–2.336× |
| 18,558 bytes | 148 | 257 | start | 95.387–98.795 | 40.318–41.770 | 2.250–2.350× |
| 18,558 bytes | 148 | 257 | offset | 95.068–98.523 | 40.445–41.917 | 2.259–2.311× |
| 18,558 bytes | 148 | 263 | start | 94.127–99.217 | 40.617–41.183 | 2.272–2.315× |
| 18,558 bytes | 148 | 263 | offset | 93.479–97.086 | 39.043–41.777 | 2.206–2.293× |
| 18,558 bytes | 160 | 257 | start | 97.066–98.221 | 40.797–41.365 | 2.299–2.318× |
| 18,558 bytes | 160 | 257 | offset | 94.133–99.750 | 40.220–43.056 | 2.240–2.360× |
| 18,558 bytes | 160 | 263 | start | 95.473–96.957 | 39.707–40.890 | 2.186–2.334× |
| 18,558 bytes | 160 | 263 | offset | 92.872–96.515 | 39.154–42.548 | 2.166–2.306× |

All 108 target cells reached **1.754–2.475×** pooled throughput. The lowest pooled control was 0.957×. The lowest individual control median was 0.507×. Of 11,613 individual control medians, 1,001 fell below 0.95×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #188 | Workload at the minimum |
| --- | ---: | ---: | --- |
| Uncapped | 699 | 0.957× | `interleaved128-all-leading-periods-offset`, 61 bits |
| 12,378 bytes | 480 | 0.962× | `pair257-all-leading-periods-start`, 63 bits |
| 18,558 bytes | 480 | 0.972× | `conflict263-all-leading-periods-start`, 63 bits |

The first five passes measured 1.807–2.568× across the 108 targets. Five of 1,659 pooled control cells missed the 0.95× threshold, with minima of 0.932× uncapped, 0.947× at 12,378 bytes, and 0.945× at 18,558 bytes. Among 8,295 individual control medians, 788 were below 0.95× and the lowest was 0.507×. The expanded pool includes the original observations and two additional complete passes.

## Selection and proof

After a one-to-one eight-row vote, a positive ten-row margin still nominates the earlier witness. A zero or negative margin compares both nominees against the same four-mismatch bound. Only a uniquely compatible earlier nominee changes the later nomination. The comparison checks at most five suffixes and locates at most four differences in each overlap. It proposes a period for full verification. It never accepts a certificate or adds a proof attempt.

The fitted period continues to require verification of its entire seed and every changed row before retention. The synthetic controls put a wrong result in the lower seed at `clean + 8` or in a changed row in the suffix. Both controls retain the vote geometry and four true overlap differences. Affine replay and the verifier reject both.

## Exact controls and limits

The both-compatible controls give distinct valid rows to components of the two strides' equality paths. Four edges are omitted from each overlap. The sole rival ten-row vote survives. The both-incompatible controls add a fifth true mismatch while preserving the vote. Instrumentation verified the original choice in both controls when the overlap check has no unique answer. It also verified one proof attempt per actual refill, intact retained slots and unread bytes after a failed proof, two retained verified periods, the 24,720-byte staging array, overlapping unread bytes at caps 0 and 18,558, and partial pipe reads. Every instrumented counter matched PR #188 across 2,916 earlier schedule, field-width, seed, and cap combinations. All 53 unit tests passed.

The complete UBSan suites agreed with affine replay at all three caps. The focused overlap checks also cover the 37-byte read cap, shorter recurrences, and false hints. To reproduce the full suites, run:

```sh
for cap in 0 12378 18558; do
    python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py \
        --read-ahead --sanitize --checks-only --timing-chunk-cap "$cap"
done
```

The GCC build's ordinary `.text` section was byte-identical across the separately compiled readers. The source change and generated instruction differences were confined to the cold period-selection code.

The benchmark estimates apply to these synthetic 512-row records, schedule boundaries, and read modes.

## Next checkpoint

Test two negative eight-row margins. In the first, the earlier vote disappears and one rival vote survives. In the second, the earlier vote survives and both rival votes survive. Verify the earlier windows and exact overlap counts across the 216-cell grid, and measure the independent baseline before changing selection.
