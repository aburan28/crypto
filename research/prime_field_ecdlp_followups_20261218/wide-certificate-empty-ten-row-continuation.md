# Exact retention when both ten-row votes disappear

Use 16-record streams with disjoint tails at periods 257 and 263. Preserve the `span` series' leading six-row motif and the earlier tied windows. Row 186 favors the true period and row 217 favors the rival. Among the three short windows, the true period alone matches at the clean location and the rival alone matches at the other two. Exactly one of the rival matches extends through eight rows.

Move the leading valid change to row `clean + 8` inside the first period. The true vote remains at eight rows and now fails at ten. The rival eight-row vote already fails at ten. The changed row is below either period, outside the two rival voting windows, and before the tied window at row 171. Require exactly four differences between aligned rows at the true period and more than four at the rival.

## Baseline and acceptance criteria

Capture a separate PR #187 build before changing the verifier. Check all 16 records in every scheduled stream at seeds 133–135. The 108 performance cells cross clean locations 136, 148, and 160, the two first-template orders, both changed-row patterns, 61–63-bit fields, and uncapped, 12,378-byte, and 18,558-byte reads.

Require at least 1.25× pooled throughput on every target and at least 95% of prior throughput on every pooled control. Reuse the overlap filter when the eight-row votes tie and both disappear at ten. Preserve the prior choice if both or neither nominee fits. Keep the full seed and record proof, one complete proof per actual refill, and the 24,720-byte staging array. Check tied filters, invalid seed and changed rows, shorter recurrences, rejected hints, overlapping unread bytes, and partial reads against affine replay and UBSan.

## Independent baseline

Built PR #187 at `58de875` separately with GCC 14.2.0 and the same final read-ahead reader, segment row policy, reciprocal arithmetic, point membership, exceptional-case reciprocals, and tangent caching. Timed warm files on CPU 2. Each seed observation is the median of 15 groups of eight decisions. The table reports seed ranges in microseconds per 16-record stream.

| Clean row | First period | Changed-row pattern | Bits | Uncapped | 12,378 bytes | 18,558 bytes |
| ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 136 | 257 | offset | 61 | 46.213–46.888 | 51.666–54.868 | 48.143–50.870 |
| 136 | 257 | offset | 62 | 46.810–85.022 | 51.358–94.454 | 47.718–87.270 |
| 136 | 257 | offset | 63 | 45.476–46.930 | 50.696–52.940 | 50.098–50.380 |
| 136 | 257 | start | 61 | 46.817–48.410 | 49.844–54.033 | 47.826–51.667 |
| 136 | 257 | start | 62 | 46.376–88.734 | 49.814–94.955 | 49.172–90.648 |
| 136 | 257 | start | 63 | 45.492–47.873 | 52.218–53.869 | 48.229–50.025 |
| 136 | 263 | offset | 61 | 45.798–47.484 | 50.157–53.082 | 49.392–50.676 |
| 136 | 263 | offset | 62 | 46.151–84.019 | 52.950–95.306 | 47.950–89.762 |
| 136 | 263 | offset | 63 | 45.321–47.114 | 50.695–52.410 | 47.910–49.156 |
| 136 | 263 | start | 61 | 46.734–48.077 | 50.426–53.769 | 49.326–50.379 |
| 136 | 263 | start | 62 | 47.836–85.952 | 53.078–98.021 | 48.319–93.440 |
| 136 | 263 | start | 63 | 45.354–47.304 | 52.122–52.223 | 47.899–49.659 |
| 148 | 257 | offset | 61 | 46.967–48.942 | 51.252–53.289 | 49.300–54.617 |
| 148 | 257 | offset | 62 | 44.974–85.813 | 49.414–95.279 | 47.454–90.769 |
| 148 | 257 | offset | 63 | 47.752–53.587 | 50.915–58.816 | 50.036–50.651 |
| 148 | 257 | start | 61 | 45.290–49.292 | 50.242–53.203 | 48.645–49.660 |
| 148 | 257 | start | 62 | 46.911–86.403 | 51.413–95.475 | 47.150–90.600 |
| 148 | 257 | start | 63 | 46.318–49.770 | 50.411–57.927 | 49.352–53.333 |
| 148 | 263 | offset | 61 | 46.248–46.973 | 51.470–52.230 | 47.199–50.033 |
| 148 | 263 | offset | 62 | 47.434–85.340 | 52.486–95.855 | 49.891–89.299 |
| 148 | 263 | offset | 63 | 47.529–50.061 | 50.189–54.603 | 48.563–51.866 |
| 148 | 263 | start | 61 | 44.799–46.987 | 49.601–53.515 | 47.337–50.465 |
| 148 | 263 | start | 62 | 47.479–87.201 | 53.108–95.514 | 49.578–89.190 |
| 148 | 263 | start | 63 | 47.046–48.689 | 50.880–52.856 | 47.822–55.418 |
| 160 | 257 | offset | 61 | 48.423–51.803 | 50.699–53.758 | 48.800–50.511 |
| 160 | 257 | offset | 62 | 44.898–85.745 | 49.504–97.064 | 49.151–89.540 |
| 160 | 257 | offset | 63 | 44.942–47.811 | 51.447–53.399 | 48.250–50.113 |
| 160 | 257 | start | 61 | 46.358–48.300 | 52.010–53.285 | 47.867–51.136 |
| 160 | 257 | start | 62 | 45.578–85.334 | 49.392–94.263 | 48.145–90.968 |
| 160 | 257 | start | 63 | 47.560–49.054 | 52.685–60.784 | 48.652–56.490 |
| 160 | 263 | offset | 61 | 45.371–45.986 | 50.427–53.604 | 47.832–49.714 |
| 160 | 263 | offset | 62 | 45.718–82.511 | 53.042–95.259 | 50.275–90.601 |
| 160 | 263 | offset | 63 | 46.729–47.858 | 50.090–54.687 | 47.534–50.076 |
| 160 | 263 | start | 61 | 44.888–49.069 | 51.853–52.599 | 47.980–51.295 |
| 160 | 263 | start | 62 | 47.441–88.166 | 50.816–97.733 | 48.389–95.255 |
| 160 | 263 | start | 63 | 45.246–47.338 | 51.129–52.381 | 48.704–52.385 |

The 108 cell medians ranged from 45.406 to 94.980 µs. All 1,728 records preserved the earlier witnesses and eight-row tie, lost both ten-row votes, and met the complete-overlap bounds. An independent UBSan build agreed with affine replay at all three read modes on valid streams, a short valid first record, an invalid sum in the seed at row `clean + 8`, a partial header, and a partial body. The instrumented PR #187 build chose the rival in all 432 initial and retained-seed nomination probes.

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Encoded fixtures were reused across read modes in each pass. Fresh processes varied library load order across passes. Passes a, b, and c ran on CPU 2. Passes d and e ran on CPU 1 after the instrumented checks finished. The five-vCPU host had a four-CPU cgroup budget. The capped exact suites and the earlier-path comparison initially shared CPU 3. The 18,558-byte exact suite moved to CPU 0 after the uncapped exact suite finished. The pooled ratio is the median of 15 paired baseline-to-candidate ratios across three seeds and 5 passes. Timing includes opening the file, hashing, membership, reads, framing, and replay. GCC 14.2.0 and Python 3.12.14 ran on an x86-64 KVM guest with an Intel Xeon Platinum 8573C.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `58de875` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, later-separator, overlapping-period, tied-later-window, masked-witness, misleading-first-witness, misleading-later-witness, unresolved-third-window, moving-witness, misleading-scan, short-window-majority, tied-eight-row, tied-ten-row, and empty-eight-row cases. The uncapped grid uses all earlier workloads.

| Read mode | Clean row | First period | Changed-row pattern | #187, µs | Bounded overlap filter, µs | Throughput ratio |
| --- | --- | ---: | --- | ---: | ---: | ---: |
| Uncapped | 136 | 257 | start | 84.858–88.467 | 45.215–46.212 | 1.872–1.895× |
| Uncapped | 136 | 257 | offset | 85.018–88.385 | 45.059–45.996 | 1.874–1.898× |
| Uncapped | 136 | 263 | start | 85.505–86.636 | 44.712–45.716 | 1.896–1.904× |
| Uncapped | 136 | 263 | offset | 85.722–87.233 | 44.717–45.633 | 1.884–1.908× |
| Uncapped | 148 | 257 | start | 84.413–88.202 | 44.708–45.990 | 1.860–1.907× |
| Uncapped | 148 | 257 | offset | 85.103–86.771 | 44.740–45.703 | 1.854–1.885× |
| Uncapped | 148 | 263 | start | 85.526–86.396 | 45.062–45.788 | 1.869–1.878× |
| Uncapped | 148 | 263 | offset | 85.031–88.336 | 45.305–45.812 | 1.860–1.878× |
| Uncapped | 160 | 257 | start | 84.885–87.559 | 44.884–46.523 | 1.841–1.907× |
| Uncapped | 160 | 257 | offset | 84.817–87.573 | 45.086–45.672 | 1.871–1.917× |
| Uncapped | 160 | 263 | start | 85.764–86.458 | 45.368–45.826 | 1.865–1.891× |
| Uncapped | 160 | 263 | offset | 85.795–87.527 | 45.196–45.716 | 1.876–1.903× |
| 12,378 bytes | 136 | 257 | start | 96.003–99.782 | 38.645–38.845 | 2.430–2.500× |
| 12,378 bytes | 136 | 257 | offset | 98.436–99.566 | 38.699–39.781 | 2.443–2.502× |
| 12,378 bytes | 136 | 263 | start | 99.258–99.965 | 39.180–39.321 | 2.480–2.524× |
| 12,378 bytes | 136 | 263 | offset | 98.717–100.231 | 39.050–39.682 | 2.462–2.503× |
| 12,378 bytes | 148 | 257 | start | 98.603–100.205 | 38.782–39.453 | 2.444–2.514× |
| 12,378 bytes | 148 | 257 | offset | 98.259–99.267 | 39.239–39.995 | 2.462–2.534× |
| 12,378 bytes | 148 | 263 | start | 97.498–99.919 | 38.977–39.055 | 2.459–2.533× |
| 12,378 bytes | 148 | 263 | offset | 98.693–99.393 | 39.329–39.393 | 2.489–2.502× |
| 12,378 bytes | 160 | 257 | start | 96.302–99.872 | 39.104–39.247 | 2.445–2.516× |
| 12,378 bytes | 160 | 257 | offset | 98.172–101.452 | 39.191–40.077 | 2.471–2.494× |
| 12,378 bytes | 160 | 263 | start | 99.138–99.507 | 38.782–39.344 | 2.453–2.497× |
| 12,378 bytes | 160 | 263 | offset | 97.880–99.698 | 38.804–39.374 | 2.460–2.498× |
| 18,558 bytes | 136 | 257 | start | 92.767–93.574 | 38.981–39.283 | 2.333–2.383× |
| 18,558 bytes | 136 | 257 | offset | 91.944–93.989 | 38.822–39.363 | 2.328–2.368× |
| 18,558 bytes | 136 | 263 | start | 91.990–93.464 | 38.780–39.800 | 2.324–2.378× |
| 18,558 bytes | 136 | 263 | offset | 92.027–94.076 | 39.040–39.549 | 2.289–2.348× |
| 18,558 bytes | 148 | 257 | start | 91.333–93.754 | 38.842–39.685 | 2.318–2.334× |
| 18,558 bytes | 148 | 257 | offset | 92.441–92.996 | 39.629–39.770 | 2.292–2.342× |
| 18,558 bytes | 148 | 263 | start | 92.914–93.258 | 39.149–39.347 | 2.323–2.339× |
| 18,558 bytes | 148 | 263 | offset | 92.365–93.824 | 39.317–40.230 | 2.286–2.338× |
| 18,558 bytes | 160 | 257 | start | 91.224–94.390 | 38.965–39.608 | 2.271–2.406× |
| 18,558 bytes | 160 | 257 | offset | 91.623–94.765 | 38.996–39.654 | 2.306–2.382× |
| 18,558 bytes | 160 | 263 | start | 92.841–93.551 | 38.926–39.548 | 2.325–2.367× |
| 18,558 bytes | 160 | 263 | offset | 91.984–93.031 | 38.997–39.452 | 2.309–2.356× |

All 108 target cells reached **1.841–2.534×** pooled throughput. The lowest pooled control was 0.972×. The lowest individual control median was 0.903×. Of 7,755 individual control medians, 53 fell below 0.95×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #187 | Workload at the minimum |
| --- | ---: | ---: | --- |
| Uncapped | 663 | 0.977× | `long263first128-all-leading-periods-offset`, 63 bits |
| 12,378 bytes | 444 | 0.973× | `reverse257-all-leading-periods-start`, 62 bits |
| 18,558 bytes | 444 | 0.972× | `none160257-all-leading-periods-start`, 61 bits |

## Selection and proof

A one-to-one eight-row vote has one continuation for each nominee. A zero ten-row margin means either both continue or both disappear. Either result now reaches the exact four-mismatch comparison established in PR #186. Only a uniquely compatible nominee can change the previous choice. A one-sided ten-row result keeps its existing selection.

The overlap comparison chooses a nominee for the full aligned proof. The proof verifies the whole seed and every changed row. One negative fixture corrupts the first period at row `clean + 8` and another corrupts a changed row in the suffix. Both fixtures preserve the local votes and the exact four-mismatch count. Affine replay and the verifier reject both.

## Exact controls and limits

All three full UBSan streaming suites agree with affine replay on the targeted and prior workloads, including shorter recurrences, rejected hints, and partial headers and bodies. The focused cases also use a 37-byte read cap. To reproduce the full suites, run:

```sh
for cap in 0 12378 18558; do
    python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py \
        --read-ahead --sanitize --checks-only --timing-chunk-cap "$cap"
done
```

The both-compatible controls assign a distinct valid row to each component of the two strides' equality paths. This gives four mismatches per nominee, a one-to-one eight-row tie, and no ten-row votes. The both-incompatible controls add a fifth valid change while preserving the votes. Instrumentation confirmed the previous choice in these cases, a single full proof attempt per actual refill, both retained slots, the 24,720-byte staging array, intact unread bytes during overlapping compaction in the uncapped and 18,558-byte modes, and partial pipe reads. In 2,592 earlier schedule, cap, width, and seed combinations, every instrumented verification and selector counter matched PR #187.

The throughput measurements apply to the tested 512-row synthetic records and read boundaries.

## Next checkpoint

Measure a sole rival vote at ten rows. Move the leading valid change of the `full` series to row `clean + 8` in the first period. Keep the four-mismatch true overlap and the surviving ten-row rival vote. Capture a separate PR #188 baseline before changing selection.
