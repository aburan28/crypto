# Unresolved conflicting period witnesses

Use 16-record streams with distinct recurrent templates at periods 257 and 263 in either first-template order. The templates share an early six-row motif and have disjoint tail rows. Every record matches both periods at rows four, twelve, 124, and 245. Row 186 matches the true period alone. Each record changes row zero and either `period + 217` or `period + 219` to ordinary valid rows, leaving row 217 matching only the rival.

The `both257` and `both263` fixtures copy the seed window at row 202 to the positions reached by the rival period, making both comparisons exact there. The `neither257` and `neither263` fixtures change an additional valid row at `period + 202` or `period + 204`. This breaks the true comparison at row 202, where the rival already differs. The four-row window at 11/16 of the common overlap, row 171, must match only the true period for both families.

## Baseline and acceptance criteria

Use the separate verifier and bindings from PR #180 at `79445ba`. Verify geometry on every record and compare complete, short, invalid, and truncated streams with affine replay and UBSan before changing the verifier.

The 72 target cells cross both conflicting-witness families, both template orders, both changed-row patterns, 61–63-bit fields, and the uncapped, 12,378-byte, and 18,558-byte read modes. Use seeds 133–135. Require each target to reach 1.25× pooled throughput and each earlier control to retain at least 95%. Keep complete seed and record verification, one discovery attempt per actual refill, and the 24,720-byte staging array. Test the additional bounded comparison only when the first three witnesses leave distinct nominations unresolved.

## Independent baseline

Built the verifier and bindings from PR #180 separately using GCC 14.2.0, read-ahead, the segment row policy, reciprocal arithmetic, point membership, exceptional-case reciprocals, and tangent caching. Timed warm files on CPU 2. Each seed observation is the median of 15 groups of eight decisions. The table gives seed ranges in microseconds per 16-record stream.

| Row 202 evidence | First period | Changed-row pattern | Bits | Uncapped | 12,378 bytes | 18,558 bytes |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| both | 257 | start | 61 | 59.852–69.793 | 74.296–75.359 | 70.518–75.110 |
| both | 257 | start | 62 | 60.035–62.097 | 69.996–72.794 | 70.033–72.748 |
| both | 257 | start | 63 | 60.036–60.553 | 72.018–77.239 | 70.044–72.873 |
| both | 257 | offset | 61 | 59.497–62.210 | 73.696–77.220 | 70.121–74.686 |
| both | 257 | offset | 62 | 62.376–67.010 | 71.851–75.611 | 69.806–72.535 |
| both | 257 | offset | 63 | 64.551–68.884 | 74.676–80.816 | 73.814–76.143 |
| both | 263 | start | 61 | 60.242–62.979 | 70.747–74.028 | 70.369–72.571 |
| both | 263 | start | 62 | 59.902–60.037 | 70.482–77.928 | 71.641–74.618 |
| both | 263 | start | 63 | 61.889–63.484 | 71.940–77.080 | 69.707–73.359 |
| both | 263 | offset | 61 | 60.459–65.939 | 76.157–76.594 | 74.103–75.001 |
| both | 263 | offset | 62 | 57.347–64.873 | 73.114–81.050 | 73.999–75.927 |
| both | 263 | offset | 63 | 59.453–62.686 | 70.493–73.026 | 70.454–72.263 |
| neither | 257 | start | 61 | 57.450–63.878 | 70.751–75.397 | 72.202–74.339 |
| neither | 257 | start | 62 | 59.425–61.590 | 73.452–77.012 | 71.399–73.454 |
| neither | 257 | start | 63 | 57.943–60.899 | 73.156–74.029 | 72.459–76.623 |
| neither | 257 | offset | 61 | 58.075–61.225 | 73.213–77.555 | 73.046–75.212 |
| neither | 257 | offset | 62 | 59.394–63.070 | 71.405–74.803 | 70.073–72.569 |
| neither | 257 | offset | 63 | 60.215–64.512 | 73.305–77.881 | 72.409–74.632 |
| neither | 263 | start | 61 | 59.901–62.084 | 74.166–77.216 | 69.949–73.568 |
| neither | 263 | start | 62 | 61.417–65.325 | 73.929–77.277 | 73.196–75.090 |
| neither | 263 | start | 63 | 62.609–62.733 | 73.291–77.364 | 72.872–81.450 |
| neither | 263 | offset | 61 | 59.866–66.909 | 73.862–80.909 | 71.641–79.502 |
| neither | 263 | offset | 62 | 57.797–61.827 | 71.429–76.436 | 72.164–74.961 |
| neither | 263 | offset | 63 | 60.766–64.276 | 73.981–78.300 | 73.766–75.718 |

The 72 cell medians ranged from 59.158 to 79.948 µs. The geometry, intended changed rows, and disjoint tails were confirmed on every record across the three seeds and field widths. The separate UBSan build agreed with affine replay at all three read modes on complete valid streams, a short valid first record, an invalid sum at the independent window, a partial header, and a partial body.

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Fresh processes varied library load order across passes. Passes a, b, and c ran on CPU 2. Passes d and e ran on CPU 1 after the uncapped exact suite finished. The five-vCPU host had a four-CPU cgroup budget. During pass a the two capped exact workers were pinned to one shared core, reducing throttle events for the remaining matched work. All samples were retained. The pooled ratio is the median of 15 paired baseline-to-candidate ratios across three seeds and 5 passes. Timing includes opening the file, hashing, membership, reads, framing, and replay. GCC 14.2.0 and Python 3.12.14 ran on an x86-64 KVM guest with an Intel Xeon Platinum 8573C.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `79445ba` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, later-separator, overlapping-period, tied-later-window, masked-witness, misleading-first-witness, and misleading-later-witness cases. The uncapped grid uses all earlier workloads.

| Read mode | Row 202 evidence | First period | Changed-row pattern | #180, µs | Additional-window selection, µs | Throughput ratio |
| --- | --- | ---: | --- | ---: | ---: | ---: |
| Uncapped | both | 257 | start | 64.183–65.362 | 28.520–29.253 | 2.301–2.373× |
| Uncapped | both | 257 | offset | 64.208–68.284 | 28.775–29.731 | 2.276–2.415× |
| Uncapped | both | 263 | start | 63.868–66.388 | 29.090–31.016 | 2.305–2.329× |
| Uncapped | both | 263 | offset | 65.945–67.728 | 29.052–29.852 | 2.263–2.367× |
| Uncapped | neither | 257 | start | 65.122–65.849 | 28.910–30.423 | 2.263–2.280× |
| Uncapped | neither | 257 | offset | 62.900–66.457 | 28.991–30.812 | 2.225–2.335× |
| Uncapped | neither | 263 | start | 63.366–66.940 | 29.891–30.906 | 2.212–2.263× |
| Uncapped | neither | 263 | offset | 62.103–64.627 | 28.324–30.180 | 2.237–2.278× |
| 12,378 bytes | both | 257 | start | 76.546–77.702 | 24.459–25.015 | 3.338–3.384× |
| 12,378 bytes | both | 257 | offset | 75.230–78.252 | 22.922–24.133 | 3.323–3.395× |
| 12,378 bytes | both | 263 | start | 78.665–79.726 | 22.909–24.506 | 3.284–3.368× |
| 12,378 bytes | both | 263 | offset | 72.080–76.815 | 22.503–23.380 | 3.266–3.327× |
| 12,378 bytes | neither | 257 | start | 77.142–79.122 | 24.484–25.139 | 3.206–3.397× |
| 12,378 bytes | neither | 257 | offset | 75.253–75.695 | 24.105–25.194 | 3.178–3.219× |
| 12,378 bytes | neither | 263 | start | 78.336–84.209 | 24.107–24.942 | 3.309–3.346× |
| 12,378 bytes | neither | 263 | offset | 77.157–79.876 | 24.151–24.349 | 3.205–3.359× |
| 18,558 bytes | both | 257 | start | 76.695–125.224 | 24.203–36.456 | 3.297–3.333× |
| 18,558 bytes | both | 257 | offset | 74.365–126.076 | 22.930–36.765 | 3.271–3.353× |
| 18,558 bytes | both | 263 | start | 78.293–125.248 | 24.025–36.884 | 3.335–3.466× |
| 18,558 bytes | both | 263 | offset | 79.352–128.510 | 25.237–37.416 | 3.276–3.341× |
| 18,558 bytes | neither | 257 | start | 79.100–126.792 | 25.614–37.469 | 3.158–3.335× |
| 18,558 bytes | neither | 257 | offset | 78.600–128.671 | 24.195–37.986 | 3.182–3.311× |
| 18,558 bytes | neither | 263 | start | 77.784–125.201 | 24.981–37.624 | 3.239–3.323× |
| 18,558 bytes | neither | 263 | offset | 75.468–128.102 | 24.844–37.457 | 3.134–3.359× |

All 72 target cells reached **2.212–3.466×** pooled throughput. The lowest pooled control was 0.962×. The lowest individual control median was 0.891×. Of 4,155 individual control medians, 144 fell below 0.95×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #180 |
| --- | ---: | ---: |
| Uncapped | 423 | 0.962× |
| 12,378 bytes | 204 | 0.967× |
| 18,558 bytes | 204 | 0.967× |

## Exact resolution and verification

The first two witnesses can still agree immediately. When they uniquely nominate different periods, the third window keeps either uniquely supported period. If it supports both or neither, the verifier compares the same two periods at 11/16 of the common overlap. The fourth window must fit between the original middle probe and the first witness without overlapping either. Only an exclusive match for the first nomination changes the previous choice. Any remaining tie or absence keeps the later nomination and sends it to the existing full proof.

This adds at most two exact four-row comparisons. The selection enumerates no additional candidates and adds no reads, proof attempts, retained slots, or staging bytes.

Instrumented UBSan replay across all three widths verified the new exact selection, ties, no match, and valid evidence that favored the wrong period. It also checked valid shorter recurrences, both retained templates, rejected hints, overlapping unread bytes, and short and partial pipe reads. There was one complete proof attempt per actual refill, and a rejected proof preserved staged bytes and cursors. The staging array remained 24,720 bytes.

The 432 prior instrumented streams crossed the previous tie, masked, misleading-first, and misleading-later fixtures. Their proof, staging, and first three witness counters matched PR #180. None entered the new fourth comparison.

Three weak interim control cells, sampled across all three seeds, also matched these counters and skipped the new comparison. The matched libraries had byte-identical ordinary `.text` and the same verifier entry address.

All three full affine and UBSan suites and 53 unit tests passed. Reproduce the exact suites with `--read-ahead --sanitize --checks-only --timing-chunk-cap CAP` at each cap.

## Next checkpoint

Leave both the third and fourth windows unresolved. Place independent evidence at different offsets within a bounded interval and test a single conditional scan of that interval. Compare against this revision with exact controls and the same complete proof.
