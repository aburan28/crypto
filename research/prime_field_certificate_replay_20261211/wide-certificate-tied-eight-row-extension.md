# A tied eight-row period extension

Use 16-record streams with distinct templates at periods 257 and 263. The early six-row motif is shared and the template tails are disjoint. Rows four, twelve, 124, 245, 202, and 171 tie. Row 186 supports only the true period. Valid changes at row zero and either `period + 217` or `period + 219` leave row 217 supporting only the rival.

The `span136`, `span148`, and `span160` series preserve a true-period match through ten rows at the named location. Of the other two windows, the earlier preserves a four-row rival match and the later preserves an eight-row rival match. The latter uses a short repeated sequence to keep the overlapping eight-row slices equal. The sequence is deliberately too short for both ten-row slices to agree. Each decoy changes a valid row within the true period's four-row copy and outside the rival's preserved copy. The offsets are 0 or 2 when the true period is 257, and 2 or 3 when it is 263.

## Baseline and acceptance criteria

Build the verifier and bindings from PR #184 at `9b84652` independently. Check the four-row, eight-row, and ten-row windows, disjoint tails, and changed rows before timing. Compare complete, short, invalid, and truncated streams against affine replay and UBSan.

The 108 target cells cross three clean locations, both template orders, both changed-row patterns, 61–63-bit fields, and the uncapped, 12,378-byte, and 18,558-byte read modes. Use seeds 133–135. Require at least 1.25× pooled target throughput and at least 95% of baseline throughput on every prior control. Test at most one two-row continuation of each surviving vote only when the eight-row tally is tied one to one. Preserve full seed and record verification, at most one complete proof attempt per actual refill, and the 24,720-byte staging array.

## Independent baseline

Built PR #184's verifier and bindings separately with GCC 14.2.0, read-ahead, the segment row policy, reciprocal arithmetic, point membership, exceptional-case reciprocals, and tangent caching. Timed warm files on CPU 2. Each seed observation is the median of 15 groups of eight decisions. The table gives seed ranges in microseconds per 16-record stream.

| Clean row | First period | Changed-row pattern | Bits | Uncapped | 12,378 bytes | 18,558 bytes |
| ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 136 | 257 | start | 61 | 57.981–60.277 | 64.335–68.196 | 63.905–67.835 |
| 136 | 257 | start | 62 | 57.659–61.361 | 65.507–66.337 | 61.973–64.029 |
| 136 | 257 | start | 63 | 59.496–73.761 | 65.745–66.748 | 61.715–64.439 |
| 136 | 257 | offset | 61 | 59.514–59.688 | 63.399–65.941 | 63.833–64.079 |
| 136 | 257 | offset | 62 | 57.629–59.627 | 65.175–65.508 | 61.837–64.132 |
| 136 | 257 | offset | 63 | 59.121–64.364 | 65.380–69.255 | 62.589–63.827 |
| 136 | 263 | start | 61 | 59.207–60.569 | 65.712–66.795 | 62.210–66.118 |
| 136 | 263 | start | 62 | 57.766–60.391 | 65.701–66.087 | 62.644–64.201 |
| 136 | 263 | start | 63 | 59.132–60.061 | 65.630–65.708 | 63.822–66.872 |
| 136 | 263 | offset | 61 | 57.463–60.311 | 63.877–66.319 | 64.404–64.796 |
| 136 | 263 | offset | 62 | 59.605–60.841 | 65.552–72.429 | 62.449–64.757 |
| 136 | 263 | offset | 63 | 59.383–59.665 | 64.552–65.996 | 63.388–66.638 |
| 148 | 257 | start | 61 | 57.904–60.099 | 65.465–67.538 | 63.747–64.306 |
| 148 | 257 | start | 62 | 57.637–59.615 | 65.424–65.982 | 62.211–63.554 |
| 148 | 257 | start | 63 | 59.503–60.197 | 64.084–67.905 | 63.399–64.302 |
| 148 | 257 | offset | 61 | 58.535–59.665 | 65.384–66.935 | 63.705–64.054 |
| 148 | 257 | offset | 62 | 57.752–59.751 | 65.313–66.766 | 61.965–63.800 |
| 148 | 257 | offset | 63 | 59.778–63.830 | 63.887–67.432 | 63.716–65.809 |
| 148 | 263 | start | 61 | 59.699–62.224 | 65.743–66.854 | 62.512–64.220 |
| 148 | 263 | start | 62 | 57.892–59.688 | 65.684–65.747 | 63.766–64.193 |
| 148 | 263 | start | 63 | 59.467–59.832 | 65.507–67.664 | 62.731–64.897 |
| 148 | 263 | offset | 61 | 58.189–59.560 | 65.929–66.022 | 64.093–66.541 |
| 148 | 263 | offset | 62 | 59.340–60.194 | 66.027–66.354 | 63.934–64.601 |
| 148 | 263 | offset | 63 | 57.699–60.181 | 65.532–66.231 | 64.115–64.309 |
| 160 | 257 | start | 61 | 59.376–62.322 | 65.582–67.449 | 63.867–69.246 |
| 160 | 257 | start | 62 | 57.742–59.965 | 65.102–65.738 | 62.154–63.792 |
| 160 | 257 | start | 63 | 59.553–59.880 | 65.137–65.581 | 63.792–64.207 |
| 160 | 257 | offset | 61 | 57.621–61.617 | 65.763–71.869 | 62.355–67.707 |
| 160 | 257 | offset | 62 | 57.840–60.262 | 64.219–65.897 | 61.765–63.906 |
| 160 | 257 | offset | 63 | 57.811–61.847 | 64.160–72.075 | 63.630–73.920 |
| 160 | 263 | start | 61 | 57.923–59.559 | 65.611–65.987 | 63.416–65.297 |
| 160 | 263 | start | 62 | 59.477–59.907 | 65.436–65.998 | 61.940–63.842 |
| 160 | 263 | start | 63 | 59.507–60.928 | 64.729–66.676 | 63.808–66.753 |
| 160 | 263 | offset | 61 | 57.744–62.436 | 66.481–70.714 | 63.982–65.121 |
| 160 | 263 | offset | 62 | 57.757–59.666 | 65.795–66.156 | 62.593–64.498 |
| 160 | 263 | offset | 63 | 57.590–60.307 | 65.939–67.228 | 62.571–64.262 |

The 108 cell medians ranged from 58.144 to 67.831 µs. The first preflight found that a reused span length overlapped the sampled template ranges and stopped before collecting timings. After the correction, all 1,728 records matched the declared changed rows, earlier comparison geometry, and four-row, eight-row, and ten-row evidence. The two template tails were disjoint. A separate UBSan build agreed with affine replay across all three caps on the complete valid stream, a short valid first record, an invalid sum at the end of the ten-row match, a partial header, and a partial body.

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Fresh processes varied library load order across passes. Passes a, b, and c ran on CPU 2. Passes d and e ran on CPU 1 after the uncapped exact suite finished. The five-vCPU host had a four-CPU cgroup budget. The two capped exact suites shared CPU 3 while timing workers occupied their own pinned cores. The pooled ratio is the median of 15 paired baseline-to-candidate ratios across three seeds and 5 passes. Timing includes opening the file, hashing, membership, reads, framing, and replay. GCC 14.2.0 and Python 3.12.14 ran on an x86-64 KVM guest with an Intel Xeon Platinum 8573C.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `9b84652` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, later-separator, overlapping-period, tied-later-window, masked-witness, misleading-first-witness, misleading-later-witness, unresolved-third-window, moving-witness, misleading-scan, and short-window-majority cases. The uncapped grid uses all earlier workloads.

| Read mode | Clean row | First period | Changed-row pattern | #184, µs | Two-row continuation, µs | Throughput ratio |
| --- | --- | ---: | --- | ---: | ---: | ---: |
| Uncapped | 136 | 257 | start | 60.230–60.804 | 28.519–29.124 | 2.156–2.169× |
| Uncapped | 136 | 257 | offset | 60.222–61.791 | 29.272–30.424 | 2.111–2.165× |
| Uncapped | 136 | 263 | start | 60.252–61.285 | 28.245–28.733 | 2.142–2.175× |
| Uncapped | 136 | 263 | offset | 60.377–62.595 | 28.525–29.466 | 2.133–2.211× |
| Uncapped | 148 | 257 | start | 60.271–60.952 | 28.342–28.796 | 2.156–2.165× |
| Uncapped | 148 | 257 | offset | 59.950–60.764 | 28.326–28.936 | 2.146–2.184× |
| Uncapped | 148 | 263 | start | 59.901–60.988 | 28.041–29.945 | 2.138–2.181× |
| Uncapped | 148 | 263 | offset | 61.096–62.610 | 28.482–29.087 | 2.164–2.223× |
| Uncapped | 160 | 257 | start | 60.275–60.949 | 28.311–28.936 | 2.126–2.181× |
| Uncapped | 160 | 257 | offset | 60.637–61.422 | 28.413–29.789 | 2.141–2.168× |
| Uncapped | 160 | 263 | start | 60.235–60.388 | 28.733–30.033 | 2.151–2.175× |
| Uncapped | 160 | 263 | offset | 60.621–61.173 | 28.631–29.024 | 2.141–2.171× |
| 12,378 bytes | 136 | 257 | start | 66.557–67.280 | 23.359–23.610 | 2.873–2.925× |
| 12,378 bytes | 136 | 257 | offset | 67.345–67.700 | 23.530–24.462 | 2.836–2.901× |
| 12,378 bytes | 136 | 263 | start | 67.070–67.797 | 23.365–23.958 | 2.880–2.939× |
| 12,378 bytes | 136 | 263 | offset | 67.397–67.805 | 23.488–23.830 | 2.858–2.897× |
| 12,378 bytes | 148 | 257 | start | 66.987–67.419 | 23.398–23.704 | 2.888–2.897× |
| 12,378 bytes | 148 | 257 | offset | 66.579–69.563 | 23.370–23.505 | 2.865–2.963× |
| 12,378 bytes | 148 | 263 | start | 67.544–68.570 | 23.442–23.547 | 2.885–2.947× |
| 12,378 bytes | 148 | 263 | offset | 67.002–67.764 | 23.555–23.809 | 2.855–2.883× |
| 12,378 bytes | 160 | 257 | start | 67.117–68.075 | 23.481–24.096 | 2.872–2.917× |
| 12,378 bytes | 160 | 257 | offset | 67.242–67.419 | 23.471–24.299 | 2.882–2.905× |
| 12,378 bytes | 160 | 263 | start | 67.152–69.316 | 23.336–23.413 | 2.886–2.963× |
| 12,378 bytes | 160 | 263 | offset | 67.497–68.134 | 23.624–24.092 | 2.870–2.895× |
| 18,558 bytes | 136 | 257 | start | 65.740–67.224 | 23.570–24.333 | 2.802–2.875× |
| 18,558 bytes | 136 | 257 | offset | 65.123–66.315 | 23.779–24.439 | 2.758–2.793× |
| 18,558 bytes | 136 | 263 | start | 65.391–66.532 | 23.942–24.504 | 2.764–2.848× |
| 18,558 bytes | 136 | 263 | offset | 65.420–66.235 | 23.942–24.156 | 2.779–2.828× |
| 18,558 bytes | 148 | 257 | start | 65.567–67.037 | 23.903–24.885 | 2.816–2.838× |
| 18,558 bytes | 148 | 257 | offset | 65.333–67.762 | 23.485–23.913 | 2.769–2.867× |
| 18,558 bytes | 148 | 263 | start | 66.100–69.221 | 23.890–24.296 | 2.809–2.850× |
| 18,558 bytes | 148 | 263 | offset | 65.435–66.592 | 23.674–24.785 | 2.798–2.808× |
| 18,558 bytes | 160 | 257 | start | 64.677–70.864 | 23.639–24.262 | 2.783–3.046× |
| 18,558 bytes | 160 | 257 | offset | 65.327–66.795 | 23.545–24.898 | 2.780–2.826× |
| 18,558 bytes | 160 | 263 | start | 65.438–67.435 | 23.543–23.869 | 2.796–2.857× |
| 18,558 bytes | 160 | 263 | offset | 65.159–66.178 | 24.034–25.297 | 2.779–2.820× |

All 108 target cells reached **2.111–3.046×** pooled throughput. The lowest pooled control was 0.981×. The lowest individual control median was 0.564×. Of 6,135 individual control medians, 33 fell below 0.95×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #184 |
| --- | ---: | ---: |
| Uncapped | 555 | 0.985× |
| 12,378 bytes | 336 | 0.981× |
| 18,558 bytes | 336 | 0.990× |

## Two-row continuation and proof bounds

The existing scan and four-row extension establish the eight-row votes. A nonempty tie can contain only one surviving vote for each nominee because the short tally was one to two. Only those two surviving votes are considered for continuation. The continuation checks the next two rows for each nominee and runs only when the full scan band stays clear of the earlier probe. Only an exclusive continuation for the earlier nominee replaces the prior choice. Both matches, both misses, and an unavailable continuation keep that choice.

The retained replay and seed proof use the same limits as PR #184. No bytes are added to the 24,720-byte staging array. The instrumented UBSan probe checked all three clean locations, both template orders, tied and missing continuations, and longer evidence favoring the rival. It checked at most one complete seed proof attempt per actual refill, both retained templates, exact five-row retained replay, overlap, valid shorter recurrences, rejected hints, and short and partial pipe reads.

All 1,620 sampled prior streams matched PR #184's proof, staging, window, and exact five-row replay counters. None entered the two-row continuation. The matched libraries had byte-identical ordinary `.text` and the same verifier entry address.

The initial fallback fixture put a changed row in a neighboring rival's short match. Moving the change to the unshifted source suffix preserved both the short and eight-row tallies. The full affine and UBSan suites were rerun on the corrected fixtures and all passed, along with 53 unit tests. Reproduce the suites with `--read-ahead --sanitize --checks-only --timing-chunk-cap CAP` for each cap.

## Next checkpoint

Construct a tie that persists through ten rows. Check whether the complete overlap admits at most four exact mismatches for each nominee, stopping as soon as the fifth mismatch is found. Use the filter only after the tied continuation and keep the existing complete proof.
