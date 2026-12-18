# A third anchor for two fitting compact long proofs

PR #230 keeps the short nomination when two compact long overlaps fit and both second anchors miss. This fixture family adds one exact witness later in the overlap while preserving both four-change fits.

## Declared grid

Cross record lengths 289, 290, 292, and 294, both held orders of strides 257 and 263, change placements 112 and 116 or 120 and 124, and 61-, 62-, and 63-bit fields. Use caps of 0, 12,378, and 18,558 bytes for 144 timing cells. Each cell uses seeds 133–135 and the 16-record schedule from PR #230.

Keep the five cold records. In each short record, copy the six-row pattern `A, A, B, A, B, B` to offsets 0, 128, and 257, repeating it to length `rows - 257`. Draw `A` and `B` from the distinct ordinary and anchor rows of the source record. The two long expected rows agree throughout their shared overlap because the strides differ by six. Four edits beyond the first anchor windows therefore count against both fits. Use zero-based indices. To corroborate 257, replace rows 271, 277, 283, and 286 with a distinct verified row. To corroborate 263, replace rows 271, 277, 280, and 283. Both second anchors miss, and the complete third window at offset 22 matches only the rival.

Require 1.25× in each pooled target and 0.95× in each of 7,455 historical control cells, including the PR #230 targets. Check full arithmetic, both retained slots, one proof attempt per refill, 24,720 staging bytes, and unchanged unread bytes on rejection. Use affine replay and UBSan for accepted, rejected, malformed, and partial inputs. Preserve the ambiguous choice if both third anchors match, both miss, or either is incomplete. Preserve the earlier short, corroborated-rival, sole fitting rival, and distinct same-period held controls.

## Independent geometry

Affine replay accepted all 2,304 records in 144 mixed streams. The 1,584 short records matched the first prefixes at exactly strides 257 and 263, missed both complete second anchors, and had four aligned changes at each long stride. The complete short proof exceeded budget. The offset-22 window matched only the rival. All 1,584 direct PR #230 probes nominated 128. The fixture change preserved the original PR #230 cases.

The instrumented PR #230 reader matched affine acceptance on all 576 regular-file decisions across caps of 0, 37, 12,378, and 18,558 bytes. Each stream installed one cold proof. Later attempts were rejected, three or four times at 0 and 18,558 bytes, four times at 12,378 bytes, and eleven times at 37 bytes.

## PR #230 timing baseline

Build PR #230 independently at `37615680bb459a125f67f4cf25811369d5d21eda`. Use the final reader from `compile_checks` with reciprocal division and membership, exceptional reciprocal checks, tangent caching, segment policy, streaming, and read-ahead. Use this branch's `compactthirdtie` fixtures for both builds. Rotate cap order across 15 groups of eight decisions. Pool each baseline cell across its three seed medians. Timing includes opening the warm file and verifying the full stream. The baseline used CPU 1 with GCC 14.2.0 and Python 3.12.14 on an Intel Xeon Platinum 8573C.

All 144 baseline medians fell within 21.928–44.091 µs per 16-record stream.

| Rows | Held stride | Change placement | Read mode | 61 bits, µs | 62 bits, µs | 63 bits, µs |
| ---: | ---: | --- | --- | ---: | ---: | ---: |
| 289 | 257 | start | Uncapped | 35.479 | 33.993 | 34.698 |
| 289 | 257 | start | 12,378 bytes | 37.200 | 38.329 | 37.508 |
| 289 | 257 | start | 18,558 bytes | 35.014 | 34.506 | 31.339 |
| 289 | 257 | offset | Uncapped | 35.029 | 35.512 | 32.168 |
| 289 | 257 | offset | 12,378 bytes | 35.177 | 39.375 | 39.238 |
| 289 | 257 | offset | 18,558 bytes | 34.729 | 34.491 | 34.530 |
| 289 | 263 | start | Uncapped | 34.244 | 33.928 | 31.279 |
| 289 | 263 | start | 12,378 bytes | 37.337 | 39.675 | 36.945 |
| 289 | 263 | start | 18,558 bytes | 34.923 | 37.300 | 31.074 |
| 289 | 263 | offset | Uncapped | 39.036 | 34.868 | 34.623 |
| 289 | 263 | offset | 12,378 bytes | 43.760 | 37.463 | 36.201 |
| 289 | 263 | offset | 18,558 bytes | 38.125 | 35.519 | 34.742 |
| 290 | 257 | start | Uncapped | 32.654 | 34.877 | 34.804 |
| 290 | 257 | start | 12,378 bytes | 37.385 | 37.855 | 40.731 |
| 290 | 257 | start | 18,558 bytes | 31.649 | 34.729 | 35.157 |
| 290 | 257 | offset | Uncapped | 40.344 | 34.807 | 31.412 |
| 290 | 257 | offset | 12,378 bytes | 40.158 | 37.794 | 36.187 |
| 290 | 257 | offset | 18,558 bytes | 39.550 | 32.631 | 33.908 |
| 290 | 263 | start | Uncapped | 34.434 | 34.108 | 34.038 |
| 290 | 263 | start | 12,378 bytes | 37.255 | 38.183 | 34.471 |
| 290 | 263 | start | 18,558 bytes | 33.958 | 34.019 | 33.902 |
| 290 | 263 | offset | Uncapped | 35.532 | 35.305 | 31.676 |
| 290 | 263 | offset | 12,378 bytes | 38.415 | 43.379 | 39.093 |
| 290 | 263 | offset | 18,558 bytes | 34.696 | 35.128 | 34.054 |
| 292 | 257 | start | Uncapped | 39.259 | 37.512 | 37.040 |
| 292 | 257 | start | 12,378 bytes | 40.195 | 38.162 | 38.468 |
| 292 | 257 | start | 18,558 bytes | 36.656 | 38.937 | 35.370 |
| 292 | 257 | offset | Uncapped | 33.152 | 35.859 | 32.958 |
| 292 | 257 | offset | 12,378 bytes | 37.966 | 40.626 | 38.933 |
| 292 | 257 | offset | 18,558 bytes | 35.403 | 33.343 | 32.530 |
| 292 | 263 | start | Uncapped | 35.126 | 39.295 | 32.419 |
| 292 | 263 | start | 12,378 bytes | 38.016 | 40.972 | 35.220 |
| 292 | 263 | start | 18,558 bytes | 36.455 | 35.398 | 31.625 |
| 292 | 263 | offset | Uncapped | 39.013 | 34.891 | 41.667 |
| 292 | 263 | offset | 12,378 bytes | 43.294 | 37.772 | 40.891 |
| 292 | 263 | offset | 18,558 bytes | 35.896 | 35.623 | 38.409 |
| 294 | 257 | start | Uncapped | 38.516 | 37.285 | 22.188 |
| 294 | 257 | start | 12,378 bytes | 38.518 | 39.500 | 24.566 |
| 294 | 257 | start | 18,558 bytes | 34.215 | 37.001 | 21.928 |
| 294 | 257 | offset | Uncapped | 38.145 | 37.395 | 25.888 |
| 294 | 257 | offset | 12,378 bytes | 39.497 | 38.780 | 27.216 |
| 294 | 257 | offset | 18,558 bytes | 39.947 | 37.695 | 22.561 |
| 294 | 263 | start | Uncapped | 38.543 | 37.597 | 26.522 |
| 294 | 263 | start | 12,378 bytes | 37.763 | 35.173 | 27.428 |
| 294 | 263 | start | 18,558 bytes | 37.369 | 34.803 | 22.324 |
| 294 | 263 | offset | Uncapped | 44.091 | 41.492 | 25.213 |
| 294 | 263 | offset | 12,378 bytes | 38.736 | 39.789 | 27.093 |
| 294 | 263 | offset | 18,558 bytes | 40.044 | 41.203 | 28.649 |

## Selection and exact replay

The selector considers the third window only after both complete second windows miss, the complete short seed exceeds budget, and the held and sole fitting rival overlaps each have four changes. Both four-row windows at offset 22 must be complete. Only an exact match at the rival's offset-22 window can nominate that rival. A held-only match, a shared match, two misses, and a partial third window all keep the short choice. The fitting-short, corroborated-rival, sole fitting rival, and dedicated same-period held choices keep their previous priority.

The compact selector uses exact row comparisons to count the rival changes and remember their offsets. When the expected rows agree in the common overlap, the held count follows from the rival count and the changes in the earlier prefix of the tail. A small tail comparison can rule out the short seed when it already exceeds the budget. Other short candidates use the existing whole-seed comparison.

The proof checks the full seed before verifying the four changed rows from the aligned comparison. A short repeating prefix can reuse rows through exact equality after verifying the first copy. The reader uses the verified cyclic adjacency property of the retained seed to rule out a replay when too many disjoint equal pairs would need changes. Row offsets carried forward from the seed comparison are replay hints. The reader still compares all untouched spans and verifies changed rows. Storage uses the existing two slots and 24,720-byte staging array.

The first pilot cleared 1.25× at 12,378 bytes and missed that floor in both other read modes. The selected candidate reuses prechecked spans and changed-row positions. Its three-pass pilot minima were 1.227×, 1.331×, and 1.231× at caps of 0, 12,378, and 18,558 bytes, respectively. The formal comparison uses independent measurements across the full grid.

## Exact verification

The frozen selector recovered all 1,584 rival nominations. All 4,752 direct nominations covering corroborated rivals, sole fitting rivals, and same-period held proofs kept the PR #230 choices. The 1,530 direct controls included third-window ambiguity, incomplete anchors, budgets below and above four changes, and previous short, rival, and held cases.

All 8,064 targeted UBSan decisions matched affine replay at caps of 0, 37, 12,378, and 18,558 bytes. Each of 576 target streams installed and used both distinct long slots. Each of 576 over-budget controls exercised a rejected proof. The instrument checked the fixed 24,720-byte staging array, at most one attempt per refill, and preservation of unread bytes. On rejection it also compared both slots and all retained seed bytes. The controls included wrong results in several records, shortened refresh inputs, and truncated headers and bodies.

Run the full exact grid with `PYTHONPATH=. python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --sanitize --checks-only --read-ahead` from the repository root. The recorded run assigns each field width to a separate process with the same fixtures and assertions.

The full 61-, 62-, and 63-bit UBSan runs also exercised every enrolled workload against affine replay, with a wrong final result injected into each applicable stream. A separate pipe check ran 72 decisions covering valid streams, partial bodies, and partial headers at four caps with 113-byte producer writes.

The independent PR #230 and candidate instrumentation agreed on acceptance and all seven monitored path counters across 22,365 historical stream decisions. The counts are 7,893 uncapped and 7,236 for each capped mode. Each of the 432 prior distinct-period and 432 prior same-period target decisions retained and used both slots.

The probe wraps `prove_retained_period` and records the refill number and staging length at entry. It snapshots unread bytes, retained storage, and slot metadata and checks them against the post-call state. The seven counters track attempts, rejections, installs at 257, 263, and 128 rows, unread-span moves, and distinct-period co-retention. Slot use is counted at successful compact and rotated replay dispatch. An independent Python row comparison checks the anchor geometry using `verify-geometry` in the timing script.

## Matched timing

Build PR #230 at `37615680bb459a125f67f4cf25811369d5d21eda` and candidate `f584ec8` independently using the baseline flags. Load their final read-ahead readers. Each paired observation uses the same 16 records and alternates reader order over 15 groups of 24 decisions. Time opening the warm file and checking the table, headers, reads, and arithmetic replay. Pool the median of the baseline-to-candidate ratios across seeds 133–135 and all complete passes for that cap.

The uncapped grid has 893 workload kinds and each capped grid has 820. Use the list in `run()` plus `unique`, `cycle97`, and `cycle128`. In capped grids omit names beginning with `unique`, `cycle97`, `cycle128`, `alternating`, `fourth`, `half`, `long`, `refresh`, or `within`, with the `longbehindshort` family retained. This gives 144 new target cells and 7,455 historical cells.

The initial paired passes used CPUs 1, 2, and 3 on an Intel Xeon Platinum 8573C guest with a four-CPU quota, GCC 14.2.0, and Python 3.12.14. For pass or fail comparisons, reduce each recorded baseline value by 0.0005 µs and increase each candidate value by 0.0005 µs before taking the paired ratio.

### First full candidate

Each mode finished five complete passes and pooled 15 seed-level observations per cell. The two full replications per mode follow the initial three passes. Every original observation contributes to the final pool.

| Read mode | Targets | Target minimum | Historical controls | Historical minimum | PR #230 target minimum |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 48 | 1.255425× | 2,631 | 0.952937× | 0.987709× |
| 12,378 bytes | 48 | 1.345891× | 2,412 | 0.942069× | 0.976024× |
| 18,558 bytes | 48 | 1.248052× | 2,412 | 0.960839× | 0.995815× |

At 12,378 bytes, the 61-bit `span160257-all-leading-periods-start` and 62-bit `cold263-all-leading-periods-offset` controls reached 0.942069× and 0.949321×. At 18,558 bytes, the 62-bit held-257 targets for 289 rows at the start and 290 rows at the offset reached 1.248648× and 1.248052×. All PR #230 targets exceeded 0.95×. This candidate passes exact verification and misses the performance gate.

Timing varied across seed and pass. Among 111,825 historical observations, 11,287 individual ratios were below 0.95×. The lowest individual ratio was 0.175962× for 63-bit seed 133 on the uncapped `cycle128-seed-prefix-two` fixture in pass `d`. Its pooled ratio was 1.036126×. These estimates apply to the warm synthetic file grid on this guest. The measurements used a shared four-CPU guest.

### Lower-concurrency confirmation

A diagnostic used the same binaries and timed each file open with 45 groups of 48 decisions. The two 12,378-byte historical shortfalls measured 0.977255× and 0.986994×, and the two 18,558-byte target shortfalls measured 1.262151× and 1.251716×. The diagnostic covers selected cells and its observations stay outside the gate pools.

The original candidate then received three complete additional passes at each capped mode, with at most two timing workers and no sanitizer suites running. Each pair used the original group length. Each capped pool includes all 24 seed-level observations per cell.

| Read mode | Target minimum | Historical minimum | PR #230 target minimum |
| --- | ---: | ---: | ---: |
| 12,378 bytes | 1.345929× | 0.963752× | 1.002044× |
| 18,558 bytes | 1.245745× | 0.968401× | 1.003227× |

The 61-bit, 290-row, held-263 offset target remained below 1.25× at 18,558 bytes. All other target and historical cells cleared their floors in these pools.

### Second candidate

Candidate `1bf55d7` stages two maximum-size compact frames before the next refill. The retained anchor mask covers every seed row. The reader checks cyclic adjacency for compact raw slots and skips that metadata check for seeds used only in cyclic replay. Pilot comparisons moved the remaining target to 1.2645×.

The same 8,064 targeted decisions passed under UBSan, including both distinct slots, the tracked unread move on every target stream, one proof attempt per refill, and unchanged unread bytes and retained slot metadata after rejection. The study planned five passes per cap, with at most two timing workers, the same historical group sizes, and 45 groups of 48 decisions for each target observation. After three uncapped passes, eight of nine observations for the 62-bit held-257 offset target at 289 rows were below 1.25×. The planned median of 15 observations would remain below the floor even if all six remaining observations cleared it. The queued fifth pass and complete sanitizer suite for this candidate were canceled before launch. The four active or completed passes finished and all their observations are included.

| Read mode | Target minimum | Targets below 1.25× | Historical minimum | Historical cells below 0.95× | PR #230 target minimum |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 1.235570× | 12 | 0.945063× | 2 | 0.995513× |
| 12,378 bytes | 1.327296× | 0 | 0.949541× | 1 | 0.985303× |
| 18,558 bytes | 1.233884× | 7 | 0.950536× | 0 | 1.000771× |

A targeted comparison still confirmed retention and replay on all 864 earlier distinct- and same-period target decisions. Acceptance and the seven monitored counters agreed with PR #230.

### Bounded residuals and the third candidate

Candidate `db1174b` uses the three-frame compact bootstrap from `f584ec8` and a shorter exact divisibility check for certificate arithmetic. Let `p` be an odd modulus with `3 < p < 2^63` and let `n` be a certificate residual. For ordinary addition, the determinant is twice the signed area of a triangle in a rectangle of width `p - 1` and height `2(p - 1)`. Thus `|n| ≤ 2(p - 1)^2`. For point membership the products give `|n| ≤ p^2 + 2`, and the normalized exceptional addition residuals have magnitude below `p^2`.

When `p` divides `n`, those bounds give `|n / p| < 2^64`. Compute `n * p^(-1) mod 2^128` in unsigned arithmetic. It represents a signed 65-bit value exactly when its upper 64 bits are all zeroes or all ones. Conversely, if the high word has either shape, the signed lift `q` satisfies `|q| ≤ 2^64`. Both `q * p` and `n` have magnitude below `2^127`. Their congruence modulo `2^128` proves `q * p = n` over the integers.

The native UBSan probe for this arithmetic agreed on 201,844 signed residuals around random multiples and boundary values across ten odd moduli. On the matched pilot with the three-frame bootstrap, median target ratios were 1.282729×, 1.361863×, and 1.300759×. The first candidate's medians in the same pilot were 1.267398×, 1.340742×, and 1.283248×. The third candidate used the second design's group sizes and the same rounding guard. The five-pass plan stopped when the 61-bit held-257 offset target at 289 rows and 18,558 bytes had only four of twelve observations at or above 1.25×. Even three additional qualifying observations would have left fewer than the eight needed. Partial sweeps remain in the experimental logs. The table uses complete passes.

| Read mode | Complete passes | Target minimum | Historical minimum | PR #230 target minimum |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 4 | 1.237418× | 0.951112× | 0.991089× |
| 12,378 bytes | 3 | 1.317634× | 0.916708× | 0.999148× |
| 18,558 bytes | 4 | 1.231918× | 0.948434× | 0.996233× |

The candidate passed the native residual oracle, all 8,064 targeted and 72 pipe decisions, all 22,365 historical comparisons, and the full 63-bit suite before the timing stop. The 61-bit suite was already running. The 62-bit suite was canceled before launch.

### Timing diagnostics

An instrumented panel on two 61-bit target fixtures at 18,558 bytes measured five read calls in both PR #230 and the first candidate. The first candidate installed two proofs and performed zero record-stride fallback calls per stream. PR #230 made four proof attempts and six record-stride fallback calls. The instrumentation perturbs the reader. These counts describe the paths and do not enter the timing pools.

A separate open-file pairing pilot alternated readers after every four decisions. It used 21 groups of 24 decisions and preserved the same warm file, table, records, and read caps. The signed-quotient candidate's median target ratios were 1.313292× uncapped and 1.320235× at 18,558 bytes. It had one and two below-floor target cells, respectively. A descriptor-reuse pilot also compares the same native entry point, rewinding already-open warm files between decisions. That study measures the streaming reader with the file handle in place and keeps the opening cost visible in the earlier comparison.

### Alternating-block timing

Candidate `d49c27e` keeps the original divisor layout and retains the general modular reduction in the arbitrary-residual oracle. Certificate arithmetic uses the same signed 65-bit bound. A scope pilot measured the 12,378-byte repeat controls against PR #230 and recovered their pooled floor with this layout.

The new matched study preserves warm file opening and the same 16-record stream verification. Each observation alternates readers after four decisions and sums block time within each group. Six blocks per reader make a 24-decision historical group. Twelve blocks per reader make a 48-decision target group. The candidate uses 15 historical groups or 45 target groups for every seed observation. Each pass permutes fixture order deterministically, starting with seed `231000 + 31 * ord(pass_label) + cap`. Matched readers use the same fixture at every pair.

Seven passes per mode are fixed in advance. The median needs at least eleven qualifying ratios out of 21. A run may stop if the completed observations make that mathematically impossible. This comparison keeps observations from the earlier candidates in their own pools.

All seven passes completed in each mode. Every target and historical cell cleared its floor against the frozen PR #230 build.

| Read mode | Target cells | Target minimum | Historical cells | Historical minimum | PR #230 target minimum |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 48 | 1.257706× | 2,631 | 0.970581× | 0.997654× |
| 12,378 bytes | 48 | 1.352717× | 2,412 | 0.956458× | 0.981545× |
| 18,558 bytes | 48 | 1.256686× | 2,412 | 0.967979× | 1.003224× |

An independent comparison verified all 159,579 observations against the declared permutation and checked the conservative ratios with exact fractions. The weakest target was the 63-bit, 289-row, held-257 start case at 18,558 bytes. The weakest historical cell was the 63-bit `span148257-all-leading-periods-offset` at 12,378 bytes. The full pools include 272 target observations below 1.25× and 13,636 historical observations below 0.95×. The acceptance criteria apply to the median for each cell. Individual wall times can move substantially on this guest, and the comparison describes the tested caps, compiler, and synthetic workload.

On `d49c27e`, the UBSan comparison passed 201,844 bounded arithmetic oracle checks, all 8,064 targeted stream decisions, 72 short-write pipe decisions, and 22,365 historical stream decisions and counters. It independently confirmed both retained slots on 864 PR #230 target decisions. The complete 61-, 62-, and 63-bit suites and all 36 repository tests passed. GitHub reported that the Actions budget prevented the screenshots job from starting.

### Native file verification

The Python stream wrapper hashes the whole point table and crosses the native call boundary on each decision. A separate study times the native interface using the fixture's already-computed identity. The native clock includes opening and closing the warm file, checking every point in the table, reading with the requested cap, and verifying the complete stream. Both uninstrumented readers receive exactly the same table, identity, and stream. The measured workload starts with an identity prepared by the caller. The wrapper study also includes computing that identity on every decision.

The focused pilot covered ten cells around the observed timing floors and three seeds per cell. Its smallest individual ratio on the targets was 1.442404×. The uncapped 63-bit, 289-row, held-263 start case ranged from 1.465990× to 1.526957×. Keep that pilot separate from the full grid.

The native study planned five new passes named `h` through `l` per mode with the same 144 paired target cells, 7,455 historical cells, fixture seeds, group sizes, alternating blocks, and thresholds. A five-pass median needs eight qualifying ratios out of fifteen. After the seven-pass Python-wrapper comparison and the exact checks cleared every acceptance criterion, the native study stopped. The following diagnostic includes complete passes per mode. At 12,378 bytes, six historical cells fell below 0.95× across the two complete passes. The results in the preceding section use the original caller-inclusive measurement.

| Read mode | Complete native passes | Target minimum | Historical minimum | PR #230 target minimum |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 4 | 1.474706× | 0.954085× | 1.005449× |
| 12,378 bytes | 2 | 1.638280× | 0.943139× | 0.990978× |
| 18,558 bytes | 3 | 1.457121× | 0.962062× | 0.983331× |

Both studies used an x86-64 Intel Xeon Platinum 8573C guest with GCC 14.2.0 and glibc 2.41. Each worker was pinned to one CPU, and the guest had a four-CPU quota.

### Reproduce the paired grid

From the candidate root, prepare a detached PR #230 checkout at the measured commit. Run one timing pass per process pinned to a CPU available to the guest. Give every pass a unique label. Use separate cores for concurrent passes, and keep the total active workers within the guest quota.

```sh
git worktree add --detach /tmp/compact-pr230 37615680bb459a125f67f4cf25811369d5d21eda
export PYTHONPATH="$PWD${PYTHONPATH:+:$PYTHONPATH}"
bench=research/prime-field-ecdlp-followups/compact-third-anchor-timing.py
baseline=/tmp/compact-pr230/research/prime-field-ecdlp-followups
samples=/tmp/compact-third-anchor-pairs
python3 "$bench" verify-geometry
taskset -c 1 python3 "$bench" collect "$baseline" "$samples" a --long-targets --balanced-blocks
```

Collect seven independent passes named `a` through `g` for the alternating-block candidate. For the second and third candidates use their frozen sources and `--long-targets` with the original reader order. The `--cap` option lets each process vary read-mode order. For the first candidate use its frozen source and the original group lengths. Its passes `a`, `b`, and `c` covered all three modes. Passes `d` and `e` covered uncapped reads. Passes `f` through `j` covered both capped modes. The following commands check the alternating-block candidate's complete matched grid and report any cells below their respective floors.

```sh
python3 "$bench" summarize 0 "$samples"/cap0-{a,b,c,d,e,f,g}.log
python3 "$bench" summarize 12378 "$samples"/cap12378-{a,b,c,d,e,f,g}.log
python3 "$bench" summarize 18558 "$samples"/cap18558-{a,b,c,d,e,f,g}.log
```

Collect the native file timing separately, using the same frozen sources and adding `--native-blocks`. Repeat for passes `h` through `l`, then summarize those five logs per cap.

```sh
native_samples=/tmp/compact-third-anchor-native-pairs
taskset -c 1 python3 "$bench" collect "$baseline" "$native_samples" h \
    --long-targets --balanced-blocks --native-blocks
python3 "$bench" summarize 0 "$native_samples"/cap0-{h,i,j,k,l}.log
python3 "$bench" summarize 12378 "$native_samples"/cap12378-{h,i,j,k,l}.log
python3 "$bench" summarize 18558 "$native_samples"/cap18558-{h,i,j,k,l}.log
```

## Next checkpoint

Test whether an exclusive held third anchor can recover a distinct compact proof of the held stride. Keep the five cold records and the six-row recurrence in the short records. For held 257, restore row 280 and move its replacement to row 286. For held 263, restore row 286 and move its replacement to row 280. Restore from the aligned held reference and use zero-based indices. This keeps four differences at each long stride and reverses the offset-22 match.

All 1,584 exploratory short records retained both first-prefix hits, both complete second misses, and an over-budget complete short seed. The third window matched only the held stride. The aligned held seeds and their corresponding cold seeds have different distinct-row counts, which proves they belong to different rotation classes. The PR #231 selector nominated 128 on the direct probes, and affine replay accepted all 144 mixed streams. Enroll the cases and capture the matched baseline before treating the held third window as affirmative evidence.
