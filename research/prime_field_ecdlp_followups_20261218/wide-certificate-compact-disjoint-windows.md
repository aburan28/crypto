# Compact ties with two disjoint earlier windows

At lengths 273–275, the stride-257 second window at offset 12 is complete and misses. The stride-263 second window starts at row 275 and has zero visible rows. Both strides still have complete four-row windows at offset 0 and at the latest common offset, `rows − 267`. The latter offset is 6, 7, or 8, so the two windows are disjoint.

For stride 263, the two windows and the shared first prefix at offset 4 cover every aligned comparison from row 0 through `rows − 264`. Matching all three would leave zero aligned differences. Stride 257 has six additional comparisons and admits exactly four differences while matching both disjoint windows. The public checkpoint verifies the coverage identity at each length and checks the [construction from PR #236](wide-certificate-compact-partial-second.md#following-checkpoint) by affine replay.

The native study freezes PR #236 at `80d484a4848d54f55e0a61fe7d5fde7300c5dce7`. The target pool will require all 108 cell medians at 1.25× or higher. The historical floor is 0.95× across 8,535 cells. Both readers receive the same prepared table identity and perform full warm-file open, verification, and close. Caller timing uses a separate pool.

Affine replay accepted all 1,728 records in 108 streams. All 1,188 targets had two exclusive disjoint witnesses, both first prefixes, exactly four aligned differences per long stride, a complete over-budget short proof, and a different cold rotation class. The frozen UBSan selector nominated 128 on every target. All 36 repository tests passed.

Frozen PR #236 accepted every stream in all 324 native seed observations. Each observation used 45 groups of 48 complete decisions, and the fixture, width, seed, and cap identities matched the full cross product.

| Read cap | Observations | Minimum (µs) | Median (µs) | Maximum (µs) |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 108 | 10.796 | 13.5380 | 15.384 |
| 12,378 bytes | 108 | 12.149 | 15.6765 | 18.854 |
| 18,558 bytes | 108 | 10.887 | 13.5125 | 21.472 |

```sh
git worktree add --detach /tmp/compact-pr236 80d484a4848d54f55e0a61fe7d5fde7300c5dce7
PYTHONPATH=. taskset -c 0 python3 research/prime-field-ecdlp-followups/compact-disjoint-window-checkpoint.py \
    --baseline /tmp/compact-pr236/research/prime-field-ecdlp-followups
```

## Selector and paired study

The selector uses both earlier matches only at lengths 273–275, with both first prefixes and a complete shorter second miss. Both earlier windows must miss stride 263. Competing long first prefixes or a fitting short proof keep the existing selection. The two long overlaps must each have exactly four differences. The successful nomination still needs the full aligned seed proof and exact verification of every changed tail row before the retained slot changes.

The frozen UBSan probe checked 1,188 nominations, 648 short controls, and 7,488 targeted stream decisions. Both retained slots served records in 432 stream and cap combinations. Each of 1,440 dedicated proof rejections preserved unread bytes and retained state, with no more than one attempt per refill and 24,720 fixed staging bytes. The rejections included a corrupted displaced row paired with its identically corrupted witness copy. All 216 complete, truncated-header, and truncated-body pipe decisions matched affine replay.

The frozen probe preserved the earlier 2,376 visible-partial, 792 complete length-279, and 8,712 later nominations. All 25,605 historical stream decisions and seven path counters matched frozen PR #236. All three complete UBSan field sweeps passed, including full arithmetic and broad valid and malformed stream checks. All 36 repository tests passed. The repository's Actions budget prevented the screenshot job from starting. [Actions run](https://github.com/isogeny-labs/isogeny-labs/actions/runs/49804389068)

The first 324-observation matched pilot found nine length-275 target medians below 1.25×. All nine held stride 263. The slowest uncapped and 18,558-byte medians were 1.209149× and 1.222836×. At length 275, the six-row seed pattern can have one displaced row in its second block. The exact fast path checks both full copies and the other five rows by byte comparison, verifies the entire first block, and checks the displaced row arithmetically. A second 324-observation pilot cleared all 108 cells. Conservative minima were 1.274775× uncapped, 1.394243× at 12,378 bytes, and 1.275140× at 18,558 bytes.

The formal study declares 11 complete native passes, `a` through `k`, and three separate caller-inclusive passes, `x` through `z`. Each contains 25,929 paired observations. Targets use 45 groups of 48 complete decisions per reader. Historical fixtures use 15 groups of 24. Reader order alternates in four-decision blocks, and every pass has a deterministic fixture order across all three seeds. The acceptance pool keeps every native observation from the declared eleven passes.

```sh
export PYTHONPATH="$PWD${PYTHONPATH:+:$PYTHONPATH}"
baseline=/tmp/compact-pr236/research/prime-field-ecdlp-followups
bench=research/prime-field-ecdlp-followups/compact-third-anchor-timing.py
python3 research/prime-field-ecdlp-followups/compact-disjoint-window-probes.py "$baseline" --with-history
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --sanitize --checks-only --read-ahead
for label in a b c d e f g h i j k; do
    taskset -c 0 python3 "$bench" collect "$baseline" /tmp/disjoint-native "$label" \
        --disjoint-windows --long-targets --balanced-blocks --native-blocks
done
for cap in 0 12378 18558; do
    python3 "$bench" summarize "$cap" /tmp/disjoint-native/cap"$cap"-{a,b,c,d,e,f,g,h,i,j,k}.log \
        --disjoint-windows
done
```

For caller-inclusive timing use a separate output directory, labels `x`, `y`, and `z`, and omit `--native-blocks`.

### Original eleven native passes

An independent audit matched all 285,219 observations to the declared fixture permutations. The timed source was frozen at `57b688994d5cbf79bad2804f74f6ddc5ce52a95c`. Each cell uses the median of 33 conservative ratios. For the reported baseline and candidate times `b` and `c` in integer nanoseconds, each ratio is `(2b−1)/(2c+1)`. All 108 target cells reached 1.25× and all 216 former PR #236 target cells reached 0.95×. Six of 8,535 historical cells missed 0.95×. Five cleared the floor on 16 of 33 observations, and `extramiss263-all-leading-periods-start` cleared it on 15 of 33.

| Read cap | Target minimum | Historical minimum | Historical cells below 0.95× | PR #236 target minimum |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 1.300552× | 0.950385× | 0 | 0.973513× |
| 12,378 bytes | 1.436626× | 0.945119× | 1 | 0.972834× |
| 18,558 bytes | 1.309023× | 0.941651× | 5 | 0.952531× |

| Read cap | Field width | Historical fixture below 0.95× | Median |
| --- | ---: | --- | ---: |
| 12,378 bytes | 63 | `compactthirdlatest281257263-offset` | 0.945119× |
| 18,558 bytes | 62 | `heldlongbudget317257-start` | 0.941651× |
| 18,558 bytes | 63 | `extramiss263-all-leading-periods-start` | 0.943613× |
| 18,558 bytes | 61 | `compactrivalbudget280263-start` | 0.948357× |
| 18,558 bytes | 63 | `lose160263-all-leading-periods-start` | 0.949362× |
| 18,558 bytes | 62 | `compactthirdlatest283257257-start` | 0.949635× |

### Calibration and replication protocol

The diagnostic selected every shortfall after the original eleven passes. It used the same frozen builds, prepared identity, and warm files, and paired the baseline with itself as a control. It ran all three seeds with eleven repetitions per seed and 45 groups of 48 decisions per reader. Comparison order and reader order were randomized. Each repeated baseline-to-candidate median cleared 0.95×. All 33 constituent ratios were retained per cell and comparison. The same-source controls still show individual observations below the floor, with two to eight shortfalls per cell.

| Cap | Width | Fixture | Same-source median | Baseline-to-candidate median |
| --- | ---: | --- | ---: | ---: |
| 12,378 | 63 | `compactthirdlatest281257263-offset` | 1.001548× | 1.006734× |
| 18,558 | 61 | `compactrivalbudget280263-start` | 1.007120× | 0.987574× |
| 18,558 | 62 | `compactthirdlatest283257257-start` | 0.994983× | 0.988055× |
| 18,558 | 62 | `heldlongbudget317257-start` | 0.998308× | 1.011010× |
| 18,558 | 63 | `extramiss263-all-leading-periods-start` | 0.996837× | 0.997855× |
| 18,558 | 63 | `lose160263-all-leading-periods-start` | 1.006870× | 0.999271× |

The first replication predeclared three complete native passes, `l`, `m`, and `n`, with the same frozen sources, full workload grid, three caps, and paired timing groups. Each pass used a pinned logical CPU. Reproduce it with the earlier collection command using the three new labels, then summarize those logs alone and together with the original eleven passes. The six-cell diagnostics stay outside those pools.

### First full-grid replication

The three new passes match all 77,787 observations to the declared fixture permutations. All 108 new target cells clear 1.25× in that pool. In the combined 363,006 observations, the six original shortfalls reach 0.95×. Two different historical cells fall below the floor. The uncapped `laterextramiss263-all-leading-periods-start` with width 61 reaches 0.935061×, with 19 of 42 ratios at or above 0.95×. The 18,558-byte `compactthirdpartial277257257-start` with width 62 reaches 0.949478×, with 20 of 42 qualifying ratios.

| Read cap | Replication target minimum | Replication historical minimum | Replication historical cells below 0.95× | Combined target minimum | Combined historical minimum | Combined historical cells below 0.95× |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 1.309122× | 0.818527× | 262 | 1.306889× | 0.935061× | 1 |
| 12,378 bytes | 1.409234× | 0.804259× | 256 | 1.440676× | 0.957196× | 0 |
| 18,558 bytes | 1.283832× | 0.855621× | 147 | 1.311964× | 0.949478× | 1 |

The same diagnostic protocol gave baseline-to-candidate medians of 0.998722× and 1.001377× for those two cells. Baseline-with-itself medians were 1.002294× and 0.989853×. The former fixture has 512 rows in every record and cannot enter the new 273–275-row selector. Both fixtures also retain their historical path counters.

### Second full-grid replication protocol

The next fixed pool contains five complete native passes, `o` through `s`, for all 8,643 cells. It uses the same frozen baseline and candidate builds, all three seeds, and the same paired group sizes and permutations derived from the pass labels. The analysis preserves each round and reports the five new passes alone and the combined nineteen passes. Calibration remains external to all acceptance pools. Reproduce with the prior collection command and the five new labels.

### Second replication and combined native results

The five new passes match all 129,645 observations to the declared fixture permutations. All 108 new targets pass in that pool. The combined audit matches all 492,651 observations and uses the median of 57 ratios per cell. All 108 new targets and 8,535 historical cells clear their respective floors, including all 216 PR #236 targets. The previously flagged uncapped cell reaches 0.957626× with 31 of 57 qualifying ratios. The 18,558-byte `compactthirdpartial277257257-start` and `heldlongbudget317257-start` cells for width 62 reach 0.970062× and 0.961516×, respectively, with 31 and 30 qualifying ratios.

| Read cap | Second replication target minimum | Second replication historical minimum | Second replication historical cells below 0.95× | Combined target minimum | Combined historical minimum | Combined PR #236 minimum |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 1.274944× | 0.932496× | 21 | 1.300552× | 0.957626× | 0.973267× |
| 12,378 bytes | 1.430252× | 0.923289× | 9 | 1.440314× | 0.964282× | 0.980532× |
| 18,558 bytes | 1.301842× | 0.928101× | 27 | 1.314061× | 0.960181× | 0.960311× |

Historical timing is sensitive to the pool. The original eleven passes and the combined fourteen passes each have their own historical shortfalls. The nineteen-pass result covers this Linux 6.18.64 guest with an Intel Xeon Platinum 8573C, GCC 14.2.0, Python 3.12.14, synthetic streams, and the prepared-identity warm-file path.

### Caller-inclusive results

The separate three-pass audit matched all 77,787 observations. Caller timing includes the Python wrapper and per-decision table identity calculation with file open, full native verification, and close. Across all caps, 83 of 108 caller-inclusive target cells reached 1.25× and 120 historical caller cells were below 0.95×.

| Read cap | Target minimum | Targets below 1.25× | Historical minimum | Historical cells below 0.95× |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 1.155784× | 12 | 0.912496× | 37 |
| 12,378 bytes | 1.243088× | 2 | 0.908810× | 30 |
| 18,558 bytes | 1.174353× | 11 | 0.920441× | 53 |

## Following checkpoint

At length 272 the stride-257 second window exposes three rows, and stride 263 still exposes zero. The visible comparison is sufficient to establish a stride-257 second miss when those three rows differ from their head slice. The latest common complete window starts at offset 5 and remains disjoint from offset 0. Both windows and the shared first prefix again cover the entire nine-row stride-263 overlap. At length 271 the latest common offset is 4, which is the already-shared first prefix.

Trim the 285-row corpus to 272, restore the stride-257 tail, and swap the two recurrence rows at head offsets 0, 1, 10, and 11 and tail positions 257, 258, 266, and 271. Independent replay accepted 576 affine records in 36 streams. All 396 targets had both first prefixes, a visible stride-257 second miss, zero visible stride-263 second rows, exactly four aligned differences per stride, a complete over-budget short proof, and the two disjoint exclusive windows. The frozen selector nominated 128 on each. A follow-up can test the exact stride-257 nomination with 36 native targets and 8,643 historical cells.
