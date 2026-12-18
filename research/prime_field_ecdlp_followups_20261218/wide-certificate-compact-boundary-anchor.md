# Offset-11 compact boundary checkpoint

At length 279, the offset-12 second windows for strides 257 and 263 both fit. In this corpus both miss. The preceding offset-11 windows share the first three rows of those second windows and exchange the final row for an earlier row. A complete exclusive match can therefore coexist with both complete second misses.

The synthetic records restore the stride-257 tail and vary four exact rows. To favor stride 257, use rows 265, 266, 272, and 275. The change at 272 is beyond its offset-11 window and inside its second window. The change at 275 hits both windows for stride 263. To favor stride 263, use rows 265, 266, 271, and 278. The change at 278 is beyond its offset-11 window and inside its second window. The change at 271 hits both windows for stride 257.

The enrolled corpus crosses both held assignments, both winners, two placements, three fields, and three seeds. Affine replay accepted all 1,152 records in 72 streams. All 792 target records had both first prefixes, two complete second misses, exactly four aligned differences per stride, a complete over-budget short proof, and an exclusive offset-11 window. Different distinct-row counts separate the cold and short rotation classes. Instrumented PR #234 nominated 128 on all 792 short records. All 36 repository tests passed.

The matched comparison freezes PR #234 at `d3fe8ece8ecf091d6c68c45be5b3ea18844a7010`. It declares 72 native target cells at 1.25× and 8,247 historical cells at 0.95×. Both builds use the same prepared identity and full warm-file open, verification, and close. The caller-inclusive study uses a separate pool.

The frozen baseline accepted every stream and completed 216 native seed observations. Each observation is the median of 45 groups of 48 decisions. The fixture, field-width, seed, and cap tuples matched the full declared cross product.

| Read cap | Observations | Minimum (µs) | Median (µs) | Maximum (µs) |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 72 | 11.196 | 11.5595 | 12.869 |
| 12,378 bytes | 72 | 12.597 | 13.0675 | 15.012 |
| 18,558 bytes | 72 | 11.205 | 11.4975 | 13.094 |

```sh
git worktree add --detach /tmp/compact-pr234 d3fe8ece8ecf091d6c68c45be5b3ea18844a7010
PYTHONPATH=. python3 research/prime-field-ecdlp-followups/compact-boundary-anchor-checkpoint.py \
    --baseline /tmp/compact-pr234/research/prime-field-ecdlp-followups
```

## Selector and matched study

The selector uses offset 11 when length 279 makes the latest common window the already-missed offset-12 window. It requires the same two complete second misses, fitting long strides, and four aligned differences per stride as the later compact-window tie path. The selected stride still passes the existing exact seed and changed-row checks before retention. Shared or absent offset-11 evidence keeps the short choice. At lengths below 279 the second window for stride 263 is incomplete and the boundary branch keeps the short choice.

The first native target pilot covered all 72 cells and 216 paired seed observations. All targets cleared 1.25×, with conservative minima of 1.318787× uncapped, 1.449047× at 12,378 bytes, and 1.316442× at 18,558 bytes. The exact probe verified 792 positive nominations, 432 short controls, and 4,896 targeted stream decisions. Both slots served records in 288 cases. The 576 dedicated rejection checks preserved their unread bytes and retained state.

The same probe preserved 8,712 nominations from the previous complete-window studies and 2,520 earlier short controls. A separate pipe check sent complete files, one-byte-short bodies, and truncated final headers in 113-byte writes across both held assignments, both winners, and three field widths. All 144 UBSan decisions matched affine replay.

All 24,741 historical stream decisions and seven path counters matched frozen PR #234. The repository's Actions budget prevented the screenshot job from starting. [Actions run](https://github.com/isogeny-labs/isogeny-labs/actions/runs/49771798210)

The complete 61-, 62-, and 63-bit UBSan suites passed, including the exhaustive arithmetic checks and the broad valid and malformed fixture sweeps. All 36 repository tests passed.

The formal protocol fixes 11 complete native passes, `a` through `k`, and three separate caller-inclusive passes, `x` through `z`. Each pass contains 24,957 paired observations. Targets use 45 groups of 48 decisions per reader and historical fixtures use 15 groups of 24. Reader order alternates in four-decision blocks. Each pass uses a deterministic fixture permutation and includes all three seeds. The acceptance pool includes every native observation. The 11-pass pool was declared before collection to account for the timing variation seen in PRs #233 and #234.

The measurements use GCC 14.2.0 and Python 3.12.14 on a Linux 6.18.64 guest with an Intel Xeon Platinum 8573C. Each pass is pinned to one logical CPU.

```sh
export PYTHONPATH="$PWD${PYTHONPATH:+:$PYTHONPATH}"
baseline=/tmp/compact-pr234/research/prime-field-ecdlp-followups
bench=research/prime-field-ecdlp-followups/compact-third-anchor-timing.py
python3 research/prime-field-ecdlp-followups/compact-latest-anchor-probes.py \
    "$baseline" --boundary-window --with-history
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --sanitize --checks-only --read-ahead
for label in a b c d e f g h i j k; do
    taskset -c 0 python3 "$bench" collect "$baseline" /tmp/boundary-native "$label" \
        --boundary-window --long-targets --balanced-blocks --native-blocks
done
for cap in 0 12378 18558; do
    python3 "$bench" summarize "$cap" /tmp/boundary-native/cap"$cap"-{a,b,c,d,e,f,g,h,i,j,k}.log --boundary-window
done
```

For caller-inclusive timing use a separate output directory, labels `x`, `y`, and `z`, and omit `--native-blocks`.

### Native results

The independent audit matched all 274,527 observations from the frozen candidate `2aaed5d92d9c3a8c317ff43ddc89f0482b54c13f` to the declared per-cap fixture permutations. It computed conservative ratios as exact fractions. For reported baseline and candidate times `b` and `c` in integer nanoseconds, the ratio is `(2b−1)/(2c+1)`. Each cell uses the median of its 33 ratios. All 72 targets met 1.25× and all 8,247 historical cells met 0.95×, including the 360 targets introduced in PR #234.

| Read cap | Target minimum | Historical minimum | PR #234 target minimum |
| --- | ---: | ---: | ---: |
| Uncapped | 1.366797× | 0.954102× | 0.957733× |
| 12,378 bytes | 1.501049× | 0.958910× | 0.958910× |
| 18,558 bytes | 1.365377× | 0.962552× | 0.970395× |

The lowest historical median was for 61-bit `cycle128-all-leading-periods-start` uncapped, where 20 of 33 ratios cleared 0.95×. The 62-bit `compactthirdlatest284263263-start` at 12,378 bytes had a median of 0.943703× after eight passes. Its median reached 0.958910× in the declared full pool, where 21 of 33 ratios cleared 0.95×. These timing results cover the tested guest, synthetic streams, prepared table identity, and warm files.

### Caller-inclusive results

The separate three-pass audit matched 74,871 observations. It includes the Python wrapper and per-decision table identity calculation along with file open, native verification, and close. The 1.25× target floor was reached by 29 of 72 caller-inclusive cells. Across the three caps, 80 historical caller-inclusive cells fell below 0.95×.

| Read cap | Target minimum | Targets below 1.25× | Historical minimum | Historical cells below 0.95× |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 1.194081× | 20 | 0.900665× | 22 |
| 12,378 bytes | 1.275505× | 0 | 0.921926× | 25 |
| 18,558 bytes | 1.202617× | 23 | 0.910763× | 33 |

## Following checkpoint

At lengths 276–278, the stride-263 second window exposes one to three rows. The longest stride's latest complete common witness covers all of those visible rows. A match there cannot coexist with a visible second-window mismatch for that stride. The immediately preceding common window leaves the last visible row available for evidence and starts at offset 8, 9, or 10.

The exploratory corpus trims the existing 285-row stream and restores the stride-257 tail before applying the following changes. Take the replacement from row 271 of the original short record. The prefix positions are essential where a candidate window overlaps the other stride's first prefix.

| Length | Winning stride | Changed prefix positions | Changed tail positions |
| --- | ---: | --- | --- |
| 276 | 257 | none | 271, 272, 273, 275 |
| 277 | 257 | none | 265, 271, 272, 276 |
| 278 | 257 | none | 265, 266, 272, 275 |
| 276 | 263 | 0, 1, 12 | 265 |
| 277 | 263 | none | 265, 266, 271, 276 |
| 278 | 263 | 10, 16, 20 | 265, 266, 271, 273, 277 |

The independent checks accepted all 3,456 affine records in 216 streams. All 2,376 short records had both first prefixes, a complete shorter second miss, a visible mismatch in the partial longer second window, exactly four aligned differences per stride, an over-budget complete short proof, a cold seed in a different rotation class, and an exclusive complete predecessor. Frozen PR #235 nominated stride 128 in all 2,376 cases. A follow-up can test bounded exact retention under those visible mismatches with 216 native targets and 8,319 historical cells.
