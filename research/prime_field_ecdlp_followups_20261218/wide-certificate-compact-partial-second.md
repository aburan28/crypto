# Compact ties with a visible partial second miss

At 276–278 rows, stride 257 has a complete four-row second window at offset 12. Stride 263 exposes `rows − 275` rows of that window. Compare those visible rows with the equally long prefix of the offset-12 head window. A difference is direct evidence even though the rest of the stride-263 window is unavailable.

The latest complete common window starts at `rows − 267` and includes every visible row of the stride-263 second window. Its predecessor at `rows − 268` leaves the last visible row outside the witness, so it can match stride 263 while that row gives a visible second miss. The enrolled corpus uses predecessor offsets 8, 9, and 10 for both winners. It trims the 285-row fixture, restores the stride-257 tail, and then applies the [documented row changes](wide-certificate-compact-boundary-anchor.md#following-checkpoint).

The exact geometry and frozen selector checks cross both held and winning strides, both placements, all three field widths, and three seeds at each length. The acceptance study will compare the same prepared table identity and full warm-file open, verification, and close against frozen PR #235 at `2f2d24a200397f3cb2ea9aa5d860c270f6ba0ac9`. The native gate will require 216 targets at 1.25× or better and 8,319 historical cells at 0.95× or better. Caller-inclusive timings use a separate pool.

Affine replay accepted all 3,456 records in 216 streams. The independent geometry check verified the two first prefixes, each second miss, four aligned differences per long stride, the complete over-budget short proof, the distinct cold rotation, and the exclusive predecessor on all 2,376 targets. The frozen UBSan selector nominated stride 128 for every target. All 36 repository tests passed.

Frozen PR #235 completed all 648 native target observations, with 45 groups of 48 complete decisions per observation. An independent check matched their fixture, width, seed, and cap to the full cross product.

| Read cap | Observations | Minimum (µs) | Median (µs) | Maximum (µs) |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 216 | 10.939 | 12.3020 | 27.962 |
| 12,378 bytes | 216 | 12.051 | 13.8170 | 34.125 |
| 18,558 bytes | 216 | 10.826 | 12.2660 | 27.341 |

```sh
git worktree add --detach /tmp/compact-pr235 2f2d24a200397f3cb2ea9aa5d860c270f6ba0ac9
PYTHONPATH=. taskset -c 0 python3 research/prime-field-ecdlp-followups/compact-partial-second-checkpoint.py \
    --baseline /tmp/compact-pr235/research/prime-field-ecdlp-followups
```

## Selector and paired study

The bounded selector requires a complete short seed with an over-budget proof, both long first prefixes, a complete shorter second miss, and a visible longer second miss. It checks that only one long stride matches the complete predecessor and rejects competing long first prefixes. Both aligned overlaps must have exactly four differences. The selected stride still passes the existing full seed and changed-row verification. A changed row can reuse a completed arithmetic check only when its bytes match the verified seed anchor or the last verified changed row. The short path remains available when the visible comparison agrees or the predecessor does not resolve the tie.

The frozen UBSan probe verified all 2,376 target nominations, 1,296 short controls, and 14,688 stream decisions. Both slots served records in all 864 target stream and cap combinations. The 2,592 dedicated proof rejections preserved the unread input and retained state. The probe enforced 24,720 staging bytes and at most one retention attempt per refill. All 432 pipe decisions with complete files, one-byte-short bodies, and truncated final headers matched affine replay.

The probe preserved the 792 complete length-279 nominations and 8,712 later nominations. The old shortened length-278 control now nominates stride 257 because it has a visible mismatch and a complete exclusive predecessor. The other prior short controls preserve their nominations.

All 24,957 historical decisions and seven path counters matched frozen PR #235. The complete 61-, 62-, and 63-bit UBSan suites passed, including full arithmetic and broad valid and malformed stream checks.

The selector-only pilot covered 648 paired observations. Three uncapped cell medians were below 1.25×, with a minimum of 1.242144×. Reusing the exact changed row cleared all uncapped targets and left one 18,558-byte cell at 1.235785×. A second pilot of that optimization cleared all 216 cells. The two-pilot minima were 1.289109× uncapped, 1.401212× at 12,378 bytes, and 1.269662× at 18,558 bytes.

The formal study declares 11 complete native passes, `a` through `k`, and three separate caller-inclusive passes, `x` through `z`. Each contains 25,605 paired observations. Targets use 45 groups of 48 complete decisions per reader. Historical fixtures use 15 groups of 24. Reader order alternates in four-decision blocks, and each pass takes all three fixture seeds in a deterministic order. The native acceptance pool keeps every declared native observation of the frozen candidate.

```sh
export PYTHONPATH="$PWD${PYTHONPATH:+:$PYTHONPATH}"
baseline=/tmp/compact-pr235/research/prime-field-ecdlp-followups
bench=research/prime-field-ecdlp-followups/compact-third-anchor-timing.py
python3 research/prime-field-ecdlp-followups/compact-partial-second-probes.py "$baseline" --with-history
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --sanitize --checks-only --read-ahead
for label in a b c d e f g h i j k; do
    taskset -c 0 python3 "$bench" collect "$baseline" /tmp/partial-second-native "$label" \
        --partial-second --long-targets --balanced-blocks --native-blocks
done
for cap in 0 12378 18558; do
    python3 "$bench" summarize "$cap" /tmp/partial-second-native/cap"$cap"-{a,b,c,d,e,f,g,h,i,j,k}.log \
        --partial-second
done
```

For caller-inclusive timing use a separate output directory, labels `x`, `y`, and `z`, and omit `--native-blocks`.

All 36 repository tests passed. The repository's Actions budget prevented the screenshot job from starting. [Actions run](https://github.com/isogeny-labs/isogeny-labs/actions/runs/49787216895)

### Native results

The independent audit matched all 281,655 observations to the declared fixture permutations. The timed source was frozen at `7dea95b16e34e638df6c436e4504ee4c73887bd2`. Each cell uses the median of 33 conservative ratios. For reported baseline and candidate times `b` and `c` in integer nanoseconds, each ratio is `(2b−1)/(2c+1)`. All 216 new targets met 1.25× and all 8,319 historical cells met 0.95×, including all 72 targets from PR #235.

| Read cap | Target minimum | Historical minimum | PR #235 target minimum |
| --- | ---: | ---: | ---: |
| Uncapped | 1.317676× | 0.960982× | 0.962647× |
| 12,378 bytes | 1.452050× | 0.964771× | 0.984022× |
| 18,558 bytes | 1.325027× | 0.954278× | 0.983282× |

The closest historical cell was 63-bit `compactthirdearly287263-offset` at 18,558 bytes. It cleared 0.95× in 20 of 33 observations. Measurements cover synthetic streams on the Linux 6.18.64 guest with an Intel Xeon Platinum 8573C, GCC 14.2.0, and Python 3.12.14. Each pass used a single pinned logical CPU and the prepared identity through full warm-file open, verification, and close.

### Caller-inclusive results

The separate three-pass audit matched all 76,815 observations. Caller timing includes Python's table identity calculation along with file open, full native verification, and close. Across all caps, 104 of 216 caller-inclusive target medians reached 1.25× and 35 historical caller medians were below 0.95×.

| Read cap | Target minimum | Targets below 1.25× | Historical minimum | Historical cells below 0.95× |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 1.178168× | 56 | 0.930601× | 7 |
| 12,378 bytes | 1.253424× | 0 | 0.927208× | 9 |
| 18,558 bytes | 1.162100× | 56 | 0.929147× | 19 |

## Following checkpoint

At lengths 273–275 the stride-257 offset-12 second window is complete and the stride-263 window has zero visible rows. Offsets 0 and `rows − 267` still give two disjoint complete windows. With the shared first prefix at offset 4, those windows cover every row of the stride-263 aligned overlap. A stride-263 match at both cannot coexist with its four aligned differences. The stride-257 overlap extends another six rows and can support four differences while matching both witnesses.

The exploratory construction trims the existing 285-row corpus, restores the stride-257 tail from the prefix, and swaps the two existing recurrence rows at the listed positions. Use rows 0 and 2 of the original record to identify the two values before editing. Both disjoint windows match stride 257 and miss stride 263.

| Length | Later witness offset | Swapped head positions | Swapped tail positions |
| --- | ---: | --- | --- |
| 273 | 6 | 0, 1, 10, 11 | 257, 258, 271, 272 |
| 274 | 7 | 0, 11 | 257, 271, 272, 273 |
| 275 | 8 | 8 | 265, 271, 272, 273, 274 |

Independent affine replay accepted 1,728 records in 108 streams. All 1,188 target records had both first prefixes, the complete shorter second miss, exactly four changes per long stride, a complete over-budget short proof, a distinct cold rotation class, and both exclusive witnesses. The frozen selector nominated stride 128 in all 1,188 cases. A follow-up can test a bounded stride-257 proof with 108 native targets and 8,535 historical cells.
