# Compact ties with a visible shorter second miss

At length 272, the stride-257 second window at offset 12 exposes rows 269–271. Comparing those three rows with head rows 12–14 establishes a miss when they differ. The stride-263 second window starts at row 275 and exposes zero rows.

Both strides have complete four-row windows at offsets 0 and 5. For stride 263, their aligned indices are 0–3 and 5–8. The shared first prefix covers 4–7, so matching all three windows would account for all nine aligned indices and leave zero differences. The construction instead gives four aligned differences at each stride and both complete exclusive matches to stride 257. It uses the [length-272 row swaps from PR #237](wide-certificate-compact-disjoint-windows.md#following-checkpoint).

The acceptance study freezes PR #237 at `88e202fcad49cd7c05791ae7788dbff7a904ebbb`. It will compare 36 target cells against 1.25× and 8,643 historical cells against 0.95×. Both readers use the same prepared table identity and perform full warm-file open, verification, and close. Caller-inclusive measurements use a separate pool.

Affine replay accepted 576 records in 36 streams. All 396 targets have both first prefixes, the visible shorter miss, both exclusive disjoint windows, four aligned differences at each long stride, a complete over-budget short proof, and a distinct cold rotation. The frozen UBSan selector nominated stride 128 for all 396 targets. All 36 repository tests passed.

Frozen PR #237 accepted the full cohort across 108 native observations. An independent audit matched every fixture, width, seed, and cap. Each observation uses 45 groups of 48 complete decisions.

| Read cap | Observations | Minimum (µs) | Median (µs) | Maximum (µs) |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 36 | 13.118 | 13.7285 | 15.008 |
| 12,378 bytes | 36 | 14.621 | 14.9905 | 16.789 |
| 18,558 bytes | 36 | 13.174 | 13.4855 | 15.062 |

```sh
git worktree add --detach /tmp/compact-pr237 88e202fcad49cd7c05791ae7788dbff7a904ebbb
PYTHONPATH=. taskset -c 0 python3 research/prime-field-ecdlp-followups/compact-shorter-second-checkpoint.py \
    --baseline /tmp/compact-pr237/research/prime-field-ecdlp-followups
```

## Bounded selection and exact controls

The selector compares the available stride-257 second rows at offset 12, up to four rows. Length 272 supplies three rows. Lengths 273–275 still supply four. The existing proof then checks both first prefixes, both exclusive earlier windows, the complete over-budget short proof, and the exact four aligned changes for each long stride. The four changed offsets for stride 257 still go through the exact retained-row comparison and full arithmetic verifier.

At length 272, positions 4–7 are equal at stride 263 by the shared first prefix. The offset-0 window covers positions 0–3, and the offset-5 window covers positions 5–8. Both windows matching stride 263 would make the entire overlap equal, contradicting its four aligned changes. Only position 8 can account for the stride-263 miss in the offset-5 window. The other three changes must occur at positions 0–3. The selector checks both exclusive matches directly. All 396 target records differ at offsets 0, 1, 3, and 8 for stride 263 and at offsets 9, 10, 11, and 14 for stride 257.

The controls keep the short choice for visible agreement, a shared or absent first or latest witness, a truncated latest witness at length 271, and changes below or above the budget. Some negative predicates constrain the change counts. Visible agreement with both earlier witnesses and the shared prefix bounds stride 257 to three changes. A shared offset-0 witness and the shared first prefix bound stride 263 to one change. An earlier study's length-272 fixture with an incomplete offset-6 window does have a complete exclusive offset-5 window and all other required evidence. It now qualifies for stride 257 through that window.

The UBSan probe checked all 396 target nominations, 288 short controls, and 2,736 stream decisions. Both retained slots served records in 144 stream and cap combinations. All 432 proof rejections preserved the unread bytes and retained state. The probe verified 24,720 fixed staging bytes and at most one proof attempt per refill. All 72 complete and partial pipe decisions matched affine replay. The probe preserved the 1,188 complete shorter-second nominations and the previous 2,376 visible-partial and 792 complete boundary nominations. All 25,929 historical stream decisions and all seven measured path counters matched frozen PR #237.

Complete UBSan arithmetic and stream sweeps passed independently at 61, 62, and 63 bits. Those sweeps covered valid and malformed streams. All 36 repository tests passed. The hosted screenshots job did not start because of the repository's Actions budget. [Hosted check annotation](https://github.com/isogeny-labs/isogeny-labs/actions/runs/49835196646/job/153553598984)

```sh
PYTHONPATH=. taskset -c 0 python3 research/prime-field-ecdlp-followups/compact-shorter-second-probes.py \
    /tmp/compact-pr237/research/prime-field-ecdlp-followups --with-history
PYTHONPATH=. taskset -c 0 python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py \
    --sanitize --checks-only --read-ahead
python3 -m unittest discover -s tests -v
```

## Matched measurement protocol

An initial matched pilot cleared all 36 targets. The conservative median minimums were 1.505792× uncapped, 1.656449× at 12,378 bytes, and 1.520732× at 18,558 bytes. The formal comparison retains all fifteen native passes `a`–`o` for 390,555 paired observations. Three caller-inclusive passes `x`–`z` contribute 78,111 observations to their own pool. Each pass pairs all nine width and seed assignments with every fixture at each cap. At each cell, take the median of paired ratios and conservatively round the displayed inputs by subtracting half a nanosecond from the baseline and adding half a nanosecond to the candidate.

The target grid contains 12 cells at each cap. The historical grid contains 3,027 uncapped cells and 2,808 at each capped setting. Each target observation uses 45 groups of 48 complete decisions per reader, and each historical observation uses 15 groups of 24. Both use alternating blocks of four decisions. Both readers use the same fixture bytes, table, and read cap. The native path takes the shared prepared table identity and times the complete file open, verification, and close. The caller-inclusive path includes the Python wrapper and per-decision table identity calculation.

```sh
source_dir=research/prime-field-ecdlp-followups
baseline_dir=/tmp/compact-pr237/$source_dir
for label in {a..o} {x..z}; do
    mode=native
    first=a
    options=(--native-blocks)
    if [[ $label =~ [xyz] ]]; then
        mode=caller
        first=x
        options=()
    fi
    case $(( ($(printf '%d' "'$label") - $(printf '%d' "'$first")) % 3 )) in
        0) caps=(0 12378 18558) ;;
        1) caps=(12378 18558 0) ;;
        2) caps=(18558 0 12378) ;;
    esac
    PYTHONPATH=. taskset -c 0 python3 "$source_dir/compact-third-anchor-timing.py" collect \
        "$baseline_dir" "length-272-$mode" "$label" --shorter-second --long-targets \
        --balanced-blocks "${options[@]}" --cap "${caps[0]}" --cap "${caps[1]}" --cap "${caps[2]}"
done
for cap in 0 12378 18558; do
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" length-272-native/cap"$cap"-{a..o}.log --shorter-second
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" length-272-caller/cap"$cap"-{x..z}.log --shorter-second
done
```

## Native results

The frozen timed candidate was `caa3aed9192bb13e900ae062559ec280e6465bf5`. An independent audit matched every fixture, width, seed, and cap in all 390,555 native observations to the declared permutations. Each cell uses the median of 45 conservative ratios. All 36 target cells exceeded 1.25×. All 8,643 historical cells, including the 108 previous PR #237 targets, exceeded 0.95×. Among 1,620 individual target ratios, 1,619 reached 1.25×.

| Read cap | Target cells | Target minimum | Historical cells | Historical minimum | PR #237 target minimum |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 12 | 1.561834× | 3,027 | 0.963288× | 0.975604× |
| 12,378 bytes | 12 | 1.753229× | 2,808 | 0.960597× | 0.983202× |
| 18,558 bytes | 12 | 1.581455× | 2,808 | 0.955002× | 0.982480× |

The historical medians were sensitive to sample count. The first one, three, five, nine, and eleven passes had 1,585, 256, 85, six, and two historical shortfalls, respectively. The acceptance pool uses every observation in all fifteen declared passes. The native results describe the prepared-identity warm-file path on synthetic streams in a Linux 6.18.64 guest with an Intel Xeon Platinum 8573C, GCC 14.2.0, and Python 3.12.14. The four execution lanes used pinned logical CPUs.

## Caller-inclusive results

The separate three-pass audit matched all 78,111 observations to the declared fixture permutations. Each cell uses nine ratios and includes the wrapper and per-decision table identity calculation. All 36 target cells cleared 1.25×. A total of 218 historical cells fell below 0.95× in this pool.

| Read cap | Target minimum | Targets below 1.25× | Historical minimum | Historical cells below 0.95× |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 1.325680× | 0 | 0.909879× | 50 |
| 12,378 bytes | 1.427636× | 0 | 0.888584× | 92 |
| 18,558 bytes | 1.317692× | 0 | 0.881405× | 76 |

## Following checkpoint

At length 271, the stride-257 second window exposes two rows and stride 263 exposes zero. The latest complete common window coincides with the already-shared first prefix at offset 4. Use the complete windows at offsets 0 and 3 instead. They overlap at offset 3. Together with the shared first prefix at offset 4, they cover all eight aligned stride-263 comparisons. Since the shared prefix matches at positions 4–7, exactly four aligned differences force positions 0–3 to differ. In particular, position 3 supplies the stride-263 miss in the offset-3 window.

Trim the 285-row corpus to 271, restore the stride-257 tail, and switch the two recurrence rows at head positions 0, 1, 10, and 12 and tail positions 257, 258, 265, and 266. The independent affine check accepted all 576 records in 36 streams across both held assignments, both placements, three field widths, and three seeds. All 396 targets had both first prefixes, the two exclusive earlier windows, the two-row visible shorter miss, four aligned differences per stride, and the complete over-budget short proof. The frozen length-272 candidate nominated stride 128 on each. A follow-up can use this construction to test bounded stride-257 nomination with 36 new native targets and 8,679 historical cells.

For a visible-agreement control, switch head position 11 in place of 12. This keeps both exclusive windows, exactly four aligned differences on each stride, and the same over-budget short proof. The affine check and frozen short nominations both passed on the same-size cohort. At length 270, stride 263 supplies only three rows to the first prefix at offset 4, so length 271 is the minimum for both complete long first prefixes.
