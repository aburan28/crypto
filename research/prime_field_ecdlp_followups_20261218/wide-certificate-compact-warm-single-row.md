# Warm length-258 compact certificates

## Checkpoint

A stride-257 seed in a length-258 record leaves exactly one overlapping row. The comparison of offsets 0 and 257 covers the whole overlap. The offset-1 window starts at 258, the first-prefix window starts at 261, and the stride-263 overlap starts at 263. All three are empty. The cold and returning records match the previous study's 264-row fixtures for each held stride and placement.

The seed at offsets 131–258 has only 127 rows available. Moving one row earlier gives the full 128-row seed at offsets 130–257. Its prediction for record offset `i` is at offset `130 + ((i - 130) mod 128)`. At length 257 the shifted seed is one row short and the stride-257 overlap is empty.

| Cohort | Compact construction | Stride-257 differences | Shifted stride-128 proof |
| --- | --- | --- | --- |
| Target | Switch positions 0, 1, 10, 11, and 257 | None | Complete and over budget |
| Offset-0 control | Omit switch 257 | Offset 0 | Complete and over budget |
| Short-proof control | Repeat an affine-valid 128-row seed with equal first seven rows | None | Complete and within budget |

Independent affine replay accepted 576 certificate records and checked 396 compact geometries per cohort across 36 streams, both held strides and placements, three fields, and seeds 133–135. Frozen PR #252 nominated stride 128 on all 1,188 compact records. The timing grid adds 36 target cells and preserves 9,147 historical cells.

## Reproduce the frozen baseline

From the repository root, select an available CPU for `taskset`.

```bash
git worktree add --detach /tmp/compact-pr252 3db8f8f4abc1bbc122d229ed5a9e01af0bae3052
PYTHONPATH=. taskset -c 0 python3 research/prime-field-ecdlp-followups/compact-warm-single-row-checkpoint.py \
    --baseline /tmp/compact-pr252/research/prime-field-ecdlp-followups
```

The frozen measurements cover warm-file open, verification, and close with prepared table identity. Each target observation is the median of 45 groups of 48 decisions. Candidate comparisons will share the identity and file in one process.

| Read cap | Stream medians | Minimum (µs) | Median (µs) | Maximum (µs) |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 36 | 11.906 | 12.233 | 13.000 |
| 12,378 bytes | 36 | 13.064 | 13.520 | 14.224 |
| 18,558 bytes | 36 | 11.809 | 12.225 | 12.982 |

## Acceptance criteria

Require a verified held stride, the sole stride-257 comparison, and an exact shifted stride-128 proof that exceeds its two-change budget. Preserve stride 128 on both controls, at length 257, on incomplete evidence, and on failed arithmetic. Keep the cold admission rules and all earlier choices. Under UBSan verify both retained slots, 24,720 fixed staging bytes, at most one proof attempt per refill, unchanged rejection snapshots, and malformed and partial streams.

Require all 36 target native medians to reach 1.25× and all 9,147 historical medians to reach 0.95×. Measure caller-inclusive timings separately.

## Selector and proof boundaries

The warm selector requires a held stride of 257 or 263 and the short nomination of 128. At length 258 it compares row 0 with row 257 and reads the final 128 rows as the short seed. A seed row predicts itself. The check compares the 130 preceding rows using `(i + 256 - 130) % 128`. This equals the nonnegative residue `(i - 130) mod 128`. The third difference establishes that the two-change budget is exceeded. All 130 comparisons must fit to retain the short nomination through this check.

The warm admission bound allows the complete earlier seed at 258 and 259. Its integer limit at 259 is still 128. At length 257 the warm path is ineligible. When the long overlap fits exactly and the short seed exceeds its budget, the selector submits an empty change list to the existing stride-257 arithmetic proof. The reader installs the slot only after that proof succeeds.


The focused UBSan run verified 396 target nominations and 396 retained stride-128 nominations for each independent control. The probes covered 108 focused controls, 1,872 file decisions, 72 pipe decisions, 144 both-slot replays, and 288 unchanged rejection snapshots. They enforced 24,720 fixed staging bytes and at most one proof attempt per refill. The one-, two-, and three-change controls checked 1,188 exact nominations and their corresponding held-264 controls.

Cold probes verified 576 decisions at each length from 258 through 263 with zero long-proof attempts. The length-264 bootstrap checks passed 288 stride-257 decisions and 216 stride-263 decisions. The length-259 study retained 396 target and 72 control nominations. Its 36 former length-258 controls now meet the warm target. All 27,441 historical decisions and seven path counters matched frozen PR #252. Complete UBSan sweeps passed at 61, 62, and 63 bits, and all 36 repository tests passed.

The matched GCC readers have the same 399,841-byte `.text` section size, with 7,108 differing bytes. Their `.period_tie_text` sizes differ by three bytes. The full-grid benchmark includes the effects of this build's layout.

## Reproduce verification and timing

The study freezes PR #252 at `3db8f8f4abc1bbc122d229ed5a9e01af0bae3052`. The candidate native source is `a5d29f068bdba72f689b79e2025fa1b150edd876`. The matched measurements use GCC 14.2.0 and Python 3.12.14 on an x86-64 Intel Xeon Platinum 8573C host. Three pinned timing workers run during UBSan verification, and a fourth joins when field sweeps finish.

The protocol fixes 24 native passes for 661,176 pairs and three separate caller-inclusive passes for 82,647 pairs. Each pair uses one CPU and one warm file. Native pairs share prepared table identity. The historical pairs summarize 15 groups of 24 decisions. Target pairs summarize 45 groups of 48 decisions. Both modes use alternating four-decision blocks, fixed labeled fixture permutations, and rotating cap order. Cell medians pool the three seeds by fixture, field, and cap. Paired ratios use the lower rounding bound of the baseline time and the upper rounding bound of the candidate time.

```bash
source_dir=research/prime-field-ecdlp-followups
baseline_dir=/tmp/compact-pr252/$source_dir
PYTHONPATH=. python3 "$source_dir/compact-warm-single-row-probes.py" "$baseline_dir" --with-history
PYTHONPATH=. python3 "$source_dir/wide-certificate-streaming.py" --sanitize --checks-only --read-ahead
python3 -m unittest discover -s tests -q
for label in {a..x} {X..Z}; do
    mode=native
    first=a
    options=(--native-blocks)
    if [[ $label =~ [XYZ] ]]; then
        mode=caller
        first=X
        options=()
    fi
    case $(( ($(printf '%d' "'$label") - $(printf '%d' "'$first")) % 3 )) in
        0) caps=(0 12378 18558) ;;
        1) caps=(12378 18558 0) ;;
        2) caps=(18558 0 12378) ;;
    esac
    PYTHONPATH=. taskset -c 0 python3 "$source_dir/compact-third-anchor-timing.py" collect \
        "$baseline_dir" "length-258-$mode" "$label" --warm-single-row --long-targets \
        --balanced-blocks "${options[@]}" --cap "${caps[0]}" --cap "${caps[1]}" --cap "${caps[2]}"
done
for cap in 0 12378 18558; do
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" length-258-native/cap"$cap"-{a..x}.log --warm-single-row
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" length-258-caller/cap"$cap"-{X..Z}.log --warm-single-row
done
```

## Native results

All 661,176 matched pairs followed the declared fixture permutations. The repository summarizer and an independent rational-arithmetic audit agreed. All 36 target medians met 1.25×, and all 9,147 historical medians met 0.95×.

| Read cap | Target cells | Minimum target ratio | Historical cells | Minimum historical ratio | Minimum among PR #252 targets |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 12 | 1.419150× | 3,195 | 0.984172× | 0.993832× |
| 12,378 bytes | 12 | 1.530694× | 2,976 | 0.980683× | 0.990503× |
| 18,558 bytes | 12 | 1.413737× | 2,976 | 0.980168× | 0.995337× |

## Caller-inclusive results

The separate caller pool audited all 82,647 matched pairs. It includes Python file handling, the wrapper call, table identity preparation, and native verification. 11 of 36 target medians fell below 1.25×, and 20 of 9,147 historical medians fell below 0.95×, including 0 PR #252 targets. This pool contributed nine paired ratios per cell.

| Read cap | Minimum target ratio | Targets below 1.25× | Minimum historical ratio | Historical below 0.95× |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 1.229188× | 7 | 0.921908× | 2 |
| 12,378 bytes | 1.298806× | 0 | 0.934091× | 13 |
| 18,558 bytes | 1.229392× | 4 | 0.942576× | 5 |

The native pool SHA-256 is `068d08d6a88963cdc4543d5bd013dbda633ec708fd090ad9202947b7f7ce54e8`. The caller pool SHA-256 is `0ad369b50f00112d22f1755130992d79aa6a08251c16b77a2409a680284679f3`. Each digest covers the sorted log names, a NUL byte after each name, and the corresponding file bytes.

The timings cover synthetic certificates and warm files on one host. Wall-clock timings vary by run.
The GitHub Actions budget prevented the hosted screenshot check from starting. [Hosted check annotation](https://github.com/isogeny-labs/isogeny-labs/actions/runs/50111540329/job/154509528148)

## Following checkpoint

At length 257 an in-record stride-257 comparison would require row 257, which lies outside the record. Truncating the length-258 target and its offset-0 control gives byte-identical length-257 records. Their full length-258 versions have opposite results for the only stride-257 comparison. Their held-stride records and the resulting cropped streams are also identical. A selector that sees the current record and the same retained metadata therefore receives identical inputs in both cases. Even a complete over-budget stride-128 seed starting at offset 129 cannot distinguish the two unseen continuations.

The affine check verified 396 such pairs. The candidate chose stride 128 on all 1,188 compact records across the three cropped cohorts. The shifted seed at offset 129 was over budget in the identical-prefix cohorts and within budget in the short-proof control.

A separate length-257 opportunity is exact replay against a previously arithmetic-verified stride-263 seed. For phase 0 the body is the first 257 seed rows. For phase 9 it uses the 254 rows through the end of the seed and its first three rows. These comparisons verify present bytes. The existing retained-period loop skips any seed with a period larger than the record length. The next study can test a narrowly scoped exact replay for these prefixes while preserving the no-overlap nomination rule and the full arithmetic fallback.

The initial prefix fixtures retain the 264-row stride-263 cold and returning records. Across 18 streams per cohort, the affine oracle accepted the 198 exact and 198 changed-valid compact records and rejected each corresponding stream containing an invalid change at row 112. The positive, changed-valid, and invalid fixtures use the same seed placement and record lengths.
