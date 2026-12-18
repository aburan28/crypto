# Warm length-259 compact certificates

## Checkpoint

For a length-259 record, the stride-257 overlap consists of offsets 0 and 1 paired with offsets 257 and 258. These are the two visible rows of the offset-0 window. The offset-1 window has one visible row, already compared by the offset-0 window. The first-prefix window starts at offset 261 and the stride-263 overlap starts at offset 263, so both are empty. The 264-row cold and returning records are identical to the previous fixtures for each held stride and placement.

The usual stride-128 seed at offsets 132–259 has only 127 available rows. The interval from 131 through 258 supplies a complete 128-row seed ending at the last row. For record offset `i`, the predicted row is at offset `131 + ((i - 131) mod 128)`. Comparing each row against that prediction gives the exact number of changes for this seed. At length 258 the shifted interval itself is one row short.

| Cohort | Compact construction | Stride-257 differences | Shifted stride-128 proof |
| --- | --- | --- | --- |
| Target | Switch positions 0, 1, 10, 11, 257, and 258 | None | Complete and over budget |
| Offset-0 control | Omit switch 257 | Offset 0 | Complete and over budget |
| Short-proof control | Repeat an affine-valid 128-row seed with equal first seven rows | None | Complete and within budget |

All three cohorts preserve the visible offset-1 match. Independent affine replay accepted 576 records and checked 396 compact geometries per cohort across 36 streams, both held strides and placements, three fields, and seeds 133–135. Frozen PR #251 nominated stride 128 on all 1,188 compact records. The timing grid adds 36 target cells and preserves the historical grids through PR #251, including all 9,111 cells in its final grid.

## Reproduce the frozen baseline

From the repository root, select an available CPU for `taskset`.

```bash
git worktree add --detach /tmp/compact-pr251 846e38dc8e15a1fba2d4e4f03030ce7e01464e95
PYTHONPATH=. taskset -c 0 python3 research/prime-field-ecdlp-followups/compact-warm-shifted-seed-checkpoint.py \
    --baseline /tmp/compact-pr251/research/prime-field-ecdlp-followups
```

The frozen run measures warm-file open, verification, and close with prepared table identity. Each target observation is the median of 45 groups of 48 decisions. The matched candidate run will share the prepared identity and warm file between readers in one process.

| Read cap | Stream medians | Minimum (µs) | Median (µs) | Maximum (µs) |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 36 | 12.008 | 13.9795 | 16.218 |
| 12,378 bytes | 36 | 13.207 | 14.742 | 17.830 |
| 18,558 bytes | 36 | 11.982 | 13.6385 | 15.513 |

## Acceptance criteria

Require a verified held stride, both visible stride-257 comparisons, and an exact shifted stride-128 proof that exceeds its budget. Retain stride 128 on both controls, on incomplete evidence including the missing shifted-seed row at length 258, and on failed arithmetic. Preserve the earlier choices and cold admission rules. Under UBSan verify both retained slots, 24,720 fixed staging bytes, at most one proof attempt per refill, unchanged rejection snapshots, and malformed and partial streams.

Require at least 1.25× for each of the 36 native target medians and at least 0.95× for each of the 9,111 historical medians. Measure caller-inclusive timings separately.

## Selector and proof boundaries

The warm selector requires a held stride of 257 or 263 and a short nomination of 128. It compares the two visible long-overlap rows together. The shifted short seed starts at offset 131, and every seed row predicts itself. The check compares the 131 preceding rows using `(i + 256 - 131) % 128`, which equals the nonnegative residue `(i - 131) mod 128`. Finding a third difference proves the two-change budget is exceeded. A proof within budget requires all 131 comparisons. The cold path and the length-258 case use their existing admission rules.

With an exact long overlap and an over-budget shifted seed, the selector submits an empty change list to the existing stride-257 arithmetic proof. The proof must succeed before the reader installs a retained slot.


The focused UBSan run verified 396 target nominations and 396 retained stride-128 nominations for each independent control. It covered 108 focused controls, 1,872 file decisions, 144 both-slot replays, 288 unchanged rejection snapshots, and 72 pipe decisions. The probes assert 24,720 fixed staging bytes and at most one proof attempt per refill. Another 1,188 direct comparisons test the one-, two-, and three-change boundary, with the corresponding held-264 controls retaining stride 128.

Cold probes verified 576 decisions at each length from 259 through 263 with zero long-proof attempts. The length-264 bootstrap checks passed 288 stride-257 decisions and 216 stride-263 decisions with exact, absent, invalid, or truncated witnesses. The length-260 study retained 396 target choices and 72 control choices. Its 36 former length-259 controls now meet the warm target with the shifted seed. All 27,333 historical stream decisions and seven path counters matched frozen PR #251. Complete UBSan sweeps passed at 61, 62, and 63 bits, and all 36 repository tests passed.

On this GCC build, the matched native binaries differ in both the regular `.text` section and the `.period_tie_text` section. The regular section shrank by 16 bytes and the latter grew by 140 bytes. The matched historical measurements cover the effect of this build's layout changes.

## Reproduce verification and timing

The matched run freezes PR #251 at `846e38dc8e15a1fba2d4e4f03030ce7e01464e95` and candidate native source at `ac60906893a7a5f28199c56b69077ec52f4a7dc4`. It uses GCC 14.2.0 and Python 3.12.14 on an x86-64 Intel Xeon Platinum 8573C host. Three pinned timing workers run during UBSan verification, and a fourth joins when the field sweeps finish.

The protocol schedules fifteen native passes for 411,615 matched pairs and three caller-inclusive passes for 82,323. Each pair uses one CPU and one warm file. Native pairs share prepared table identity. The historical pairs summarize 15 groups of 24 decisions, and target pairs summarize 45 groups of 48 decisions. Both use alternating four-decision blocks, fixed labeled fixture permutations, and rotating cap order. Cell medians pool the three seeds by fixture, field, and cap. Paired ratios use the lower rounding bound of the baseline time and the upper rounding bound of the candidate time.

```bash
source_dir=research/prime-field-ecdlp-followups
baseline_dir=/tmp/compact-pr251/$source_dir
PYTHONPATH=. python3 "$source_dir/compact-warm-shifted-seed-probes.py" "$baseline_dir" --with-history
PYTHONPATH=. python3 "$source_dir/wide-certificate-streaming.py" --sanitize --checks-only --read-ahead
python3 -m unittest discover -s tests -q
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
        "$baseline_dir" "length-259-$mode" "$label" --warm-shifted-seed --long-targets \
        --balanced-blocks "${options[@]}" --cap "${caps[0]}" --cap "${caps[1]}" --cap "${caps[2]}"
done
for cap in 0 12378 18558; do
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" length-259-native/cap"$cap"-{a..o}.log --warm-shifted-seed
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" length-259-caller/cap"$cap"-{x..z}.log --warm-shifted-seed
done
```

The hosted screenshot check could not start because of the Actions budget. [Hosted check annotation](https://github.com/isogeny-labs/isogeny-labs/actions/runs/50077847453/job/154390207087)

## Initial native results

The repository summarizer and the independent rational-arithmetic audit agreed on all 411,615 matched pairs. All 36 target medians reached 1.25×. Of 9,111 historical medians, 9,110 reached 0.95×. The remaining cell was `pair257-all-leading-periods-start`, field width 61, with an 18,558-byte cap. It reached 0.948755×, with 22 of its 45 paired ratios at or above 0.95×. The repository summarizer returns a nonzero status on a cap with a missed threshold.

| Read cap | Target cells | Minimum target ratio | Historical cells | Minimum historical ratio | Historical below 0.95× |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 12 | 1.410965× | 3,183 | 0.955034× | 0 |
| 12,378 bytes | 12 | 1.527289× | 2,964 | 0.956911× | 0 |
| 18,558 bytes | 12 | 1.417169× | 2,964 | 0.948755× | 1 |

A longer diagnostic for the missed cell measured 0.994567× over 27 additional paired observations using 45 groups of 48 warm decisions per observation. The diagnostic is separate from both full-grid pools. Before collecting any follow-up samples, the PR recorded a second fixed set of nine native passes over the entire grid. The follow-up uses the same code, caps, block order, and 15 groups of 24 historical decisions. It uses previously unused native labels `p` through `x`. Both full pools remain in the combined analysis.

## Reproduce the native follow-up

```bash
source_dir=research/prime-field-ecdlp-followups
baseline_dir=/tmp/compact-pr251/$source_dir
for label in {p..x}; do
    case $(( ($(printf '%d' "'$label") - $(printf '%d' "'p")) % 3 )) in
        0) caps=(0 12378 18558) ;;
        1) caps=(12378 18558 0) ;;
        2) caps=(18558 0 12378) ;;
    esac
    PYTHONPATH=. taskset -c 0 python3 "$source_dir/compact-third-anchor-timing.py" collect \
        "$baseline_dir" length-259-native-follow-up "$label" --warm-shifted-seed --long-targets \
        --balanced-blocks --native-blocks --cap "${caps[0]}" --cap "${caps[1]}" --cap "${caps[2]}"
done
for cap in 0 12378 18558; do
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" length-259-native-follow-up/cap"$cap"-{p..x}.log --warm-shifted-seed
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" length-259-native/cap"$cap"-{a..o}.log \
        length-259-native-follow-up/cap"$cap"-{p..x}.log --warm-shifted-seed
done
```

## Native follow-up and pooled results

The follow-up audited 246,969 new pairs. It had 0 target medians below 1.25× and 0 historical medians below 0.95×, with minima of 1.408914× and 0.957910× respectively. The pooled analysis audited all 658,584 pairs from the two complete native pools. Each cell has 72 paired ratios.

All 36 pooled target medians reached 1.25×, with a minimum of 1.410548×. All 9,111 pooled historical medians reached 0.95×, with a minimum of 0.960256×. The repository summarizer and independent rational-arithmetic audit agreed for every cap.

| Read cap | Follow-up minimum target ratio | Follow-up minimum historical ratio | Follow-up historical below 0.95× | Pooled minimum target ratio | Pooled minimum historical ratio |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 1.408914× | 0.962719× | 0 | 1.410548× | 0.973053× |
| 12,378 bytes | 1.526815× | 0.957910× | 0 | 1.529006× | 0.965237× |
| 18,558 bytes | 1.416460× | 0.960785× | 0 | 1.416719× | 0.960256× |

The follow-up native pool SHA-256 is `967269d5175f9ac3ac921d05bf624d1aa792294ff74f6dc042933e850a3dfbb8` using the same naming and byte order as the initial pool.

## Caller-inclusive results

The separate caller pool verified all 82,323 pairs. It includes Python file handling, the wrapper call, table identity preparation, and native verification. Eight target medians fell below 1.25× and 66 historical medians fell below 0.95×. All prior length-260 target cells reached 0.95×. This pool contributed nine observations per cell.

| Read cap | Minimum target ratio | Targets below 1.25× | Minimum historical ratio | Historical below 0.95× |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 1.228174× | 5 | 0.932305× | 20 |
| 12,378 bytes | 1.296976× | 0 | 0.920128× | 22 |
| 18,558 bytes | 1.227214× | 3 | 0.925775× | 24 |

The initial native pool SHA-256 is `e37f78c3d64562b0e4826cf9d7a3c13e169bc0450ff3f7d8dda5a01c3e33ed75`. The caller pool SHA-256 is `d413206ae19ad9b0bbb53ee0773b049805abc2a4f640073afc56858fcfabf3a3`. Each digest covers the sorted log names, a NUL byte after each name, and the corresponding file bytes.

The timings cover synthetic certificates and warm files on one host. Wall-clock timings vary by run.

## Following checkpoint

At length 258, the only stride-257 comparison pairs row 0 with row 257. The offset-1 window starts at row 258, the first-prefix window starts at row 261, and the stride-263 overlap starts at row 263. All three have no visible rows. The current short seed at offsets 131–258 has 127 rows available. A seed starting at offset 130 gives all 128 rows through offset 257 and predicts record row `i` from seed index `(i − 130) mod 128`. At length 257 there is no visible stride-257 row and this seed is one row short.

The target switches positions 0, 1, 10, 11, and 257. The missing-witness control omits switch 257. The within-budget control repeats an affine-valid 128-row seed with its first seven rows equal and keeps the sole stride-257 comparison exact. The 264-row held-stride records stay identical across all three cohorts.

Independent affine replay accepted 576 records and checked 396 compact geometries per cohort. The earlier seed exceeded its budget on the target and missing-witness control and fit the within-budget control. The length-259 candidate selected stride 128 on all 1,188 compact length-258 records. A length-258 study can measure 36 native targets and 9,147 historical cells.
