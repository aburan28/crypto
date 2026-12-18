# Warm length-262 compact certificates

At length 262, the stride-257 offset-0 window covers comparisons 0–3 and the offset-1 window covers comparisons 1–4. Together they cover the entire five-row overlap. The visible first-prefix row is comparison 4, which is also the last row of the offset-1 window. The stride-263 overlap is empty. All cohorts keep the 264-row cold and returning records from PR #248 to establish the held stride.

All three cohorts have a complete stride-128 proof seed at offsets 132–259 and exceed its change budget. The switches below exchange valid affine rows in the compact record.

| Cohort | Switched positions | Stride-257 differences | Offset-0 window | Offset-1 window and visible first-prefix row |
| --- | --- | --- | --- | --- |
| Target | 0, 1, 10, 11, 257, 258 | None | Match | Match |
| Offset-0 control | 0, 1, 10, 11, 258 | 0 | Differs | Match |
| Final overlap control | 0, 1, 10, 11, 257, 258, 261 | 4 | Match | Differs |

Independent affine replay accepted 576 records per cohort. Each cohort supplied 396 compact geometries across 36 streams, two held strides, two placements, three fields, and seeds 133–135. Frozen PR #248 nominated stride 128 on all 1,188 compact records. The timing grid adds 36 target cells and preserves all 9,003 historical cells.

## Reproduce the checkpoint

From the repository root, use an available CPU in place of CPU 0 if needed.

```bash
git worktree add --detach /tmp/compact-pr248 fc3b239a038ee30539504a6be2aa6bac546d800c
PYTHONPATH=. taskset -c 0 python3 research/prime-field-ecdlp-followups/compact-warm-final-row-checkpoint.py \
    --baseline /tmp/compact-pr248/research/prime-field-ecdlp-followups
```

The frozen native baseline records 108 stream medians by field, seed, placement, held stride, and read cap. Each stream median covers 45 groups of 48 warm-file open, verification, and close decisions with a prepared table identity. The matched acceptance run will use the same process and prepared identity for both readers.

| Read cap | Stream medians | Minimum (µs) | Median (µs) | Maximum (µs) |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 36 | 12.902 | 13.1665 | 14.257 |
| 12,378 bytes | 36 | 14.376 | 14.6200 | 16.063 |
| 18,558 bytes | 36 | 12.888 | 13.2135 | 14.855 |

## Acceptance criteria

Require a verified held stride, all five exact stride-257 comparisons, and a complete over-budget short proof before nominating stride 257. Exact arithmetic must succeed before installing the retained slot. Both controls, incomplete evidence, and failed arithmetic preserve the existing choice. UBSan must check both retained slots, 24,720 fixed staging bytes, at most one proof attempt per refill, unchanged rejection snapshots, malformed and partial streams, and historical choices.

Each of the 36 native target medians must reach at least 1.25× its frozen baseline. Each of the 9,003 historical medians must reach at least 0.95×. Report caller-inclusive timings separately.

## Selector and exact verification

The length-262 warm path requires the stride-128 nomination and checks the five stride-257 comparisons in one byte comparison. The bounds for the short check guarantee a complete seed at offsets 132–259. The short check must exceed its change budget before the selector passes an empty change list to the existing exact stride-257 arithmetic proof. A complete proof installs the warm slot. The cold hint requires at least 264 rows for the stride-263 witness.

UBSan checked 396 target nominations and 396 stride-128 nominations in each independent control. It checked 144 individual controls, 2,016 file decisions, 72 pipe decisions, and 144 target decisions that replayed both retained slots. Across 288 malformed decisions, a failed proof left the unread bytes, retained seeds, and metadata unchanged. The probe enforced the 24,720-byte staging size and the limit of one proof attempt per refill.

The cold probes checked 576 decisions at length 262 and 576 at length 263. Both sets made zero long-proof attempts. The 264-row bootstrap checks passed 288 stride-257 decisions and 216 stride-263 decisions. The length-263 study retained all 396 target nominations and 144 individual control nominations. Its 36 former length-262 controls now meet the new warm target. All 27,009 historical decisions and seven path counters matched frozen PR #248. Full UBSan arithmetic sweeps passed at 61, 62, and 63 bits, and all 36 repository tests passed.

## Reproduce verification and timing

The matched run freezes PR #248 at `fc3b239a038ee30539504a6be2aa6bac546d800c` and candidate source at `170dbc440172ef2f8a660173970b7b45f471a3ff`. It uses GCC 14.2.0 and Python 3.12.14 on an x86-64 Intel Xeon Platinum 8573C host. Three pinned workers collect timings during the UBSan sweeps, and a fourth joins when verification finishes. Each pair uses one CPU, one warm file, and one prepared identity on the native path.

Fifteen native passes contribute 406,755 matched pairs. Three caller-inclusive passes contribute 81,351. The historical pairs summarize 15 groups of 24 decisions and target pairs summarize 45 groups of 48 decisions. Both use balanced four-decision blocks, labeled fixture permutations, and a rotated cap order. Cell medians pool the three seeds by fixture, field, and cap. Each paired ratio uses the lower rounding bound of the baseline time and the upper rounding bound of the candidate time.

```bash
source_dir=research/prime-field-ecdlp-followups
baseline_dir=/tmp/compact-pr248/$source_dir
PYTHONPATH=. python3 "$source_dir/compact-warm-final-row-probes.py" "$baseline_dir" --with-history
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
        "$baseline_dir" "length-262-$mode" "$label" --warm-final-row --long-targets \
        --balanced-blocks "${options[@]}" --cap "${caps[0]}" --cap "${caps[1]}" --cap "${caps[2]}"
done
for cap in 0 12378 18558; do
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" length-262-native/cap"$cap"-{a..o}.log --warm-final-row
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" length-262-caller/cap"$cap"-{x..z}.log --warm-final-row
done
```

## Native results

All 406,755 matched pairs followed the declared fixture permutations. The repository summarizer and an independent rational-arithmetic audit agreed. All 36 target medians met 1.25×, and all 9,003 historical medians met 0.95×.

| Read cap | Target cells | Minimum target ratio | Historical cells | Minimum historical ratio | Minimum among PR #248 targets |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 12 | 1.532073× | 3,147 | 0.981797× | 0.993178× |
| 12,378 bytes | 12 | 1.689821× | 2,928 | 0.976830× | 0.990726× |
| 18,558 bytes | 12 | 1.527287× | 2,928 | 0.972195× | 0.982098× |

## Caller-inclusive results

The separate caller pool audited all 81,351 matched pairs. It includes Python file handling, the wrapper call, table identity preparation, and native verification. All 36 target medians met 1.25×. Fourteen historical medians fell below 0.95×, and all PR #248 target medians met that threshold. This pool contributed nine paired ratios per cell.

| Read cap | Minimum target ratio | Targets below 1.25× | Minimum historical ratio | Historical below 0.95× |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 1.279024× | 0 | 0.944912× | 4 |
| 12,378 bytes | 1.380085× | 0 | 0.937272× | 8 |
| 18,558 bytes | 1.278557× | 0 | 0.936176× | 2 |

The native pool SHA-256 is `3642077757db890518f3a20712791a4a2e4bbd01d581f4a6fa509f37bdd26fc2`. The caller pool SHA-256 is `8f5d228ef9bdf8d2bec575225134e7916c69143be1c489a42107ca4046b06773`. Each digest covers the sorted log names, a NUL byte after each name, and the corresponding file bytes.

The timings cover synthetic certificates and warm files on one host. Wall-clock timings vary by run.
The GitHub Actions budget prevented the hosted screenshot check from starting. [Hosted check annotation](https://github.com/isogeny-labs/isogeny-labs/actions/runs/50032482162/job/154233550963)

## Following checkpoint

At length 261 the complete offset-0 window covers all four stride-257 comparisons. The offset-1 window has three visible rows, all covered by offset 0. The first prefix has zero visible rows, and the stride-263 overlap is empty. Keep the 264-row records to establish and revisit the held stride.

The target switches positions 0, 1, 10, 11, 257, and 258. Omitting switch 257 changes only overlap offset 0 and preserves the three visible offset-1 rows. An independent control repeats an affine-valid stride-128 seed whose first seven rows are equal. The repeated seed matches all four stride-257 comparisons and stays within the short-proof budget.

Independent affine replay accepted 576 records in each of the three 36-stream cohorts, and each cohort supplied 396 compact records with the declared geometry. The current candidate chose stride 128 on all 1,188 compact records. The next study can measure 36 native targets and 9,039 historical cells.
