# Compact ties at length 266 with a three-row rival overlap

At length 266, the complete stride-257 offset-0 window and full first prefix cover offsets 0–7. Its nine-row overlap has one remaining comparison, so the single difference is at offset 8. The stride-257 offset-1 window is also complete. The three visible stride-263 rows cover its entire overlap and differ at offsets 0–2. Its offset-1 window exposes two of those differences. No stride-263 first-prefix row or second-window row is visible.

The target truncates the length-267 construction and omits the switch at position 266. The missing offset-0 control switches positions 0, 1, 8, 10, 11, 258, and 265. It keeps both exact change counts and the complete stride-257 offset-1 window and first prefix. The two-longer-change control switches positions 1, 10, 11, 258, and 265. Its complete stride-257 offset-0 witness remains present. All three keep the complete over-budget short proof. The cold stride-263 records copy rows 0–2 to rows 263–265.

## Frozen checkpoint

The reference is PR #244 at `5962d54f3e658a4834c433b9c83e104cab12214d`. The baseline measures native decisions using prepared table identity and full warm-file open, verification, and close in groups of 48.

Independent affine replay accepted 576 records in each of the three 36-stream cohorts. Each cohort supplied 396 records with the declared witnesses and change counts. The frozen UBSan selector chose stride 128 on all 1,188. The baseline audit matched all 108 observations by fixture, width, seed, and cap.

| Read cap | Observations | Minimum (µs) | Median (µs) | Maximum (µs) |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 36 | 12.894 | 13.7415 | 15.391 |
| 12,378 bytes | 36 | 12.666 | 14.2510 | 15.485 |
| 18,558 bytes | 36 | 12.458 | 12.9285 | 14.105 |

All earlier timing grids match their frozen versions. All 36 repository tests passed. The checkpoint covers synthetic certificates and warm files on one host.

```sh
git worktree add --detach /tmp/compact-pr244 5962d54f3e658a4834c433b9c83e104cab12214d
PYTHONPATH=. taskset -c 0 python3 research/prime-field-ecdlp-followups/compact-three-row-overlap-checkpoint.py \
    --baseline /tmp/compact-pr244/research/prime-field-ecdlp-followups
```

## Selector and controls

The complete stride-257 offset-0 and first-prefix matches prove the complete offset-1 match. The one-change budget fixes the changed stride-257 tail row. Three changes across all three stride-263 comparisons imply its two visible offset-1 disagreements. The selector also requires a complete over-budget short proof. The aligned proof verifies the full seed and the changed tail row.

Cold stride-263 nomination requires agreement across all three observed overlap rows. Retention requires exact arithmetic and aligned overlap verification. The uncapped reader reserves space for this candidate. The length-267 study's incomplete offset-0 control is the new target. The new length-265 control exposes only two stride-263 rows and checks the lower boundary.

Under UBSan, all 396 targets nominated stride 257. Both sets of 396 independent controls and 216 isolated controls kept stride 128. The verifier matched 2,304 stream and 72 pipe decisions. Both retained slots were exercised in 144 decisions. The wrapper checked 24,720 fixed staging bytes, at most one proof attempt per refill, and all 432 rejection snapshots. The single changed tail row was exercised once per stream to avoid duplicate rejection observations. Cold checks covered 216 complete, missing, and truncated overlaps and 72 malformed witnesses rejected without changing retained state.

Full UBSan arithmetic and stream sweeps passed at 61, 62, and 63 bits. The corrected historical expectations account for the earlier study's incomplete offset-0 synthetic fixture, which now meets the full length-266 target geometry. All 26,577 historical replay decisions and seven path counters matched frozen PR #244. All 36 repository tests passed.

## Predeclared pools

The native comparison requires 36 target medians at or above 1.25× and 8,859 historical medians at or above 0.95×. The native pairs share prepared table identity and time full warm-file open, verification, and close. Fifteen passes contribute 400,275 native pairs. Three separate caller-inclusive passes contribute 80,055 pairs. Targets use 45 groups of 48 decisions per reader and historical fixtures use 15 groups of 24. Both pools alternate four-decision blocks, rotate cap order, and use deterministic fixture permutations and three seeds per cell. The audit uses each cell's median paired ratio with the conservative bound `(baseline − 0.0005 µs) / (candidate + 0.0005 µs)`.

The executable sources are frozen at `58b12090ceed3d8c29e015d177bc87dfb7265ec4`. The run used Intel Xeon Platinum 8573C cores, Linux 6.18.64, GCC 14.2.0, and Python 3.12.14. Up to four independent workers pinned each matched pass to its own logical CPU. Both readers in a pair ran on the same CPU against the same warm file. The commands below replay the grid serially.

```sh
source_dir=research/prime-field-ecdlp-followups
baseline_dir=/tmp/compact-pr244/$source_dir
PYTHONPATH=. python3 "$source_dir/compact-three-row-overlap-probes.py" "$baseline_dir" --with-history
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
        "$baseline_dir" "length-266-$mode" "$label" --three-row-overlap --long-targets \
        --balanced-blocks "${options[@]}" --cap "${caps[0]}" --cap "${caps[1]}" --cap "${caps[2]}"
done
for cap in 0 12378 18558; do
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" length-266-native/cap"$cap"-{a..o}.log --three-row-overlap
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" length-266-caller/cap"$cap"-{x..z}.log --three-row-overlap
done
```

## Native results

All 400,275 pairs matched the declared fixture permutations. The repository summarizer and the independent exact-ratio audit agreed. All 36 target medians cleared 1.25×, all 8,859 historical medians cleared 0.95×, and all 45 observations in each slowest target cell cleared 1.25×.

| Read cap | Target cells | Minimum target ratio | Historical cells | Minimum historical ratio | Minimum among PR #244 targets |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 12 | 1.548415× | 3,099 | 0.975168× | 0.986490× |
| 12,378 bytes | 12 | 1.490998× | 2,880 | 0.967013× | 0.991476× |
| 18,558 bytes | 12 | 1.503957× | 2,880 | 0.968199× | 0.993510× |

These timings cover synthetic certificates and warm files on one host. The Actions budget prevented the hosted screenshot check from starting. [Hosted check annotation](https://github.com/isogeny-labs/isogeny-labs/actions/runs/49965837303/job/154011923974)

## Caller-inclusive results

All 80,055 caller-inclusive pairs matched their declared permutations. Timed calls include Python file open and close, the wrapper call, table identity recomputation, and native verification. All 36 target medians exceeded 1.25×. Forty-two historical medians fell below 0.95×, and all 36 PR #244 target medians in this pool exceeded 0.95×. This pool uses nine pairs per cell. The native acceptance pool uses 45 and shares prepared table identity.

| Read cap | Target cells | Minimum target ratio | Historical cells | Minimum historical ratio | Historical below 0.95× |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 12 | 1.324177× | 3,099 | 0.948737× | 1 |
| 12,378 bytes | 12 | 1.253366× | 2,880 | 0.929555× | 11 |
| 18,558 bytes | 12 | 1.289166× | 2,880 | 0.921046× | 30 |

The native pool SHA-256 is `38d4b05c9b088cc3d30ae83f33c721a8945dc63607149831498c190064b73db7`. The caller pool SHA-256 is `0da7726b44a3a9355b259cdc7c6184f0318bc1b04b7733da1de8ca28431b625c`. Each digest covers the log filenames, a NUL byte after each filename, and the corresponding log bytes, concatenated in filename order. Wall-clock timings vary between runs.

## Following checkpoint

At length 265, the complete stride-257 offset-0 window and first prefix span all eight aligned comparisons, forcing zero changes. The two visible stride-263 rows are its entire overlap, so exact disagreement in both fixes the differences at offsets 0–1. The stride-257 offset-1 window is complete, and the stride-263 counterpart exposes the single difference at offset 1.

The target truncates the length-266 construction and omits its switch at position 265. A missing-offset-0 control switches positions 0, 1, 10, 11, and 258. It preserves the two longer changes and complete stride-257 offset-1 window and first prefix. Losing the offset-0 match requires at least one stride-257 change, and this control has exactly one at offset 0. Another control switches positions 1, 10, 11, and 258, so stride 257 has zero changes and stride 263 has one. All three keep the complete over-budget short proof. The cold stride-263 construction copies rows 0–1 to rows 263–264 to match the entire two-row overlap.

Independent affine replay accepted 576 records in each of the three 36-stream cohorts. The length-266 candidate chose stride 128 on all 1,188 checked records. A following study can test this zero-and-two change boundary in 36 native target cells and 8,895 historical cells.
