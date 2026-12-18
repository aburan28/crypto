# Compact ties at length 265 with zero stride-257 changes

The complete stride-257 offset-0 window and first prefix cover comparisons 0–3 and 4–7. These are all eight comparisons at stride 257, so the change count is zero. The offset-1 window also matches. Stride 263 has two comparisons, at offsets 0 and 1. Both differ, and the offset-1 window exposes the second difference. No longer first-prefix or second-window row is visible.

The target truncates the length-266 construction and omits the switch at position 265. The missing offset-0 control switches positions 0, 1, 10, 11, and 258. It keeps both longer changes and the complete stride-257 offset-1 window and first prefix. The missing match requires a stride-257 change, and the control has exactly one at offset 0. The single-longer-change control switches positions 1, 10, 11, and 258. It preserves the complete stride-257 windows and zero changes. All three keep the complete over-budget short proof. Cold stride-263 records copy rows 0–1 to rows 263–264 to supply the two observed overlap matches.

## Frozen checkpoint

The reference is PR #245 at `d045c7bd030e4b5956b22ed5bb483bc39a04c7ca`. The baseline measures native decisions using prepared table identity and full warm-file open, verification, and close in groups of 48.

Independent affine replay accepted 576 records in each of the three 36-stream cohorts. Each supplied 396 records with the declared witnesses and change counts. The frozen UBSan selector chose stride 128 on all 1,188. The baseline audit matched all 108 observations by fixture, width, seed, and cap.

| Read cap | Observations | Minimum (µs) | Median (µs) | Maximum (µs) |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 36 | 12.957 | 14.4695 | 16.405 |
| 12,378 bytes | 36 | 12.691 | 14.8860 | 17.860 |
| 18,558 bytes | 36 | 12.412 | 13.9610 | 16.354 |

All earlier timing grids match their frozen versions, and all 36 repository tests passed. The checkpoint covers synthetic certificates and warm files on one host.

```sh
git worktree add --detach /tmp/compact-pr245 d045c7bd030e4b5956b22ed5bb483bc39a04c7ca
PYTHONPATH=. taskset -c 0 python3 research/prime-field-ecdlp-followups/compact-zero-shorter-changes-checkpoint.py \
    --baseline /tmp/compact-pr245/research/prime-field-ecdlp-followups
```

## Selector and controls

The complete stride-257 offset-0 and first-prefix matches cover its entire overlap and imply the offset-1 match. The exact two-change budget requires both stride-263 overlap rows to differ. The selector checks that the complete short proof is over budget. It supplies the existing aligned proof with zero changed offsets, so every row in the tail is an exact copy of a row covered by the fully verified seed.

The cold fallback requires both visible stride-263 overlap rows to agree before the exact arithmetic and aligned-overlap proof. The length-266 study's incomplete three-row control is the new 265-row target. The new 264-row control has only one visible stride-263 comparison and an incomplete stride-257 first prefix.

Under UBSan all 396 targets nominated stride 257, and both sets of 396 independent controls and 216 isolated controls kept stride 128. The verifier matched 2,304 stream decisions and 72 pipe decisions. Both retained slots were exercised in 144 decisions. The wrapper verified 24,720 fixed staging bytes, at most one proof attempt per refill, and all 288 rejection snapshots. Cold checks covered 216 complete, missing, or truncated overlaps and 72 malformed inputs that retained the witness but failed the full proof.

Full UBSan arithmetic and stream sweeps passed at 61, 62, and 63 bits. All 26,685 historical stream decisions and seven path counters matched frozen PR #245. All 36 repository tests passed.

## Predeclared pools

The native comparison requires 36 target medians at or above 1.25× and 8,895 historical medians at or above 0.95×. The native pairs share prepared table identity and time full warm-file open, verification, and close. Fifteen passes contribute 401,895 native pairs. Three separate caller-inclusive passes contribute 80,379 pairs. Targets use 45 groups of 48 decisions per reader and historical fixtures use 15 groups of 24. Both pools alternate four-decision blocks, rotate cap order, and use deterministic fixture permutations and three seeds per cell. The audit takes each cell's median paired ratio with the conservative bound `(baseline − 0.0005 µs) / (candidate + 0.0005 µs)`.

The executable sources are frozen at `df5be5a8d03e754fa251c6ef956de3cec2958dfd`. The run used Intel Xeon Platinum 8573C cores, Linux 6.18.64, GCC 14.2.0, and Python 3.12.14. Up to four workers pinned independent passes to separate logical CPUs. Both readers in a pair ran on the same CPU against the same warm file. The commands below replay the grid serially.

```sh
source_dir=research/prime-field-ecdlp-followups
baseline_dir=/tmp/compact-pr245/$source_dir
PYTHONPATH=. python3 "$source_dir/compact-zero-shorter-changes-probes.py" "$baseline_dir" --with-history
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
        "$baseline_dir" "length-265-$mode" "$label" --zero-shorter-changes --long-targets \
        --balanced-blocks "${options[@]}" --cap "${caps[0]}" --cap "${caps[1]}" --cap "${caps[2]}"
done
for cap in 0 12378 18558; do
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" length-265-native/cap"$cap"-{a..o}.log --zero-shorter-changes
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" length-265-caller/cap"$cap"-{x..z}.log --zero-shorter-changes
done
```

## Native results

All 401,895 pairs matched the declared fixture permutations. The repository summarizer and independent rational-arithmetic audit agreed. All 36 target medians cleared 1.25× and all 8,895 historical medians cleared 0.95×. All 45 pairs in each slowest target cell exceeded the target threshold.

| Read cap | Target cells | Minimum target ratio | Historical cells | Minimum historical ratio | Minimum among PR #245 targets |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 12 | 1.559075× | 3,111 | 0.974786× | 0.989314× |
| 12,378 bytes | 12 | 1.479121× | 2,892 | 0.974210× | 0.988900× |
| 18,558 bytes | 12 | 1.490669× | 2,892 | 0.964694× | 0.987510× |

These timings cover synthetic certificates and warm files on one host. The Actions budget prevented the hosted screenshot check from starting. [Hosted check annotation](https://github.com/isogeny-labs/isogeny-labs/actions/runs/49979497057/job/154056899398)

## Caller-inclusive results

All 80,379 caller-inclusive pairs matched the declared permutations. These intervals include Python file open and close, the wrapper call, table identity recomputation, and native verification. Every target median exceeded 1.25×, and 35 historical medians fell below 0.95×. All 36 PR #245 target medians in this pool cleared 0.95×. This pool uses nine pairs per cell. The native acceptance pool uses 45 and shares prepared table identity.

| Read cap | Target cells | Minimum target ratio | Historical cells | Minimum historical ratio | Historical below 0.95× |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 12 | 1.323896× | 3,111 | 0.935996× | 7 |
| 12,378 bytes | 12 | 1.274989× | 2,892 | 0.911075× | 17 |
| 18,558 bytes | 12 | 1.282133× | 2,892 | 0.933482× | 11 |

The native pool SHA-256 is `956ab9ab2dcff800e976c15139c51e875f06816787b3825ba8451ccc694a0e04`. The caller pool SHA-256 is `4abd7598152ce15d000160dc90b42264c215641fa0abb5d814bfa3d3f421cd8a`. Each digest covers each sorted log filename, a NUL byte, and the file's bytes, concatenated in filename order. Wall-clock timings vary between runs.

## Following checkpoint

At length 264, the complete stride-257 offset-0 window and the three visible first-prefix rows cover its seven aligned comparisons and force zero changes. The stride-257 offset-1 window remains complete. Stride 263 exposes a single comparison at offset 0 and a difference there uses the entire change budget of one. The stride-263 offset-1 window, its first prefix, and both second windows are empty.

The target and both independent controls truncate their length-265 counterparts with the same switches. The missing offset-0 control preserves the complete stride-257 offset-1 window and the visible first agreement, while its single stride-257 change is at offset 0. The other control agrees in its only stride-263 comparison and has zero changes at both strides. All three keep a complete over-budget short proof. Copying cold stride-263 row 0 into row 263 makes the only observed overlap row agree. That single comparison can be tested as a nomination hint followed by the full exact proof.

Independent affine replay accepted 576 records in each of the three 36-stream cohorts. The length-265 candidate chose stride 128 on all 1,188 checked records. A following study can test the zero-and-one boundary on 36 native target cells and 8,931 historical cells.
