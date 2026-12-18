# Compact ties at length 264 with a one-row rival overlap

The full stride-257 offset-0 window and three visible first-prefix rows cover offsets 0–3 and 4–6. They span its entire seven-row overlap and force zero changes. The complete stride-257 offset-1 window also agrees. Stride 263 has one overlap comparison, at offset 0, and it differs. Its first-prefix and offset-1 windows and both offset-12 second windows have no visible rows.

The target truncates the length-265 construction and keeps its switches at positions 0, 1, 10, 11, 257, and 258. The missing offset-0 control switches positions 0, 1, 10, 11, and 258. It has one stride-257 change at offset 0 and preserves all three first-prefix matches, the complete offset-1 match, and the sole stride-263 difference. The zero-longer-change control switches positions 1, 10, 11, and 258 and has zero changes at both strides. All three have a complete over-budget short proof. Cold stride-263 fixtures copy row 0 to row 263 so the sole observed overlap row agrees.

## Frozen checkpoint

The reference is PR #246 at `322e17a9bc877e0ad9bf09e8060af558a78a2b17`. The baseline measures native decisions with prepared table identity and full warm-file open, verification, and close in groups of 48.

Independent affine replay accepted 576 records in each of the three 36-stream cohorts. Each supplied 396 records with the declared witnesses and change counts. The frozen UBSan selector chose stride 128 on all 1,188. The baseline audit matched all 108 observations by fixture, width, seed, and cap.

| Read cap | Observations | Minimum (µs) | Median (µs) | Maximum (µs) |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 36 | 19.412 | 21.6665 | 24.980 |
| 12,378 bytes | 36 | 19.809 | 22.0450 | 25.063 |
| 18,558 bytes | 36 | 20.097 | 21.7775 | 26.469 |

All earlier timing grids match their frozen versions, and all 36 repository tests passed. The checkpoint covers synthetic certificates and warm files on one host.

```sh
git worktree add --detach /tmp/compact-pr246 322e17a9bc877e0ad9bf09e8060af558a78a2b17
PYTHONPATH=. taskset -c 0 python3 research/prime-field-ecdlp-followups/compact-one-row-overlap-checkpoint.py \
    --baseline /tmp/compact-pr246/research/prime-field-ecdlp-followups
```

## Selector and controls

At length 264 the selector checks all three visible stride-257 first-prefix rows. Together with the complete offset-0 window, they imply the complete offset-1 match and certify all seven stride-257 comparisons. The sole stride-263 comparison must differ. A complete short proof must exceed its change budget. The aligned proof then checks the full stride-257 seed. All tail rows equal rows in that seed.

Cold stride-263 nomination requires its single overlap row to agree. At this length, the alternate cold stride-257 admission requires the three visible first-prefix matches and the two exact leading differences at offsets 0 and 2. An exact seed and overlap proof must succeed before either stride is retained. The earlier length-265 incomplete overlap fixture is the new target. The new length-263 control has no stride-263 overlap and only two visible stride-257 first-prefix rows.

The targeted UBSan checks chose stride 257 on all 396 targets and kept stride 128 on both sets of 396 independent controls and 216 individual controls. The verifier matched 2,304 stream and 72 pipe decisions, exercised both slots in 144 decisions, and verified 288 unchanged rejection snapshots. The wrapper checked 24,720 fixed staging bytes and at most one proof per refill. The cold stride-263 probes checked 216 complete, missing, and truncated witnesses and 72 malformed inputs with matching overlap. The cold stride-257 probes checked 288 valid, missing-witness, and malformed cases.

Full UBSan arithmetic and stream sweeps passed at 61, 62, and 63 bits. The historical replay matched all 26,793 earlier decisions and seven path counters against frozen PR #246. The formerly incomplete length-264 control now meets the new target predicates. The 263-row control with a shorter first prefix and zero rival overlap retains stride 128. All 36 repository tests passed.

## Predeclared pools

The native comparison requires 36 target medians at or above 1.25× and 8,931 historical medians at or above 0.95×. Native pairs share prepared table identity and time full warm-file open, verification, and close. Fifteen passes contribute 403,515 native pairs. Three separate caller-inclusive passes contribute 80,703 pairs. Targets use 45 groups of 48 decisions per reader and historical fixtures use 15 groups of 24. Both pools alternate four-decision blocks, rotate cap order, and use deterministic fixture permutations and three seeds per cell. The audit takes each cell's median paired ratio with the conservative bound `(baseline − 0.0005 µs) / (candidate + 0.0005 µs)`.

The executable sources are frozen at `a5fea4db69397bef17ae3b567bf30c9655c46b83`. The run used Intel Xeon Platinum 8573C cores, Linux 6.18.64, GCC 14.2.0, and Python 3.12.14. Up to four workers pinned independent passes to separate logical CPUs. Both readers in each pair used the same CPU and warm file. The commands below replay the grid serially.

```sh
source_dir=research/prime-field-ecdlp-followups
baseline_dir=/tmp/compact-pr246/$source_dir
PYTHONPATH=. python3 "$source_dir/compact-one-row-overlap-probes.py" "$baseline_dir" --with-history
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
        "$baseline_dir" "length-264-$mode" "$label" --one-row-overlap --long-targets \
        --balanced-blocks "${options[@]}" --cap "${caps[0]}" --cap "${caps[1]}" --cap "${caps[2]}"
done
for cap in 0 12378 18558; do
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" length-264-native/cap"$cap"-{a..o}.log --one-row-overlap
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" length-264-caller/cap"$cap"-{x..z}.log --one-row-overlap
done
```

## Native results

All 403,515 pairs matched the declared fixture permutations. The repository summarizer and independent rational-arithmetic audit agreed. All 36 target medians cleared 1.25× and all 8,931 historical medians cleared 0.95×. All 45 paired ratios in each slowest target cell cleared 1.25×.

| Read cap | Target cells | Minimum target ratio | Historical cells | Minimum historical ratio | Minimum among PR #246 targets |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 12 | 2.429462× | 3,123 | 0.979476× | 0.993198× |
| 12,378 bytes | 12 | 2.440005× | 2,904 | 0.970182× | 0.991337× |
| 18,558 bytes | 12 | 2.483021× | 2,904 | 0.969099× | 0.994426× |

These timings cover synthetic certificates and warm files on one host. The Actions budget prevented the hosted screenshot check from starting. [Hosted check annotation](https://github.com/isogeny-labs/isogeny-labs/actions/runs/49994377439/job/154105392710)

## Caller-inclusive results

All 80,703 caller-inclusive pairs matched the declared fixture permutations. These intervals include Python file open and close, the wrapper call, table identity recomputation, and native verification. All 36 target medians exceeded 1.25×. Seventy-six historical medians fell below 0.95×, including two PR #246 target medians. The caller-inclusive pool has nine pairs per cell. The native acceptance pool has 45 and shares prepared table identity.

| Read cap | Target cells | Minimum target ratio | Historical cells | Minimum historical ratio | Historical below 0.95× |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 12 | 1.810499× | 3,123 | 0.902684× | 22 |
| 12,378 bytes | 12 | 1.843480× | 2,904 | 0.921560× | 25 |
| 18,558 bytes | 12 | 1.861599× | 2,904 | 0.902035× | 29 |

The native pool SHA-256 is `a13f13491ed21c721f6ed0688c526a3eb5e12290322ccdef7c21560aec351a93`. The caller pool SHA-256 is `0f68e5169a906afad34b7a9498bd2e4cd6b8a055fe10409cf513b79a244fedf1`. Each digest covers each sorted log filename, a NUL byte, and the file bytes, concatenated in filename order. Wall-clock timings vary between runs.

## Following checkpoint

At length 263, stride 263 has no aligned comparison. The construction establishes the held period from an earlier record with observable overlap. The next fixture keeps the 264-row cold and returning held-period records, so the existing bootstrap can prove the held stride. Only the compact target and control records are shortened to 263 rows. The complete stride-257 offset-0 match and the two visible first-prefix matches cover offsets 0–5, its entire six-row overlap. The complete stride-257 offset-1 window also matches. All three cohorts retain a complete over-budget short proof.

The target uses the same switches on the 263-row compact record. The missing offset-0 control uses positions 0, 1, 10, 11, and 258. It preserves the complete offset-1 window and both visible first-prefix matches, while offset 0 differs. The visible-first disagreement control uses positions 0, 1, 10, 11, 257, 258, and 262. Its offset-0 and offset-1 windows are complete matches, while first-prefix offset 5 differs. The warm target can be tested using the already verified long period and an exact stride-257 proof, with zero stride-263 comparisons in the compact record itself.

Independent affine replay accepted 576 records in each of the three 36-stream cohorts. The length-264 candidate chose stride 128 on all 1,188 checked compact records. A following study can test this warm-only transition on 36 native target cells and 8,967 historical cells.
