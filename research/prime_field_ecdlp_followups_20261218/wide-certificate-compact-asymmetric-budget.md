# Compact ties at length 268 with an asymmetric change budget

The length-268 geometry has complete exclusive stride-257 windows at offsets 0 and 1. The windows compare offsets 0–3 and 1–4, covering every row in the stride-263 overlap. One visible stride-263 row agrees at offset 4. Exactly four changes must therefore occupy offsets 0–3. For stride 257 the earlier windows and complete offset-4 first prefix require equality at offsets 0–7. Its overlap has eleven rows. Exactly three changes must occupy offsets 8–10. Both offset-12 second windows are empty.

The target first copies offsets 0–10 into offsets 257–267 of the length-268 record, then switches positions 0, 1, 10, 11, 257, 258, 265, and 266. The independent disagreement control switches positions 1, 4, 10, 258, 261, 265, and 266. Both keep the two complete exclusive witnesses, the three-and-four change counts, and the complete over-budget short proof. Cold stride-263 records copy row 2 to row 265 so the complete offset-1 witness is present.

## Frozen checkpoint

The baseline is PR #242 at `f788db7afdc4602811bdb6da92aca317f481ea2e`. The checkpoint verifies both affine cohorts and the frozen stride-128 choice. It measures the frozen native reader in groups of 48 complete warm-file decisions using prepared table identity.

Independent affine replay accepted all 576 records in each 36-stream cohort. The target and disagreement cohorts each supplied 396 records with the required witnesses and change counts. The frozen UBSan selector chose stride 128 on all 792. The fixture, width, seed, and cap audit matched all 108 baseline observations.

| Read cap | Observations | Minimum (µs) | Median (µs) | Maximum (µs) |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 36 | 13.095 | 15.8185 | 21.169 |
| 12,378 bytes | 36 | 14.596 | 14.9965 | 18.781 |
| 18,558 bytes | 36 | 13.090 | 14.5790 | 16.271 |

All earlier timing grids match the frozen versions, and all 36 repository tests pass. This checkpoint measures one host with synthetic certificates and warm files.

```sh
git worktree add --detach /tmp/compact-pr242 f788db7afdc4602811bdb6da92aca317f481ea2e
PYTHONPATH=. taskset -c 0 python3 research/prime-field-ecdlp-followups/compact-asymmetric-budget-checkpoint.py \
    --baseline /tmp/compact-pr242/research/prime-field-ecdlp-followups
```

## Selector and controls

The selector checks a complete over-budget short seed and records the three actual stride-257 changes. The exact proof verifies the full seed and each changed tail row before retention. The uncapped bootstrap reserves space for stride 263. The offset-1 witness can nominate it for a full proof.

The earlier length-269 study used a length-268 control with an incomplete offset-2 window. Its offset-1 window is complete, and the record meets the exact length-268 target geometry. This is the intended change in nomination. The length-267 control has only three rows in the offset-1 stride-263 window and keeps stride 128.

The targeted UBSan checks matched 2,592 stream decisions and 72 pipe decisions. All 396 target nominations picked stride 257, and all 396 visible-first disagreement records and 216 individual controls kept stride 128. Both retained slots were exercised in 144 decisions. The wrapper checked the 24,720-byte fixed staging area, at most one proof attempt per refill, and 576 unchanged rejection snapshots. Exactly 216 cold-admission decisions tested complete, missing, and truncated offset-1 witnesses. Another 72 malformed cold bootstrap inputs retained the witness and failed proof without changing retained state.

Full UBSan arithmetic and stream sweeps passed separately at 61, 62, and 63 bits. The first historical replay matched the decisions and path counters and reached the final count assertion, where the test harness lacked the PR #242 grid entry. After adding the entry, the replay passed all 26,361 historical decisions and matched all seven path counters against PR #242. The native sources were byte-identical across the two runs. All 36 repository tests passed.

## Predeclared pools

The native comparison requires 36 target medians at or above 1.25× and 8,787 historical medians at or above 0.95×. It uses common prepared table identity and full warm-file open, verification, and close. Fifteen passes contribute 397,035 native pairs. Three separate caller-inclusive passes contribute 79,407 pairs. Targets use 45 groups of 48 decisions per reader and historical fixtures use 15 groups of 24. Both pools alternate four-decision blocks and rotate cap order, with deterministic fixture permutations and three seeds per cell. The cell median uses the conservative ratio `(baseline − 0.0005 µs) / (candidate + 0.0005 µs)` for each recorded pair.

The executable sources are frozen at `398d70a5ccb2c631bc225f7a75f9646a05bd33f7`. The run used Intel Xeon Platinum 8573C cores, Linux 6.18.64, GCC 14.2.0, and Python 3.12.14. Up to four workers ran independent passes pinned to separate logical CPUs. Each pair ran both readers on the same CPU against the same warm file. The commands below replay the grid serially.

```sh
source_dir=research/prime-field-ecdlp-followups
baseline_dir=/tmp/compact-pr242/$source_dir
PYTHONPATH=. python3 "$source_dir/compact-asymmetric-budget-probes.py" "$baseline_dir" --with-history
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
        "$baseline_dir" "length-268-$mode" "$label" --asymmetric-budget --long-targets \
        --balanced-blocks "${options[@]}" --cap "${caps[0]}" --cap "${caps[1]}" --cap "${caps[2]}"
done
for cap in 0 12378 18558; do
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" length-268-native/cap"$cap"-{a..o}.log --asymmetric-budget
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" length-268-caller/cap"$cap"-{x..z}.log --asymmetric-budget
done
```

## Native results

All 397,035 pairs matched the declared fixture permutations. All 36 target cells cleared 1.25× and all 8,787 historical cells cleared 0.95×. The repository summarizer and the independent rational-arithmetic audit agreed. All 45 pairs in each slowest target cell exceeded 1.25×.

| Read cap | Target cells | Minimum target ratio | Historical cells | Minimum historical ratio | Minimum among PR #242 targets |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 12 | 1.555792× | 3,075 | 0.978303× | 0.990328× |
| 12,378 bytes | 12 | 1.709272× | 2,856 | 0.977691× | 0.992150× |
| 18,558 bytes | 12 | 1.556269× | 2,856 | 0.980585× | 0.992994× |

The timing conclusions cover synthetic fixtures in warm files on this host. The Actions budget prevented the hosted screenshot check from starting. [Hosted check annotation](https://github.com/isogeny-labs/isogeny-labs/actions/runs/49938300056/job/153919411620)

## Caller-inclusive results

All 79,407 caller-inclusive pairs matched their declared permutations. They include Python's file open and close, the wrapper call, table identity recomputation, and native verification. All 36 target medians exceeded 1.25×. Twenty historical medians fell below 0.95×, and all 36 PR #242 target medians in that pool cleared 0.95×. This pool has nine pairs per cell. The native acceptance pool has 45 pairs per cell and shares prepared table identity.

| Read cap | Target cells | Minimum target ratio | Historical cells | Minimum historical ratio | Historical below 0.95× |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 12 | 1.329122× | 3,075 | 0.936695× | 5 |
| 12,378 bytes | 12 | 1.403117× | 2,856 | 0.926880× | 5 |
| 18,558 bytes | 12 | 1.325168× | 2,856 | 0.926514× | 10 |

The native pool SHA-256 is `b964f389ccf0a2885c2c4ca74bbacd73bdb2af23dac48a4ccd71c9c43b05fb8f`. The caller pool SHA-256 is `8138043761e957dee2db633a24038603fd95dcbe343c268b19fdf97f672f7ea3`. Each digest covers the log filenames, a NUL byte after each filename, and the corresponding log bytes, concatenated in filename order. Wall-clock timings vary between runs.

## Following checkpoint

At length 267, stride 263 has no visible first-prefix row. A complete offset-0 window covers all four of its aligned comparisons. With exactly four changes they differ at offsets 0–3. For stride 257, the complete offset-0 window and complete first prefix require equality at offsets 0–7, so its two changes must occupy offsets 8–9. The offset-1 stride-257 window is complete, and the corresponding stride-263 window has three visible mismatches.

The target truncates the length-268 construction to 267 rows and uses the same switches. An independent control switches positions 0, 1, 8, 10, 11, 258, 265, and 266. It preserves both exact change counts and the complete stride-257 offset-1 and first-prefix windows, but loses the complete offset-0 match at stride 257. A second control switches positions 1, 10, 11, 258, 265, and 266. Its complete offset-0 window still matches only stride 257, and stride 263 has three changes. All three keep the complete over-budget short proof. Cold stride-263 records copy rows 0–3 to rows 263–266 to supply the complete offset-0 witness.

Independent affine replay accepted all 576 records in each of the three 36-stream cohorts, and the length-268 candidate selected stride 128 on all 1,188 checked records. A following study can test the exact two-and-four budget on 36 native target cells and 8,823 historical cells.
