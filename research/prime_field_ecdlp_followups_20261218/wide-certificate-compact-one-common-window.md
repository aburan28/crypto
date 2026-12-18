# Compact ties at length 267 with one complete common window

The complete offset-0 window covers all four stride-263 comparisons. With exactly four differences, they differ at offsets 0–3. The stride-263 offset-1 window exposes three mismatches, and its offset-4 first prefix is empty. At stride 257, agreement in the complete offset-0 window and the full first prefix forces equality through offset 7. The overlap has ten rows, and exactly two differences must occupy offsets 8–9. The stride-257 offset-1 window is complete. Both offset-12 second windows are empty.

The target starts from the stride-257 template and switches positions 0, 1, 10, 11, 257, 258, 265, and 266. The missing offset-0 control switches positions 0, 1, 8, 10, 11, 258, 265, and 266. It retains the complete stride-257 offset-1 window and first prefix and both exact change counts. The three-longer-change control switches positions 1, 10, 11, 258, 265, and 266, retaining the complete exclusively stride-257 offset-0 witness. All three have a complete over-budget short proof. For cold stride-263 records, rows 263–266 copy rows 0–3 to supply the full offset-0 witness.

## Frozen checkpoint

The reference is PR #243 at `a2144ce98968085fb066f1f45b56d9255df87569`. The verifier measures the frozen native reader using prepared table identity in groups of 48 complete warm-file decisions.

Independent affine replay accepted 576 records in each of the three 36-stream cohorts. Each cohort supplied 396 records with its declared witnesses and changes. The frozen UBSan selector chose stride 128 on all 1,188. The baseline audit matched all 108 observations by fixture, width, seed, and cap.

| Read cap | Observations | Minimum (µs) | Median (µs) | Maximum (µs) |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 36 | 12.951 | 13.7290 | 22.309 |
| 12,378 bytes | 36 | 12.587 | 14.0695 | 17.034 |
| 18,558 bytes | 36 | 12.354 | 13.0495 | 14.583 |

All earlier timing grids match the frozen versions, and all 36 repository tests passed. The checkpoint times synthetic certificates and warm files on one host.

```sh
git worktree add --detach /tmp/compact-pr243 a2144ce98968085fb066f1f45b56d9255df87569
PYTHONPATH=. taskset -c 0 python3 research/prime-field-ecdlp-followups/compact-one-common-window-checkpoint.py \
    --baseline /tmp/compact-pr243/research/prime-field-ecdlp-followups
```

## Selector and controls

At length 267 the already checked stride-257 offset-0 and first-prefix windows cover offsets 0–7, so the complete offset-1 window also agrees. Exactly four changes across the four stride-263 comparisons certify disagreement in the three offset-1 rows. The selector separately checks that the complete short proof is over budget. It passes only the two changed row offsets to the existing aligned proof, which verifies the full stride-257 seed and each changed tail row.

The cold fallback requires the complete stride-263 offset-0 witness and the exact arithmetic and aligned-overlap proof. The uncapped reader reserves room for this candidate. The length-268 incomplete offset-1 control already has a complete offset-0 witness and is the new 267-row target. The new length-266 control has an incomplete offset-0 window and keeps stride 128.

Under UBSan, all 396 targets nominated stride 257. Both independent sets of 396 controls and 216 individual controls kept stride 128. The native verifier matched 2,592 stream decisions and 72 pipe decisions. Both retained slots were exercised in 144 decisions. The wrapper verified 24,720 fixed staging bytes, at most one proof attempt per refill, and 576 unchanged proof-rejection snapshots. Cold checks verified 216 admissions with complete, missing, or truncated offset-0 windows. Another 72 malformed cold inputs preserved the witness and failed the exact proof without changing retained state.

Full UBSan arithmetic and stream sweeps passed separately at 61, 62, and 63 bits. The first historical run reached a stale expected nomination inherited from the length-269 study. The corrected harness expects stride 257 for the length-268 control with incomplete offset-2 evidence, as picked by the frozen PR #243 reader. With byte-identical native sources, the corrected replay matched all 26,469 historical decisions and seven path counters. All 36 repository tests passed.

## Predeclared pools

The native comparison requires 36 target medians at or above 1.25× and 8,823 historical medians at or above 0.95×. It shares prepared table identity and times open, verification, and close of the warm file. Fifteen passes contribute 398,655 native pairs. Three separate caller-inclusive passes contribute 79,731 pairs. Targets use 45 groups of 48 decisions per reader and historical fixtures use 15 groups of 24. Both pools alternate four-decision blocks, rotate cap order, and use deterministic fixture permutations and three seeds per cell. The cell median uses the conservative ratio `(baseline − 0.0005 µs) / (candidate + 0.0005 µs)` for each recorded pair. The timing CLI selects this grid with `--one-common-window`.

The executable sources are frozen at `b3ceedf83ac32254b9ff36a4adc2ac023c08b55f`. The run used Intel Xeon Platinum 8573C cores, Linux 6.18.64, GCC 14.2.0, and Python 3.12.14. Up to four workers ran independent passes pinned to separate logical CPUs. Each pair ran both readers on the same CPU against the same warm file. The commands below replay the grid serially.

```sh
source_dir=research/prime-field-ecdlp-followups
baseline_dir=/tmp/compact-pr243/$source_dir
PYTHONPATH=. python3 "$source_dir/compact-one-common-window-probes.py" "$baseline_dir" --with-history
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
        "$baseline_dir" "length-267-$mode" "$label" --one-common-window --long-targets \
        --balanced-blocks "${options[@]}" --cap "${caps[0]}" --cap "${caps[1]}" --cap "${caps[2]}"
done
for cap in 0 12378 18558; do
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" length-267-native/cap"$cap"-{a..o}.log --one-common-window
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" length-267-caller/cap"$cap"-{x..z}.log --one-common-window
done
```

## Native results

All 398,655 pairs matched the declared fixture permutations. All 36 target medians cleared 1.25× and all 8,823 historical medians cleared 0.95×. The repository summarizer and independent rational-arithmetic audit agreed. All 45 pairs in each slowest target cell exceeded 1.25×.

| Read cap | Target cells | Minimum target ratio | Historical cells | Minimum historical ratio | Minimum among PR #243 targets |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 12 | 1.543136× | 3,087 | 0.967121× | 0.992778× |
| 12,378 bytes | 12 | 1.481453× | 2,868 | 0.977925× | 0.991093× |
| 18,558 bytes | 12 | 1.491023× | 2,868 | 0.982198× | 0.996670× |

These timings cover synthetic fixtures and warm files on this host. The Actions budget prevented the hosted screenshot check from starting. [Hosted check annotation](https://github.com/isogeny-labs/isogeny-labs/actions/runs/49953274065/job/153970179238)

## Caller-inclusive results

All 79,731 caller-inclusive pairs matched the declared fixture permutations. These intervals include Python file open and close, the wrapper call, table identity recomputation, and native verification. All 36 target medians exceeded 1.25×. Twenty-five historical medians fell below 0.95×, and all 36 PR #243 target medians in this pool exceeded 0.95×. The caller-inclusive pool has nine pairs per cell. The native pool has 45 pairs per cell and shares prepared table identity.

| Read cap | Target cells | Minimum target ratio | Historical cells | Minimum historical ratio | Historical below 0.95× |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 12 | 1.321401× | 3,087 | 0.930258× | 10 |
| 12,378 bytes | 12 | 1.280431× | 2,868 | 0.930549× | 7 |
| 18,558 bytes | 12 | 1.287248× | 2,868 | 0.937746× | 8 |

The native pool SHA-256 is `3a37567416fcd5a709033787a4c555965b1ed29e647e47fc4762d0fbde634018`. The caller pool SHA-256 is `0b9f9031975e57a5899a0a87415197a7ed1c912194a02335f04d9c0e19884725`. Each digest covers the log filenames, a NUL byte after each filename, and the corresponding log bytes, concatenated in filename order. Wall-clock timings vary between runs.

## Following checkpoint

At length 266, the stride-263 offset-0 comparison has three visible rows and spans its entire overlap. Exact disagreement in all three forces its changes to offsets 0–2. The complete stride-257 offset-0 window and first prefix force equality at offsets 0–7, leaving only offset 8 in its nine-row overlap. The stride-257 offset-1 window is complete, while the stride-263 counterpart has two mismatches. No stride-263 first-prefix row or offset-12 second-window row is visible.

The target truncates the length-267 construction and omits its switch at position 266. The missing offset-0 control switches positions 0, 1, 8, 10, 11, 258, and 265. It preserves both exact budgets and the complete stride-257 offset-1 window and first prefix. The two-longer-change control switches positions 1, 10, 11, 258, and 265, preserving the complete stride-257 offset-0 match. All three keep the complete over-budget short proof. Cold stride-263 records copy rows 0–2 to rows 263–265 to match their full three-row overlap.

Independent affine replay accepted all 576 records in each of the three 36-stream cohorts. The length-267 candidate selected stride 128 on all 1,188 checked records. A following study can test the exact one-and-three budget on 36 native target cells and 8,859 historical cells.
