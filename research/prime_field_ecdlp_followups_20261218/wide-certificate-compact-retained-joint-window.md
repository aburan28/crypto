# Intersecting disjoint phase windows in warm length-257 replay

## Checkpoint

Start with the four-row ambiguity cohort from PR #258. Copy stride-263 seed rows 29–32 to offsets 51–54. The 257-row body begins at phase 9. Its first later window at offsets 6–9 matches phases 0 and 9. Its second later window at offsets 20–23 matches phases 9 and 31. Both witnesses are ambiguous, and their intersection contains only phase 9.

For the joint-ambiguity control, also copy seed rows 29–32 to offsets 20–23. This adds phase 0 to the second set. The remaining body rows still distinguish phases 0 and 9. The changed-valid and invalid controls alter body row 112, preserving both witness windows. The held 264-row records keep their stride-263 witnesses.

| Cohort | Phases matching rows 6–9 | Phases matching rows 20–23 | Joint phases | Full matching phases | Affine decision for compact records |
| --- | --- | --- | --- | --- | --- |
| Exact | {0, 9} | {9, 31} | {9} | {9} | Accept |
| Changed-valid | {0, 9} | {9, 31} | {9} | Empty | Accept |
| Jointly ambiguous | {0, 9} | {0, 9, 31} | {0, 9} | {9} | Accept |
| Invalid arithmetic | {0, 9} | {9, 31} | {9} | Empty | Reject |

The affine oracle and exhaustive comparisons of all 263 phases independently checked 144 decisions and 99 compact geometries in each cohort across three fields and seeds 133–135. Every earlier timing grid is preserved. This study adds nine targets to 9,228 historical cells.

## Reproduce the frozen baseline

Use an available CPU for `taskset`.

```bash
git worktree add --detach /tmp/compact-pr258 b784c51c98e50399c5880096206ffaf7bc0381bc
source_dir=research/prime-field-ecdlp-followups
PYTHONPATH=. taskset -c 0 python3 "$source_dir/compact-retained-joint-window-checkpoint.py" \
    --baseline "/tmp/compact-pr258/$source_dir"
```

Each native baseline observation is the median of 45 groups of 48 warm-file open, verification, and close decisions with prepared table identity. The matched comparison will share that identity and file for the baseline and candidate.

Frozen PR #258 passed 144 UBSan file decisions across four read caps and recorded zero retained-prefix replays for these cohorts.

| Read cap | Stream medians | Minimum (µs) | Median (µs) | Maximum (µs) |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 9 | 17.405 | 17.952 | 19.098 |
| 12,378 bytes | 9 | 17.963 | 18.467 | 19.026 |
| 18,558 bytes | 9 | 17.602 | 17.663 | 18.776 |

## Exact replay condition

After the initial full comparison fails, the verifier tests both fixed windows at that phase. It declines a retry if both still agree. Otherwise it scans the retained seed once, using the first window's first-row word as a filter. At each surviving offset it compares both four-row windows, with the second offset translated and reduced modulo 263. A second joint match cancels the nomination. A unique match can trigger one full alternative comparison against that retained seed.

An exact earlier replay matches both windows because it matches all 257 rows. Intersecting with the second witness cannot remove an exact phase or add any phases to a singleton witness set. At phase 9 the full comparison covers 254 rows before wraparound and three after it. The retained-prefix path reads the retained seed and metadata without modifying them. It relies on existing arithmetic and framing checks whenever a full replay cannot be proved.

The target-only pilot had a minimum native median of 1.813631× across nine cells. The matched timing pools exclude the pilot.

## UBSan controls

The focused checks covered 288 file decisions, 1,980 joint-window attempts, 1,584 alternative full comparisons, and 1,116 replays. A jointly ambiguous witness triggered no alternative comparison. The changed-valid and invalid bodies failed full equality and used arithmetic. Direct probes checked all 263 phases, every wrapped position of both windows, evidence missing from either window, disjoint phase sets, and multiple joint matches.

All 36 pipe decisions matched expectations, including partial headers and bodies. The stride-128 choice matched at the in-record boundary for 396 pairs of byte-identical prefixes with opposite stride-257 continuations. Both retained slots replayed in 144 historical target decisions. The proof probes enforce 24,720 staging bytes, at most one refresh proof attempt per refill, and unchanged rejection snapshots.

The matched GCC build grew `.text` from 400,049 to 400,129 bytes and `.period_tie_text` from 4,637 to 4,645 bytes. The matched timing grid includes this layout change.

All 27,684 historical decisions and 14 path counters matched frozen PR #258. Complete UBSan sweeps passed at 61, 62, and 63 bits. All 36 repository tests passed.

## Reproduce verification and timing

The study freezes PR #258 at `b784c51c98e50399c5880096206ffaf7bc0381bc`. The candidate native source is `6f258d091a98152ff18f4070e0c5b910bf418ce2`. The matched measurements use GCC 14.2.0 and Python 3.12.14 on an x86-64 Intel Xeon Platinum 8573C host. Three pinned timing workers run during UBSan verification, and a fourth joins when field sweeps finish.

The protocol fixes 12 native passes for 332,532 pairs and three separate caller-inclusive passes for 83,133 pairs. Each pair uses one CPU and one warm file. Native pairs share prepared table identity. The historical pairs summarize 15 groups of 24 decisions. Target pairs summarize 45 groups of 48 decisions. Both modes use alternating four-decision blocks, fixed labeled fixture permutations, and rotating cap order. Cell medians pool the three seeds by fixture, field, and cap. Paired ratios use the lower rounding bound of the baseline time and the upper rounding bound of the candidate time.

The independent audit seeded a Python `Random` with `259000 + 31 * ord(label) + cap`, shuffled the width-major `(bits, seed)` pairs, then shuffled the worklist for each pair using the same generator. It recomputed each ratio as the rational number `(2 * B - 1) / (2 * C + 1)`, where `B` and `C` are the printed times in nanoseconds.

```bash
source_dir=research/prime-field-ecdlp-followups
baseline_dir=/tmp/compact-pr258/$source_dir
PYTHONPATH=. python3 "$source_dir/compact-retained-joint-window-probes.py" "$baseline_dir" --with-history
PYTHONPATH=. python3 "$source_dir/wide-certificate-streaming.py" --sanitize --checks-only --read-ahead
python3 -m unittest discover -s tests -q
for label in {a..l} {X..Z}; do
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
        "$baseline_dir" "joint-window-$mode" "$label" --retained-joint-window --long-targets \
        --balanced-blocks "${options[@]}" --cap "${caps[0]}" --cap "${caps[1]}" --cap "${caps[2]}"
done
for cap in 0 12378 18558; do
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" joint-window-native/cap"$cap"-{a..l}.log --retained-joint-window
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" joint-window-caller/cap"$cap"-{X..Z}.log --retained-joint-window
done
```

## Native results

All 332,532 matched pairs followed the declared fixture permutations. The repository summarizer and an independent rational-arithmetic audit agreed. All nine target medians met 1.25×, and all 9,228 historical medians met 0.95×.

| Read cap | Target cells | Minimum target ratio | Historical cells | Minimum historical ratio | Minimum among PR #258 targets |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 3 | 1.991304× | 3,222 | 0.974549× | 0.990883× |
| 12,378 bytes | 3 | 1.974609× | 3,003 | 0.977996× | 0.990558× |
| 18,558 bytes | 3 | 1.987875× | 3,003 | 0.980072× | 0.991452× |

## Caller-inclusive results

The separate caller pool audited all 83,133 matched pairs. It includes Python file handling, the wrapper call, table identity preparation, and native verification. All nine target medians cleared 1.25×, and all 9,228 historical medians cleared 0.95×. This pool contributed nine paired ratios per cell.

| Read cap | Minimum target ratio | Targets below 1.25× | Minimum historical ratio | Historical below 0.95× |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 1.603357× | 0 | 0.959251× | 0 |
| 12,378 bytes | 1.603941× | 0 | 0.954024× | 0 |
| 18,558 bytes | 1.615238× | 0 | 0.960882× | 0 |

The native pool SHA-256 is `45c13adf95bdc232c04aaab52f3cca0ad9aac8bcee06257a36f7f23729e5c4f7`. The caller pool SHA-256 is `fe04f079f229a3124d856fe6c5c78aa726ac8aad204ee02a6827cb0500ac7466`. Each digest covers the sorted log names, a NUL byte after each name, and the corresponding file bytes.

The timings cover synthetic certificates and warm files on one host. Wall-clock timings vary by run.
The GitHub Actions budget prevented the hosted screenshot check from starting. [Hosted check annotation](https://github.com/isogeny-labs/isogeny-labs/actions/runs/50234445781/job/154931945918)

## Following checkpoint

Pairwise ambiguity can persist across three windows even when all three identify one phase. From the four-row ambiguity cohort, set the witnesses at body offsets 6–9, 20–23, and 45–48 to have phase sets {0, 9, 31}, {0, 9, 67}, and {9, 31, 67}. The pairwise intersections are {0, 9}, {9, 31}, and {9, 67}. The full intersection is {9}. Copying the third window into phase 0 as well makes {0, 9} survive all three witnesses.

The checkpoint verifies 99 exact and 99 changed-valid prefixes in each geometry. Exhaustive enumeration finds only phase 9 matching the full exact bodies and no phase matching the changed-valid bodies. All these bodies pass the independent affine oracle. A later study can test three fixed windows in the same bounded scan, then verify the complete 257-row body at a unique joint phase.
