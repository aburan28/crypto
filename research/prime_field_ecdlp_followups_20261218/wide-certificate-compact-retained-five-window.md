# Intersecting five phase windows in warm length-257 replay

## Checkpoint

The compact body begins at phase 9 of a verified stride-263 seed. Each four-row template is copied from phase 9 into the supported rival phases. A destination at phase `p` begins at seed row `p + offset`, where `offset` is the first row of the body witness.

| Body offsets | Matching phases | Omitted rival |
| --- | --- | --- |
| 6–9 | {0, 9, 110, 114, 144} | 30 |
| 20–23 | {0, 9, 30, 114, 144} | 110 |
| 45–48 | {0, 9, 30, 110, 144} | 114 |
| 70–73 | {0, 9, 30, 110, 114} | 144 |
| 96–99 | {9, 30, 110, 114, 144} | 0 |

Every four-window intersection includes phase 9 and the rival omitted by the unused window. The five-way intersection is {9}. Adding phase 0 to the last window gives {0, 9} while the exact body still has one full match. The changed-valid and invalid controls each modify only body row 112, preserve all five witness windows, and have no full match.

The affine oracle and exhaustive comparison against all 263 phases verified 99 compact geometries and 144 decisions in each cohort across three fields and seeds 133–135. Frozen PR #261 preserved all 144 UBSan file decisions across four read caps and recorded zero retained-prefix replays. All earlier timing grids are unchanged. The new grid adds nine native targets to 9,255 historical cells.

## Reproduce the frozen baseline

Use an available CPU for `taskset`.

```bash
git worktree add --detach /tmp/compact-pr261 65b0de8a279834f30c6ad0a21b82acfb178bc6b8
source_dir=research/prime-field-ecdlp-followups
PYTHONPATH=. taskset -c 0 python3 "$source_dir/compact-retained-five-window-checkpoint.py" \
    --baseline "/tmp/compact-pr261/$source_dir"
```

Each native baseline observation is the median of 45 groups of 48 warm-file open, verification, and close decisions with prepared table identity. The matched study will share the same prepared identity and file between the baseline and candidate.

| Read cap | Stream medians | Minimum (µs) | Median (µs) | Maximum (µs) |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 9 | 17.501 | 17.599 | 18.006 |
| 12,378 bytes | 9 | 18.004 | 18.077 | 18.409 |
| 18,558 bytes | 9 | 17.481 | 17.679 | 18.387 |

## Exact replay condition

After the first full mismatch, the existing retained scan checks all five window intersections together. It rejects a failed phase that agrees in every window because any different match would be ambiguous. The scan compares the complete four-row windows at each retained phase that passes the anchor filter. A unique different phase may nominate one comparison across all 257 present rows. A changed row anywhere in either span sends the body to arithmetic.

An alternative with an exact full match and a unique four-window witness also matches the fifth window. The added intersection therefore preserves earlier successful replays. The initial full comparison still returns immediately on equality.

## UBSan controls

The direct probes cover all 263 phases, wraparound in every witness window, a missing row in each window, and both empty and ambiguous intersections. The focused stream checks passed 288 file decisions across four read caps. They counted 1,980 nomination attempts, 1,584 complete alternative comparisons, and 1,116 retained-prefix replays. Ambiguous evidence triggered zero alternative comparisons. Both row-112 controls reached the full comparison before falling back to arithmetic.

All 36 pipe decisions matched, including incomplete headers and bodies. The stride-128 nomination matched for 396 pairs with byte-identical prefixes and opposite stride-257 continuations. Both retained slots replayed in 144 historical decisions. The refresh proof probes enforce 24,720 staging bytes, at most one proof attempt per refill, and unchanged rejection snapshots.

All 27,765 historical decisions and 14 path counters matched frozen PR #261. Complete UBSan sweeps passed at 61, 62, and 63 bits. All 36 repository tests passed.

## Matched study

The fixed plan has 12 native passes for 333,504 pairs and three separate caller-inclusive passes for 83,376 pairs. A native pair shares one pinned CPU, one warm file, and prepared table identity. It measures the full open, verification, and close. A caller pair also includes Python file handling and table identity preparation. Both modes alternate four-decision blocks, rotate cap order, and use the fixture permutation seed `262000 + 31 * ord(label) + cap`.

Historical observations use 15 groups of 24 decisions and target observations use 45 groups of 48. Cell medians pool all three seeds by fixture, field, and cap. The independent audit checks permutations and computes the lower bound on each ratio as `(2 * B - 1) / (2 * C + 1)`, with printed times `B` and `C` in nanoseconds.

The native gates are 1.25× for each of nine targets and 0.95× for each of 9,255 historical cells. The target-only pilot had a minimum median of 1.622171× over 27 matched pairs. The fixed pools exclude these observations.

## Reproduce verification and timing

The measured native source is `0e49d71e5a84be79526f87973a8655e346f7522f`. Use the frozen PR #261 worktree above. The measurements use GCC 14.2.0 and Python 3.12.14 on an x86-64 Intel Xeon Platinum 8573C host. Three timing workers run during UBSan verification, and a fourth joins after the field sweeps.

```bash
source_dir=research/prime-field-ecdlp-followups
baseline_dir=/tmp/compact-pr261/$source_dir
PYTHONPATH=. python3 "$source_dir/compact-retained-five-window-probes.py" "$baseline_dir" --with-history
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
        "$baseline_dir" "five-window-$mode" "$label" --retained-five-window --long-targets \
        --balanced-blocks "${options[@]}" --cap "${caps[0]}" --cap "${caps[1]}" --cap "${caps[2]}"
done
for cap in 0 12378 18558; do
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" five-window-native/cap"$cap"-{a..l}.log --retained-five-window
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" five-window-caller/cap"$cap"-{X..Z}.log --retained-five-window
done
```

## Native results

All 333,504 matched pairs followed the declared fixture permutations. The repository summarizer and an independent rational-arithmetic audit agreed. All nine target medians met 1.25×, and all 9,255 historical medians met 0.95×.

| Read cap | Target cells | Minimum target ratio | Historical cells | Minimum historical ratio | Minimum among PR #261 targets |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 3 | 1.802905× | 3,231 | 0.969291× | 0.975664× |
| 12,378 bytes | 3 | 1.804398× | 3,012 | 0.975589× | 0.983739× |
| 18,558 bytes | 3 | 1.806800× | 3,012 | 0.966138× | 0.977041× |

## Caller-inclusive results

The separate caller pool audited all 83,376 matched pairs. It includes Python file handling, the wrapper call, table identity preparation, and native verification. All nine target medians met 1.25×. Of the 9,255 historical medians, 14 fell below 0.95×. All nine PR #261 targets met 0.95×. This pool contributed nine paired ratios per cell.

| Read cap | Minimum target ratio | Targets below 1.25× | Minimum historical ratio | Historical below 0.95× |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 1.526008× | 0 | 0.940271× | 2 |
| 12,378 bytes | 1.492857× | 0 | 0.929090× | 7 |
| 18,558 bytes | 1.514270× | 0 | 0.930897× | 5 |

The lowest historical caller median was 0.929090× for the 63-bit `compactthirdheld289263-start` fixture at 12,378 bytes. Its native median was 0.983344×.

The native pool SHA-256 is `9943614e5ea826e8ff7f256f98a1ca77436945350cb1f6ae45fc0451f7b8768c`. The caller pool SHA-256 is `9984e98ef0b7e846978084d725901dca14a95477ed1fd5cb4dce80f0a406f037`. Each digest covers the sorted log names, a NUL byte after each name, and the corresponding file bytes.

The timings cover synthetic certificates and warm files on one host. Wall-clock timings vary by run.

The GitHub Actions budget prevented the hosted screenshot check from starting. [Hosted check annotation](https://github.com/isogeny-labs/isogeny-labs/actions/runs/50268695298/job/155045200329)

## Following checkpoint

Six windows can leave every five-window subset ambiguous. Use body offsets 6–9, 20–23, 45–48, 70–73, 96–99, and 110–113. Each window matches phase 9 and all but one of the rivals {0, 18, 118, 128, 138, 148}. The omitted rivals in order are 18, 118, 128, 138, 148, and 0. Each five-window subset retains the rival omitted by the unused window along with phase 9. All six isolate phase 9. Adding phase 0 to the sixth window changes the joint match to {0, 9}.

The changed-valid and invalid controls move to body row 120 to leave all witnesses intact. Exhaustive comparison over the 263 rotations and an independent affine oracle check 99 compact geometries and 144 decisions in each of the four cohorts.

```bash
source_dir=research/prime-field-ecdlp-followups
PYTHONPATH=. python3 "$source_dir/compact-retained-six-window-checkpoint.py"
```

The next objective is a six-window intersection in one retained scan, followed by the same full 257-row comparison. Repeat the wraparound and historical counter checks. Test nine new native targets and 9,264 historical cells with the same native thresholds and report caller-inclusive results separately.
