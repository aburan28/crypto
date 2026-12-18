# Intersecting four phase windows in warm length-257 replay

## Checkpoint

Start with the four-row ambiguity cohort from PR #258. The compact body begins at phase 9 of a verified stride-263 seed. For each witness, copy its four-row template from phase 9 into the listed rival phases. A destination for phase `p` starts at `p + offset` in the retained seed, where `offset` is the first body row of the witness.

| Body offsets | Matching phases | Omitted rival |
| --- | --- | --- |
| 6–9 | {0, 9, 121, 180} | 90 |
| 20–23 | {0, 9, 90, 180} | 121 |
| 45–48 | {0, 9, 90, 121} | 180 |
| 70–73 | {9, 90, 121, 180} | 0 |

Each three-window intersection contains phase 9 and the rival omitted by the unused window. All four windows together identify phase 9. Adding phase 0 to the fourth window gives an ambiguous joint match at phases 0 and 9, while the complete body still agrees only at phase 9.

| Cohort | Four-window intersection | Full matching phases | Affine decision for compact records |
| --- | --- | --- | --- |
| Exact | {9} | {9} | Accept |
| Changed-valid row 112 | {9} | Empty | Accept |
| Four-window ambiguity | {0, 9} | {9} | Accept |
| Invalid result at row 112 | {9} | Empty | Reject |

Both row-112 controls preserve all witness windows. The independent affine oracle and exhaustive comparison of all 263 phases check 144 decisions and 99 compact geometries per cohort across three fields and seeds 133–135. The all-257 comparison still distinguishes the exact and changed-valid bodies. Every earlier grid is preserved. This study adds nine targets to 9,246 historical cells.

## Reproduce the frozen baseline

Use an available CPU for `taskset`.

```bash
git worktree add --detach /tmp/compact-pr260 0d0f58306795e17cf6bada1d25bb38544b260a4d
source_dir=research/prime-field-ecdlp-followups
PYTHONPATH=. taskset -c 0 python3 "$source_dir/compact-retained-four-window-checkpoint.py" \
    --baseline "/tmp/compact-pr260/$source_dir"
```

Each native observation is the median of 45 groups of 48 warm-file open, verification, and close decisions with prepared table identity. The matched study will share the prepared identity and file between baseline and candidate.

Frozen PR #260 passed 144 UBSan file decisions across four read caps and recorded zero retained-prefix replays for these cohorts.

| Read cap | Stream medians | Minimum (µs) | Median (µs) | Maximum (µs) |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 9 | 18.014 | 18.201 | 19.931 |
| 12,378 bytes | 9 | 18.225 | 18.569 | 19.114 |
| 18,558 bytes | 9 | 17.855 | 18.149 | 20.031 |

## Exact replay condition

After the initial full mismatch, the verifier checks the four windows together in one retained phase scan. A failed phase that matches all four witnesses already rules out a unique different phase. Otherwise, the scan filters retained rows by the first witness's anchor word and checks complete four-row equality at each of the four offsets. Two matches stop the scan. One match nominates an alternative for a complete comparison of all 257 rows, using both contiguous spans when the record wraps. The witnesses supply phase evidence. Full equality to the verified seed supplies the proof for replay.

An alternative that passed the previous three-window check and the full comparison also agrees at the fourth window. Intersecting with that window preserves the already unique phase. The initial full comparison still returns immediately when it succeeds.

## UBSan controls

The direct probes covered all 263 phase offsets, wraparound in each window, one missing row in each window, an empty intersection, and two matching phases. The stream checks passed 288 file decisions across four read caps, with 1,980 window nomination attempts, 1,584 complete alternative comparisons, and 1,116 retained-prefix replays. Ambiguous evidence triggered zero alternative comparisons. The changed-valid and invalid controls reached the full comparison, which sent both to arithmetic.

All 36 pipe decisions matched, including partial framing. The stride-128 choice matched for 396 pairs of byte-identical prefixes with opposite stride-257 continuations. Both retained slots replayed in 144 historical decisions. The proof probes enforce 24,720 staging bytes, at most one refresh proof attempt per refill, and unchanged rejection snapshots.

All 27,738 historical decisions and 14 path counters matched frozen PR #260. Complete UBSan sweeps passed at 61, 62, and 63 bits. All 36 repository tests passed.

## Matched study

Freeze 12 native passes for 333,180 pairs and three separate caller-inclusive passes for 83,295 pairs. Each pair uses one pinned CPU and one warm file. Native pairs share prepared table identity and time the complete file open, verification, and close. Both modes alternate four-decision blocks, rotate cap order, and use the fixture permutation seed `261000 + 31 * ord(label) + cap`. Each historical observation is a median of 15 groups of 24 decisions and each target observation uses 45 groups of 48 decisions. Cell medians pool the three seeds by fixture, field, and cap. Ratios use the lower rounding bound of the baseline time and the upper rounding bound of the candidate time.

The native gates are 1.25× for each of nine target medians and 0.95× for each of 9,246 historical medians. A separate 27-pair target pilot gave a minimum cell median of 1.716743×. The fixed pools exclude pilot observations.


## Reproduce verification and timing

The measured native source is `339823a99bb5be0442fad2fee04e7bf94724fb3c`. Use the frozen PR #260 worktree above. Measurements use GCC 14.2.0 and Python 3.12.14 on an x86-64 Intel Xeon Platinum 8573C host. Three pinned timing workers run during UBSan verification. A fourth joins after the field sweeps.

The independent audit seeds Python `Random` with the declared seed, shuffles the width-major pairs of field width and fixture seed, then shuffles the worklist for each pair using the same generator. For printed times `B` and `C` in nanoseconds, it recomputes the bound as the exact rational number `(2 * B - 1) / (2 * C + 1)`.

```bash
source_dir=research/prime-field-ecdlp-followups
baseline_dir=/tmp/compact-pr260/$source_dir
PYTHONPATH=. python3 "$source_dir/compact-retained-four-window-probes.py" "$baseline_dir" --with-history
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
        "$baseline_dir" "four-window-$mode" "$label" --retained-four-window --long-targets \
        --balanced-blocks "${options[@]}" --cap "${caps[0]}" --cap "${caps[1]}" --cap "${caps[2]}"
done
for cap in 0 12378 18558; do
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" four-window-native/cap"$cap"-{a..l}.log --retained-four-window
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" four-window-caller/cap"$cap"-{X..Z}.log --retained-four-window
done
```

## Native results

All 333,180 matched pairs followed the declared fixture permutations. The repository summarizer and an independent rational-arithmetic audit agreed. All nine target medians met 1.25×, and all 9,246 historical medians met 0.95×.

| Read cap | Target cells | Minimum target ratio | Historical cells | Minimum historical ratio | Minimum among PR #260 targets |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 3 | 1.904511× | 3,228 | 0.966857× | 0.988390× |
| 12,378 bytes | 3 | 1.887208× | 3,009 | 0.971344× | 0.991711× |
| 18,558 bytes | 3 | 1.899317× | 3,009 | 0.968201× | 0.991693× |

## Caller-inclusive results

The separate caller pool audited all 83,295 matched pairs. It includes Python file handling, the wrapper call, table identity preparation, and native verification. All nine target medians met 1.25×. Of the 9,246 historical medians, 26 fell below 0.95×. All nine PR #260 targets met 0.95×. This pool contributed nine paired ratios per cell.

| Read cap | Minimum target ratio | Targets below 1.25× | Minimum historical ratio | Historical below 0.95× |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 1.571137× | 0 | 0.957075× | 0 |
| 12,378 bytes | 1.545909× | 0 | 0.926557× | 25 |
| 18,558 bytes | 1.551873× | 0 | 0.947793× | 1 |

The lowest historical caller median was 0.926557× for the 62-bit `shortdeciding321257-all-leading-periods-start` fixture at 12,378 bytes. Its native median was 0.998445×.

The native pool SHA-256 is `f18a10c0d704b78d9a7e8a52c6fd5ec84545de0a0e0e03bcecda8993b35e47a4`. The caller pool SHA-256 is `7da51433743bb5489f39eaa627458c5bac311c8af3a9d957eca87a4ce0686527`. Each digest covers the sorted log names, a NUL byte after each name, and the corresponding file bytes.

The timings cover synthetic certificates and warm files on one host. Wall-clock timings vary by run.

The GitHub Actions budget prevented the hosted screenshot check from starting. [Hosted check annotation](https://github.com/isogeny-labs/isogeny-labs/actions/runs/50254951725/job/154999103123)

## Following checkpoint

Five disjoint four-row witnesses can leave every four-window subset ambiguous. Use body offsets 6–9, 20–23, 45–48, 70–73, and 96–99. Each witness matches phase 9 and four of the rivals {0, 30, 110, 114, 144}. The omitted rivals in order are 30, 110, 114, 144, and 0. Any four windows retain phase 9 and the rival omitted by the unused window. All five isolate phase 9. Adding phase 0 to the final witness gives the intersection {0, 9}.

Verify the construction with `PYTHONPATH=. python3 "$source_dir/compact-retained-five-window-checkpoint.py"`. The independent affine oracle and 263-phase enumeration cover 99 compact geometries and 144 decisions per cohort for exact, changed-valid, ambiguous, and invalid bodies. Full equality holds only at phase 9 in the exact and ambiguous cohorts, and at no phase in the two row-112 controls.

The next objective is to test all five windows in one retained scan and require the same complete 257-row comparison after a unique nomination. Repeat the wrapped-window and historical counter checks. Use nine native targets, 9,255 historical medians, the same native thresholds, and a separate caller-inclusive pool.
