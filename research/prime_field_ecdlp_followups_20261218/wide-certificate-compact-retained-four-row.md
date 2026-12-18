# Resolving a three-row phase tie in warm length-257 replay

## Checkpoint

Use the ambiguous-window stride-263 seeds from PR #256. Seed rows 0–3 and 6–8 have been copied nine offsets forward, so phases 0 and 9 agree on the leading four rows and later three-row window. Body row 9 distinguishes them. For the ambiguity control, copy seed row 9 to offset 18 as well. The resulting four-row window ties at phases 0 and 9 while the complete body still agrees only at phase 9.

The changed-valid cohort substitutes an affine-valid row at body index 112. The invalid cohort changes the result at the same index while preserving both inputs. The four witness rows stay intact in both cohorts. The held 264-row records keep their complete stride-263 witnesses.

| Cohort | Phases matching rows 6–9 | Phases matching all 257 rows | Affine decision for compact records |
| --- | --- | --- | --- |
| Exact | {9} | {9} | Accept |
| Changed-valid | {9} | Empty | Accept |
| Ambiguous window | {0, 9} | {9} | Accept |
| Invalid arithmetic | {9} | Empty | Reject |

The independent affine oracle and exhaustive comparison of all 263 phases checked 144 decisions and 99 compact geometries per cohort across three fields and seeds 133–135. Every earlier timing grid is preserved. This study adds nine native target cells to 9,219 historical cells.

## Reproduce the frozen baseline

Use an available CPU for `taskset`.

```bash
git worktree add --detach /tmp/compact-pr256 7c2dd68877b2b2f2b22ac5c68f8821bea8de3a2c
source_dir=research/prime-field-ecdlp-followups
PYTHONPATH=. taskset -c 0 python3 "$source_dir/compact-retained-four-row-checkpoint.py" \
    --baseline "/tmp/compact-pr256/$source_dir"
```

Each native baseline observation is the median of 45 groups of 48 warm-file open, verification, and close decisions with prepared table identity. The matched experiment will share the prepared identity and file between the baseline and candidate.

Frozen PR #256 passed 144 UBSan file decisions across four read caps. It recorded zero retained-prefix replays for these four cohorts.

| Read cap | Stream medians | Minimum (µs) | Median (µs) | Maximum (µs) |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 9 | 18.761 | 19.315 | 19.902 |
| 12,378 bytes | 9 | 18.262 | 19.184 | 20.879 |
| 18,558 bytes | 9 | 17.857 | 19.470 | 19.883 |

## Exact replay condition

After the initial full-prefix comparison fails, the verifier checks body rows 6–9 with the existing wrapped four-row comparison. A match at the failed phase rules out a unique different phase. Otherwise it scans the retained seed once, using the first row's word as a filter and comparing all four rows at each surviving offset. A second match cancels the nomination. A unique match can trigger one full alternative comparison against that retained seed.

At phase 9 the full comparison covers 254 rows before wraparound and three rows after it. Replay requires every present row to equal a verified row under the same prepared table identity. The fallback handles an absent or ambiguous witness, complete mismatches, invalid arithmetic, and incomplete framing. The retained-prefix path reads the stored period and metadata without modifying them.

The target-only pilot had a minimum native median of 1.897520× across nine cells. The matched timing pools exclude the pilot.

## UBSan controls

The focused checks covered 288 file decisions, 1,980 window attempts, 1,584 alternative full comparisons, and 1,116 replays. Ambiguous witnesses produced zero alternative full comparisons. Changed-valid and invalid bodies failed the full comparison and used arithmetic. Direct checks covered all 263 offsets, including all three wrapped four-row windows, a missing final witness row, and multiple matches whose phases differ from the failed phase.

All 36 pipe decisions matched expectations, including partial headers and bodies. The stride-128 boundary choice matched across 396 pairs of identical length-257 prefixes with opposite stride-257 continuations. Both retained slots replayed in 144 historical target decisions. The proof probes enforce 24,720 staging bytes, at most one refresh proof attempt per refill, and unchanged rejection snapshots.

The matched GCC build reduced `.text` from 400,129 to 400,049 bytes and grew `.period_tie_text` from 4,619 to 4,637 bytes. The full historical timing grid measures the candidate with this layout.

All 27,657 historical decisions and 14 path counters matched frozen PR #256. Complete UBSan sweeps passed at 61, 62, and 63 bits. All 36 repository tests passed.

## Reproduce verification and timing

The study freezes PR #256 at `7c2dd68877b2b2f2b22ac5c68f8821bea8de3a2c`. The candidate native source is `8fce43fb1b12badf440b37babf4032692ef650d3`. The matched measurements use GCC 14.2.0 and Python 3.12.14 on an x86-64 Intel Xeon Platinum 8573C host. Three pinned timing workers run during UBSan verification, and a fourth joins when field sweeps finish.

The protocol fixes 18 native passes for 498,312 pairs and three separate caller-inclusive passes for 83,052 pairs. Each pair uses one CPU and one warm file. Native pairs share prepared table identity. The historical pairs summarize 15 groups of 24 decisions. Target pairs summarize 45 groups of 48 decisions. Both modes use alternating four-decision blocks, fixed labeled fixture permutations, and rotating cap order. Cell medians pool the three seeds by fixture, field, and cap. Paired ratios use the lower rounding bound of the baseline time and the upper rounding bound of the candidate time.

The independent audit seeded a Python `Random` with `258000 + 31 * ord(label) + cap`, shuffled the width-major `(bits, seed)` pairs, then shuffled the worklist for each pair using the same generator. It recomputed each ratio as the rational number `(2 * B - 1) / (2 * C + 1)`, where `B` and `C` are the printed times in nanoseconds.

After an executor restart, 25 complete cap logs passed a fresh permutation check and stayed in the pools. The other 38 cap runs restarted in full with their original caps and fixture order. Three partial logs were excluded. The unfinished 63-bit UBSan sweep restarted from its frozen source.

```bash
source_dir=research/prime-field-ecdlp-followups
baseline_dir=/tmp/compact-pr256/$source_dir
PYTHONPATH=. python3 "$source_dir/compact-retained-four-row-probes.py" "$baseline_dir" --with-history
PYTHONPATH=. python3 "$source_dir/wide-certificate-streaming.py" --sanitize --checks-only --read-ahead
python3 -m unittest discover -s tests -q
for label in {a..r} {X..Z}; do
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
        "$baseline_dir" "four-row-$mode" "$label" --retained-four-row --long-targets \
        --balanced-blocks "${options[@]}" --cap "${caps[0]}" --cap "${caps[1]}" --cap "${caps[2]}"
done
for cap in 0 12378 18558; do
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" four-row-native/cap"$cap"-{a..r}.log --retained-four-row
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" four-row-caller/cap"$cap"-{X..Z}.log --retained-four-row
done
```

## Native results

All 498,312 matched pairs followed the declared fixture permutations. The repository summarizer and an independent rational-arithmetic audit agreed. All nine target medians met 1.25×, and all 9,219 historical medians met 0.95×.

| Read cap | Target cells | Minimum target ratio | Historical cells | Minimum historical ratio | Minimum among PR #256 targets |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 3 | 2.057309× | 3,219 | 0.975546× | 1.002151× |
| 12,378 bytes | 3 | 2.051589× | 3,000 | 0.969569× | 0.995202× |
| 18,558 bytes | 3 | 2.058972× | 3,000 | 0.971113× | 0.995760× |

## Caller-inclusive results

The separate caller pool audited all 83,052 matched pairs. It includes Python file handling, the wrapper call, table identity preparation, and native verification. All nine target medians cleared 1.25×. Ten of 9,219 historical medians fell below 0.95×. All PR #256 targets cleared the historical threshold. This pool contributed nine paired ratios per cell.

| Read cap | Minimum target ratio | Targets below 1.25× | Minimum historical ratio | Historical below 0.95× |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 1.633618× | 0 | 0.946376× | 2 |
| 12,378 bytes | 1.642737× | 0 | 0.941124× | 6 |
| 18,558 bytes | 1.658016× | 0 | 0.930518× | 2 |

The native pool SHA-256 is `5d19a9cb730441e78c25393fd769fbccd329916f7ea85c11c1f6e521ae8c5c72`. The caller pool SHA-256 is `9993f8f7e1c158b0411c285787b1411db4cd6cab55f5f9dbc83473118090ad3b`. Each digest covers the sorted log names, a NUL byte after each name, and the corresponding file bytes.

The timings cover synthetic certificates and warm files on one host. Wall-clock timings vary by run.
The GitHub Actions budget prevented the hosted screenshot check from starting. [Hosted check annotation](https://github.com/isogeny-labs/isogeny-labs/actions/runs/50220896954/job/154887908664)

## Following checkpoint

The four-row witness can still tie. Two disjoint four-row windows can have ambiguous phase sets whose intersection is unique. Start from the four-row ambiguity cohort and copy seed rows 29–32 to offsets 51–54. Body rows 6–9 match phases 0 and 9, while rows 20–23 match phases 9 and 31. Their intersection is phase 9. In a second control, also copy rows 29–32 to offsets 20–23. The second phase set becomes {0, 9, 31}, and both phases 0 and 9 survive the intersection.

Each geometry has 99 exact prefixes accepted by the affine oracle, with a full match only at phase 9. Another 99 changed-valid prefixes in each geometry keep the same pair of witness sets and have no full match. The checkpoint script exhaustively checks all 263 phases and preserves the full cold witnesses. This gives a test for one scan that intersects both window conditions before a complete 257-row comparison.
