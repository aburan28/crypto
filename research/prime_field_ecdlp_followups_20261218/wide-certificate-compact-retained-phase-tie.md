# Resolving repeated pairs in warm length-257 replay

## Checkpoint

Copying seed rows 0–3 to offsets 9–12 makes the body's two leading pairs agree at phases 0 and 9. The held record keeps its 264th row equal to the first seed row, and its offset-257 row differs from row 0. The exact target uses the 257-row prefix at phase 9. The existing pair search can propose phase 0, which fails the full comparison and leaves the body for arithmetic verification.

For the multiple-match control, the constraints equate seed offsets `i` and `(i + 9) mod 263` for `0 ≤ i < 257`. Addition by nine forms a single cycle on 263 offsets because nine and 263 are coprime. Removing the six omitted edges leaves six connected components. Assigning each component a distinct affine-valid row enforces the two candidate matches. Exhaustive comparisons certify the exact phase sets below.

| Cohort | Complete matching phases | Affine result for compact records |
| --- | --- | --- |
| Target | {9} | Accept |
| Changed-valid row 112 | Empty | Accept |
| Multiple matches | {0, 9} | Accept |
| Invalid result at row 112 | Empty | Reject |

The independent checks covered 144 affine decisions and 99 compact geometries per cohort across nine streams, three synthetic fields, and seeds 133–135. The timing grid adds nine native targets and preserves 9,201 historical cells.

## Reproduce the frozen baseline

From the repository root, select an available CPU for `taskset`.

```bash
git worktree add --detach /tmp/compact-pr254 4f8a0360f69af0d9efaf17e814cd44483a284508
PYTHONPATH=. taskset -c 0 python3 research/prime-field-ecdlp-followups/compact-retained-phase-tie-checkpoint.py \
    --baseline /tmp/compact-pr254/research/prime-field-ecdlp-followups
```

Each native observation is the median of 45 groups of 48 warm-file open, verification, and close decisions with prepared table identity. Candidate comparisons will share that identity and the warm file in one process.

| Read cap | Stream medians | Minimum (µs) | Median (µs) | Maximum (µs) |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 9 | 17.515 | 18.664 | 19.163 |
| 12,378 bytes | 9 | 18.107 | 19.434 | 20.753 |
| 18,558 bytes | 9 | 18.304 | 19.076 | 19.476 |

## Acceptance criteria

After the first full-prefix comparison fails, use at most one later disjoint pair to nominate an alternative. Require equality over all 257 rows before accepting and retain the original proof on a mismatch. Preserve retained metadata, earlier warm choices, cold admission, and framing. Under UBSan check both retained slots, 24,720 staging bytes, at most one refresh proof attempt per refill, and unchanged rejection snapshots.

Require all nine native target medians at or above 1.25× and all 9,201 historical medians at or above 0.95×. Report caller-inclusive timings separately.

## Exact replay condition

The initial pair search and its full-span comparison run first. When that comparison fails after a phase was nominated, the existing separating-pair search examines body rows 6 and 7. If those rows still match at the failed phase, match no phase, or match multiple phases, the prefix path declines the retry. A unique different phase gives a second full comparison across the same 257 rows. No candidate changes the retained bytes, phase metadata, or refresh budget. A failed comparison returns control to the existing verification path.

The separate target-only pilot had a minimum median of 1.832201× across nine cells. The full-grid pools exclude these observations.

The focused UBSan run checked 288 file decisions, 1,584 later-pair searches, and 1,116 successful alternative replays. It verified changed-valid, malformed-arithmetic, missing-seed, and truncated-body cases, plus 36 exact and partial pipe decisions. A separate check of the multiple-phase control found 11 first-phase replays and zero later-pair searches in each of 36 stream and read-cap combinations. The no-overlap boundary kept the stride-128 nomination over 396 identical-prefix pairs. Another 144 historical target decisions exercised both retained slots. The proof probes enforced 24,720 staging bytes, at most one refresh proof attempt per refill, and unchanged rejection snapshots. All 27,603 historical decisions and seven path counters matched frozen PR #254. Complete UBSan sweeps passed at 61, 62, and 63 bits, and all 36 repository tests passed.

The matched GCC build grew `.text` from 399,953 to 400,049 bytes and reduced `.period_tie_text` from 4,478 to 4,475 bytes. The historical timing grid includes the effects of this layout change.

## Reproduce verification and timing

The study freezes PR #254 at `4f8a0360f69af0d9efaf17e814cd44483a284508`. The candidate native source is `e5b1c1793a5b3dc7289fa28fe51ff9bae7463cf9`. The matched measurements use GCC 14.2.0 and Python 3.12.14 on an x86-64 Intel Xeon Platinum 8573C host. Three pinned timing workers run during UBSan verification, and a fourth joins when field sweeps finish.

The protocol fixes 24 native passes for 663,120 pairs and three separate caller-inclusive passes for 82,890 pairs. Each pair uses one CPU and one warm file. Native pairs share prepared table identity. The historical pairs summarize 15 groups of 24 decisions. Target pairs summarize 45 groups of 48 decisions. Both modes use alternating four-decision blocks, fixed labeled fixture permutations, and rotating cap order. Cell medians pool the three seeds by fixture, field, and cap. Paired ratios use the lower rounding bound of the baseline time and the upper rounding bound of the candidate time.

The independent audit seeded a Python `Random` with `255000 + 31 * ord(label) + cap`, shuffled the width-major `(bits, seed)` pairs, then shuffled the worklist for each pair using the same generator. It recomputed each ratio as the rational number `(2 * B - 1) / (2 * C + 1)`, where `B` and `C` are the printed times in nanoseconds.

After an executor restart, the 72 complete cap logs passed a fresh permutation check and stayed in the pool. Nine unfinished cap runs restarted in full with their original caps and fixture order. Four partial logs were excluded.

```bash
source_dir=research/prime-field-ecdlp-followups
baseline_dir=/tmp/compact-pr254/$source_dir
PYTHONPATH=. python3 "$source_dir/compact-retained-phase-tie-probes.py" "$baseline_dir" --with-history
PYTHONPATH=. python3 "$source_dir/wide-certificate-streaming.py" --sanitize --checks-only --read-ahead
python3 -m unittest discover -s tests -q
for label in {a..x} {X..Z}; do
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
        "$baseline_dir" "phase-tie-$mode" "$label" --retained-phase-tie --long-targets \
        --balanced-blocks "${options[@]}" --cap "${caps[0]}" --cap "${caps[1]}" --cap "${caps[2]}"
done
for cap in 0 12378 18558; do
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" phase-tie-native/cap"$cap"-{a..x}.log --retained-phase-tie
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" phase-tie-caller/cap"$cap"-{X..Z}.log --retained-phase-tie
done
```

## Native results

All 663,120 matched pairs followed the declared fixture permutations. The repository summarizer and an independent rational-arithmetic audit agreed. All nine target medians met 1.25×, and all 9,201 historical medians met 0.95×.

| Read cap | Target cells | Minimum target ratio | Historical cells | Minimum historical ratio | Minimum among PR #254 targets |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 3 | 2.050865× | 3,213 | 0.973369× | 0.991154× |
| 12,378 bytes | 3 | 2.014631× | 2,994 | 0.974197× | 0.990000× |
| 18,558 bytes | 3 | 2.044269× | 2,994 | 0.965895× | 0.993085× |

## Caller-inclusive results

The separate caller pool audited all 82,890 matched pairs. It includes Python file handling, the wrapper call, table identity preparation, and native verification. All nine target medians cleared 1.25×. Twelve of 9,201 historical medians fell below 0.95×. All PR #254 targets cleared the historical threshold. This pool contributed nine paired ratios per cell.

| Read cap | Minimum target ratio | Targets below 1.25× | Minimum historical ratio | Historical below 0.95× |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 1.623476× | 0 | 0.942454× | 2 |
| 12,378 bytes | 1.633804× | 0 | 0.947002× | 2 |
| 18,558 bytes | 1.628635× | 0 | 0.924832× | 8 |

The native pool SHA-256 is `83299f32c32e65ba0e97d519b8436d42017555d51b89217fa480e8ed31539870`. The caller pool SHA-256 is `346bbbe3838d34cb8786e3652ce1ea040513416423587d69fd5e127dd8f540b9`. Each digest covers the sorted log names, a NUL byte after each name, and the corresponding file bytes.

The timings cover synthetic certificates and warm files on one host. Wall-clock timings vary by run.
The GitHub Actions budget prevented the hosted screenshot check from starting. [Hosted check annotation](https://github.com/isogeny-labs/isogeny-labs/actions/runs/50166216902/job/154702015729)

## Following checkpoint

The later pair can also agree at both phases. Copying seed rows 6–7 to offsets 15–16 preserves the phases 0 and 9 tie at the initial and later pairs. Body row 8 still distinguishes those phases. On these fixtures the three-row window at offsets 6–8 has one match, at phase 9. This gives a bounded next rule to test using one later three-row window and a full exact comparison.

The affine oracle and exhaustive phase enumeration agreed on 99 exact prefixes and 99 changed-valid controls across nine streams. The control changes row 112 and preserves the unique three-row match. It has no full matching phase. Both cohorts retain the complete 264-row cold witnesses.
