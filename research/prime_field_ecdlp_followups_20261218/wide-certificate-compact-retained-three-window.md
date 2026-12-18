# Intersecting three phase windows in warm length-257 replay

## Checkpoint

Begin with the four-row ambiguity cohort from PR #258. The compact body starts at phase 9 of a verified stride-263 seed. Construct three disjoint four-row windows so that every pair has more than one phase in common, and the intersection of all three contains only phase 9.

| Body offsets | Matching phases | Seed copies for the exact cohort |
| --- | --- | --- |
| 6–9 | {0, 9, 31} | Copy rows 15–18 to 37–40. The source cohort already matches phase 0. |
| 20–23 | {0, 9, 67} | Copy rows 29–32 to 20–23 and 87–90. |
| 45–48 | {9, 31, 67} | Copy rows 54–57 to 76–79 and 112–115. |

The pairwise intersections are {0, 9}, {9, 31}, and {9, 67}. Copying rows 54–57 to offsets 45–48 adds phase 0 to the third witness. This creates the ambiguous triple intersection {0, 9}. The complete body in that control still matches only phase 9.

| Cohort | Triple intersection | Full matching phases | Affine decision for compact records |
| --- | --- | --- | --- |
| Exact | {9} | {9} | Accept |
| Changed-valid row 112 | {9} | Empty | Accept |
| Triple ambiguity | {0, 9} | {9} | Accept |
| Invalid result at row 112 | {9} | Empty | Reject |

The two row-112 mutations preserve all witness windows. The independent affine oracle and exhaustive comparison of all 263 phases check 144 decisions and 99 compact geometries in each cohort across three fields and seeds 133–135. Every earlier grid is preserved. The study adds nine target cells to 9,237 historical cells.

## Reproduce the frozen baseline

Use an available CPU for `taskset`.

```bash
git worktree add --detach /tmp/compact-pr259 00d44ece48864cfc49797bcc4d88313bc8f4c917
source_dir=research/prime-field-ecdlp-followups
PYTHONPATH=. taskset -c 0 python3 "$source_dir/compact-retained-three-window-checkpoint.py" \
    --baseline "/tmp/compact-pr259/$source_dir"
```

Each native observation is the median of 45 groups of 48 warm-file open, verification, and close decisions with prepared table identity. The matched study will share the prepared identity and file between baseline and candidate.

Frozen PR #259 passed 144 UBSan file decisions across four read caps and recorded zero retained-prefix replays for these cohorts.

| Read cap | Stream medians | Minimum (µs) | Median (µs) | Maximum (µs) |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 9 | 17.560 | 17.955 | 18.831 |
| 12,378 bytes | 9 | 17.933 | 18.803 | 19.102 |
| 18,558 bytes | 9 | 17.536 | 17.833 | 19.186 |

## Exact replay condition

After the initial full comparison fails, the verifier tests the three windows at that phase. It declines a retry when all three still agree there. Otherwise it scans the retained seed once by advancing a row pointer. It converts the pointer to a phase only after the first window's first-row word matches. Each surviving offset must match all three four-row windows at their corresponding offsets modulo 263. A second joint match cancels the nomination. A unique joint match can trigger one full alternative comparison against that retained seed.

Any exact replay must match all three witnesses, so adding the third cannot remove a phase that was previously replayed successfully. At phase 9 the full comparison covers 254 rows before wraparound and three after it. The retained-prefix path reads the verified seed and metadata without modifying them. Missing or ambiguous evidence and full mismatches use the existing fallback. Existing arithmetic and framing checks cover invalid rows and partial input.

## Candidate selection

The initial implementation at `a04613e9a9695d0e414f6f860c1d76e7b2d936c4` passed the exact controls. The first three complete matched native passes covered 83,214 pairs. Their minimum target median was 1.833866×, while 38 historical medians fell below 0.95× and the minimum was 0.896839×. A separate diagnostic replicated the loss in earlier retained-prefix paths. The initial study ended after those three complete passes.

The revised code advances a pointer through the retained rows. It computes an index only after the filter matches. The paired diagnostics used all three fields, three seeds, and three timing read caps, with 45 groups of 48 decisions and four-decision alternation. The table gives the minimum cell median for each fixture against the same frozen reference.

| Compact fixture | Initial candidate | Revised candidate |
| --- | ---: | ---: |
| PR #255 phase tie | 0.876566× | 0.956897× |
| PR #256 later-window tie | 0.874580× | 0.957571× |
| PR #258 four-row tie | 0.872152× | 0.951790× |
| PR #259 joint-window tie | 0.888621× | 0.964658× |
| Three-window target | 1.586736× | 1.760961× |

The revised code has its own fixed 12-pass native and three-pass caller-inclusive pools. The previous candidate observations and the diagnostic runs are separate from those pools.

In the matched GCC arithmetic libraries, the revised code grew `.text` from 400,129 to 400,193 bytes and `.period_tie_text` from 4,645 to 4,647 bytes. The matched timing grid includes this build layout.

## UBSan controls

The focused checks covered 288 file decisions, 1,980 window attempts, 1,584 alternative full comparisons, and 1,116 replays. An ambiguous triple witness triggered no alternative comparison. Changed-valid and invalid bodies failed the full comparison and went to arithmetic. Direct probes checked all 263 phase offsets, all wrapped positions of the three witnesses, a missing row in each witness, an empty joint set, and multiple joint matches.

All 36 pipe decisions matched expectations, including partial headers and bodies. The stride-128 choice matched at the in-record boundary for 396 pairs of byte-identical prefixes with opposite stride-257 continuations. Both retained slots replayed in 144 historical target decisions. The proof probes enforce 24,720 staging bytes, at most one refresh proof attempt per refill, and unchanged rejection snapshots.

All 27,711 historical decisions and 14 path counters matched frozen PR #259. Complete UBSan sweeps passed at 61, 62, and 63 bits. All 36 repository tests passed.

## Reproduce verification and timing

The study freezes PR #259 at `00d44ece48864cfc49797bcc4d88313bc8f4c917`. The candidate native source is `2087ed071c062a0352f9bcdaa28f67e21216aa50`. The matched measurements use GCC 14.2.0 and Python 3.12.14 on an x86-64 Intel Xeon Platinum 8573C host. Three pinned timing workers run during UBSan verification, and a fourth joins when field sweeps finish.

The protocol fixes 12 native passes for 332,856 pairs and three separate caller-inclusive passes for 83,214 pairs. Each pair uses one CPU and one warm file. Native pairs share prepared table identity. The historical pairs summarize 15 groups of 24 decisions. Target pairs summarize 45 groups of 48 decisions. Both modes use alternating four-decision blocks, fixed labeled fixture permutations, and rotating cap order. Cell medians pool the three seeds by fixture, field, and cap. Paired ratios use the lower rounding bound of the baseline time and the upper rounding bound of the candidate time.

The independent audit seeded a Python `Random` with `260000 + 31 * ord(label) + cap`, shuffled the width-major `(bits, seed)` pairs, then shuffled the worklist for each pair using the same generator. It recomputed each ratio as the rational number `(2 * B - 1) / (2 * C + 1)`, where `B` and `C` are the printed times in nanoseconds.

Two executor restarts interrupted the revised study. At the last restart, 17 complete cap logs passed a fresh check and stayed in the pools. The other 28 cap runs restarted in full. Six partial cap logs were excluded across both restarts.

```bash
source_dir=research/prime-field-ecdlp-followups
baseline_dir=/tmp/compact-pr259/$source_dir
PYTHONPATH=. python3 "$source_dir/compact-retained-three-window-probes.py" "$baseline_dir" --with-history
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
        "$baseline_dir" "three-window-$mode" "$label" --retained-three-window --long-targets \
        --balanced-blocks "${options[@]}" --cap "${caps[0]}" --cap "${caps[1]}" --cap "${caps[2]}"
done
for cap in 0 12378 18558; do
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" three-window-native/cap"$cap"-{a..l}.log --retained-three-window
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" three-window-caller/cap"$cap"-{X..Z}.log --retained-three-window
done
```

## Native results

All 332,856 matched pairs followed the declared fixture permutations. The repository summarizer and an independent rational-arithmetic audit agreed. All nine target medians met 1.25×, and all 9,237 historical medians met 0.95×.

| Read cap | Target cells | Minimum target ratio | Historical cells | Minimum historical ratio | Minimum among PR #259 targets |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 3 | 1.946597× | 3,225 | 0.960440× | 0.969078× |
| 12,378 bytes | 3 | 1.926067× | 3,006 | 0.961113× | 0.975637× |
| 18,558 bytes | 3 | 1.951120× | 3,006 | 0.972932× | 0.983212× |

## Caller-inclusive results

The separate caller pool audited all 83,214 matched pairs. It includes Python file handling, the wrapper call, table identity preparation, and native verification. All nine target medians cleared 1.25×, and all 9,237 historical medians cleared 0.95×. This pool contributed nine paired ratios per cell.

| Read cap | Minimum target ratio | Targets below 1.25× | Minimum historical ratio | Historical below 0.95× |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 1.581617× | 0 | 0.955636× | 0 |
| 12,378 bytes | 1.583286× | 0 | 0.953806× | 0 |
| 18,558 bytes | 1.583925× | 0 | 0.957195× | 0 |

The native pool SHA-256 is `7be995f191cbcffe9a1f4d3996271aca75abc6fecd90d065ff586ae48fe15857`. The caller pool SHA-256 is `240aa71b6b65c236dee54e6f615ad78deb300e9c96649bbd1cb0de00ee46fac9`. Each digest covers the sorted log names, a NUL byte after each name, and the corresponding file bytes.

The timings cover synthetic certificates and warm files on one host. Wall-clock timings vary by run.
The GitHub Actions budget prevented the hosted screenshot check from starting. [Hosted check annotation](https://github.com/isogeny-labs/isogeny-labs/actions/runs/50250548431/job/154984597073)

## Following checkpoint

Four windows can retain ambiguity in every three-window subset. Begin with the four-row ambiguity cohort. At body offsets 6–9, 20–23, 45–48, and 70–73, give each window phase 9 and three of the rival phases {0, 90, 121, 180}. Omit phases 90, 121, 180, and 0 from the four windows, respectively. Every triple intersection retains phase 9 and the rival omitted by the unused window. All four intersect only at phase 9. Adding phase 0 to the fourth witness makes the full intersection {0, 9}.

The checkpoint audits 99 exact and 99 changed-valid compact bodies in each geometry. Exhaustive comparison over all 263 rotations finds a single full match at phase 9 for the exact bodies and no full match for the changed-valid controls. Both cohorts pass the independent affine oracle. This supplies a follow-up test of four witnesses in one retained scan and a complete 257-row comparison after a unique nomination.
