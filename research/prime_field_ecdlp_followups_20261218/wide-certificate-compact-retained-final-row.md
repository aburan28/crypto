# Resolving phase ties at the final present row

## Checkpoint

The compact body begins at phase 9 of a verified stride-263 seed. The six four-row witnesses and the row at offset 243 match both phases 0 and 9. Body row 256 corresponds to seed row 256 at phase 0 and wraps to seed row 2 at phase 9. The new fixture preserves the earlier witness placements and uses the last present row to distinguish these phases.

| Cohort | Previous witness intersection | Intersection after row 256 | Full matching phases | Affine decision |
| --- | --- | --- | --- | --- |
| Exact | {0, 9} | {9} | {9} | Accept |
| Changed-valid row 120 | {0, 9} | {9} | Empty | Accept |
| Ambiguous final row | {0, 9} | {0, 9} | {9} | Accept |
| Invalid result at row 120 | {0, 9} | {9} | Empty | Reject |

The ambiguity control copies seed row 2 into row 256. Row 256 is outside all earlier witness destinations. The row-120 controls retain the final-row evidence and fail the complete equality check. Each compact body also supplies a framed length-256 control, with the same earlier phase evidence and no row at offset 256.

An independent affine oracle and exhaustive comparison against all 263 phases check 99 compact geometries, 144 affine decisions, and 99 framed length-256 controls per cohort across three fields and seeds 133–135. Frozen PR #264 preserved all 144 UBSan file decisions across four read caps and recorded zero retained-prefix replays. All earlier timing grids are unchanged. The new grid adds nine targets to 9,282 historical cells.

## Reproduce the frozen baseline

Use an available CPU for `taskset`.

```bash
git worktree add --detach /tmp/compact-pr264 9d76efab1f490d7419b7434e55671b718aec7e51
source_dir=research/prime-field-ecdlp-followups
PYTHONPATH=. taskset -c 0 python3 "$source_dir/compact-retained-final-row-checkpoint.py" \
    --baseline "/tmp/compact-pr264/$source_dir"
```

Each native baseline observation is the median of 45 groups of 48 complete warm-file open, verification, and close decisions with prepared table identity. The matched study will share the prepared identity and file between baseline and candidate.

| Read cap | Stream medians | Minimum (µs) | Median (µs) | Maximum (µs) |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 9 | 22.936 | 24.697 | 26.563 |
| 12,378 bytes | 9 | 22.535 | 24.325 | 26.742 |
| 18,558 bytes | 9 | 22.912 | 23.620 | 25.873 |

## Exact replay condition

After the initial full mismatch, the existing retained scan checks the six complete four-row witnesses and exact row equality at offsets 243 and 256. The final witness uses seed index `(phase + 256) % 263` and is reached only on the retained length-257 path. The inlined predicate checks that row first so a mismatch can skip the longer witnesses. If the failed phase matches every witness, no different phase can be the sole match. Otherwise, one scan can nominate a unique different phase. The verifier compares all 257 present rows before replay. Absent or ambiguous evidence, or a mismatch in either full span, follows the existing fallback path.

A phase that was unique with the earlier witnesses and passed the full comparison also matches the final row. The additional intersection preserves that replay. An initial full match still returns immediately.

## UBSan controls

The direct probes cover all 263 phases, wraparound in the six windows and both single rows, missing evidence in each witness, and both empty and ambiguous intersections. Across the four read caps, both binaries matched all 1,584 warmed length-256 file decisions and the 14 path counters. None entered final-row nomination.

The focused length-257 streams passed 288 file decisions, with 1,980 nomination attempts, 1,548 complete alternative comparisons, and 1,116 retained-prefix replays. Ambiguous evidence triggered zero alternative comparisons. Both row-120 controls reached the full comparison before arithmetic. The corrupted last-row control now rules out the phase at the witness stage. The initial probe expected the old full-comparison count in this case. The corrected expectation removes 36 comparisons across the three fields, three seeds, and four read caps. All accept and reject outcomes matched the oracle.

All 36 pipe decisions matched, including partial headers and bodies. The stride-128 nomination matched for 396 pairs with byte-identical prefixes and opposite stride-257 continuations. Both retained slots replayed in 144 historical decisions. The refresh proof probes enforce 24,720 staging bytes, at most one refresh proof attempt per refill, and unchanged rejection snapshots.

All 27,846 historical decisions and 14 path counters matched frozen PR #264. Complete UBSan sweeps passed at 61, 62, and 63 bits. All 36 repository tests passed.

## Matched study

The fixed plan has 12 native passes for 334,476 pairs and three separate caller-inclusive passes for 83,619 pairs. A native pair shares one pinned CPU, one warm file, and prepared table identity. It measures the full open, verification, and close. The caller pool includes Python file handling and table identity preparation. Both modes alternate four-decision blocks, rotate cap order, and use the fixture permutation seed `265000 + 31 * ord(label) + cap`.

Historical observations use 15 groups of 24 decisions and target observations use 45 groups of 48. Cell medians pool the three fixture seeds by field and read cap. The independent audit checks fixture permutations and computes the lower bound on each ratio as `(2 * B - 1) / (2 * C + 1)`, with printed times `B` and `C` in nanoseconds.

The native gates are 1.25× for each of nine targets and 0.95× for each of 9,282 historical cells. The initial candidate's target-only pilot was repeated after its shell wrapper exited before recording status. The first and second runs had minimum cell medians of 1.384461× and 1.394372×, respectively, over 27 matched pairs each. The selected revision's 27-pair pilot reached a minimum cell median of 1.922563×. The final study uses fresh pools and excludes all pilots and selection diagnostics.

## Candidate selection

The initial candidate `8fdee25e9383f8d8a8cae4f17c2b6cf920257775` passed the exact controls, including all 27,846 historical decisions and 14 path counters. Its first three native passes covered 83,619 pairs. All targets met 1.25×, with a minimum of 1.595594×. The uncapped, 12,378-byte, and 18,558-byte modes had 19, 15, and 21 historical misses, respectively. The lowest historical median was 0.910455×.

The longer diagnostic remeasured all 55 misses. It used three repetitions of all three fixture seeds, 45 groups of 48 warm-file decisions per pair, alternating blocks of four, and matched prepared identity. The 495-pair candidate comparison reproduced 37 misses, with a minimum of 0.876580×. The 495-pair baseline self-comparison had a minimum of 0.951288× and zero misses. The initial study was stopped and archived, including the partial passes.

In the repartitioned-reader object, GCC changed the emitted out-of-line witness helper from 382 to 436 bytes. The hot text section stayed at 72,008 bytes and the cold section grew by 54 bytes. With the selected revision, GCC inlined the helper into the retained-prefix path and reduced the cold section to 9,540 bytes. This evidence records the code-generation difference without attributing the observed loss to a specific instruction or placement.

Three alternative predicates were compared on the 55 affected historical cells and the nine new target cells. Each variant used 576 pairs with the same longer protocol on a pinned CPU. The selected revision combines inlining with checking the final row first. It cleared all 55 historical cells and had the highest minimum target ratio of the three variants.

| Variant | Minimum historical ratio | Historical misses | Minimum target ratio |
| --- | ---: | ---: | ---: |
| Inline witness predicate | 0.997178× | 0 | 1.824379× |
| Final row first | 0.940413× | 8 | 1.850358× |
| Inline predicate, final row first | 0.988467× | 0 | 1.938608× |

A supplemental run with a separate inlined final-row comparison also cleared the diagnostic gates. Its historical minimum was 0.973686× and its target minimum was 1.488547×. This run shared a CPU with the revised UBSan verifier, so it uses a different load from the three selection runs.

## Reproduce verification and timing

The measured native source is `51a0ebeb101d497c3084e8dd93262f2d0058388b`. Use the frozen PR #264 worktree above. Measurements use GCC 14.2.0 and Python 3.12.14 on an x86-64 Intel Xeon Platinum 8573C host. Three timing workers run during UBSan verification, and a fourth joins after the field sweeps.

```bash
source_dir=research/prime-field-ecdlp-followups
baseline_dir=/tmp/compact-pr264/$source_dir
PYTHONPATH=. python3 "$source_dir/compact-retained-final-row-probes.py" "$baseline_dir" --with-history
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
        "$baseline_dir" "final-row-$mode" "$label" --retained-final-row --long-targets \
        --balanced-blocks "${options[@]}" --cap "${caps[0]}" --cap "${caps[1]}" --cap "${caps[2]}"
done
for cap in 0 12378 18558; do
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" final-row-native/cap"$cap"-{a..l}.log --retained-final-row
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" final-row-caller/cap"$cap"-{X..Z}.log --retained-final-row
done
```

## Fixed study results for `51a0ebe`

The independent audit checked the full fixture permutations for all 334,476 native pairs. All nine target medians met 1.25×. One of 9,282 historical cells fell below 0.95×. The repository summarizer identified the same miss.

| Read cap | Minimum native target ratio | Historical cells | Minimum native historical ratio | Historical below 0.95× |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 2.104279× | 3,240 | 0.946083× | 1 |
| 12,378 bytes | 2.094282× | 3,021 | 0.956159× | 0 |
| 18,558 bytes | 2.090119× | 3,021 | 0.964309× | 0 |

The uncapped 62-bit `compactheldbudget294257-offset` fixture missed the native gate. Its 18th and 19th paired ratios were 0.941959× and 0.950207×. The fixture contains 16 length-294 records at each seed. The final-row witness runs only for length-257 records. The three historical medians below the floor after nine passes were all at the 12,378-byte cap. Those cells cleared the floor in the complete study.

A separate diagnostic remeasured the uncapped miss on one pinned CPU. Each comparison used nine repetitions per seed and 45 groups of 48 decisions per pair. The candidate comparison had a median of 1.002275× across 27 pairs, with 25 individual ratios at or above 0.95×. A separately compiled baseline self-comparison measured 1.002654× across 27 pairs, all at or above 0.95×. The longer run did not reproduce the original cell median. The diagnostic and the original grid remain separate.

The caller-inclusive pool contains 83,619 independently audited matched pairs. It includes Python file handling, the wrapper call, table identity preparation, and native verification. All nine targets met 1.25×. There were 48 historical medians below 0.95×.

| Read cap | Minimum caller target ratio | Minimum caller historical ratio | Historical below 0.95× |
| --- | ---: | ---: | ---: |
| Uncapped | 1.675522× | 0.921804× | 16 |
| 12,378 bytes | 1.662045× | 0.935532× | 23 |
| 18,558 bytes | 1.656267× | 0.939948× | 9 |

The native pool SHA-256 is `c74230525561b4a2c126e0cc18c9d84229d80b3c5b8b5567bcb1cf6f3a84d847`. The caller pool SHA-256 is `e2f4952da436d851bd39de6e72e6916fc809982678a0d5d4694ae9db0af3517b`. Each digest covers the sorted log names, a NUL byte after each name, and the corresponding file bytes.

The GitHub Actions budget prevented the hosted screenshot check from starting. [Hosted check annotation](https://github.com/isogeny-labs/isogeny-labs/actions/runs/50316239729/job/155206947704)

## Confirmatory native study

The confirmatory plan uses the same verifier source, frozen baseline, all 9,291 native cells, and the same floors. The six fresh passes use labels `m` through `r`, for 167,238 additional pairs. Historical pairs use 30 groups of 24 warm-file decisions per binary, and targets retain 45 groups of 48. Longer observations reduce the effect of short disturbances. Three pinned timing workers run without a concurrent caller pool or field sweep. Both the candidate and baseline still share prepared table identity, the warm file, and the core within each pair. Cap rotation, fixture permutation, four-decision alternation, and rounded-time ratio bounds remain as before. The confirmatory pool contains no original or diagnostic pairs.

```bash
source_dir=research/prime-field-ecdlp-followups
baseline_dir=/tmp/compact-pr264/$source_dir
for label in {m..r}; do
    case $(( ($(printf '%d' "'$label") - $(printf '%d' "'m")) % 3 )) in
        0) caps=(0 12378 18558) ;;
        1) caps=(12378 18558 0) ;;
        2) caps=(18558 0 12378) ;;
    esac
    PYTHONPATH=. taskset -c 0 python3 "$source_dir/compact-third-anchor-timing.py" collect \
        "$baseline_dir" final-row-confirmatory "$label" --retained-final-row --long-targets \
        --native-blocks --balanced-blocks --standard-groups 30 \
        --cap "${caps[0]}" --cap "${caps[1]}" --cap "${caps[2]}"
done
for cap in 0 12378 18558; do
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" final-row-confirmatory/cap"$cap"-{m..r}.log --retained-final-row
done
```

### Confirmatory results

The independent audit matched all 167,238 fresh pairs. All nine target medians met 1.25×. Seven historical medians fell below 0.95×. The full confirmatory pool SHA-256 is `ecca404c2913fb8cfa3f8a7335f9d979859386d8048cdd9d291ab2846161b7ae`.

| Read cap | Minimum target ratio | Minimum historical ratio | Historical below 0.95× |
| --- | ---: | ---: | ---: |
| Uncapped | 1.935343× | 0.946785× | 1 |
| 12,378 bytes | 1.893003× | 0.945770× | 4 |
| 18,558 bytes | 1.918519× | 0.946944× | 2 |

The fixed study's single uncapped miss cleared 0.95× in the confirmation. The seven confirmatory misses cleared 0.95× in the fixed study. In a separate retest of those seven cells using 27 pairs per cell, all candidate medians reached 0.95×, with a minimum of 0.989554×. All separately compiled baseline self-comparisons reached 0.95×, with a minimum of 0.989340×. The full-grid evidence still includes the seven confirmatory misses and the original uncapped miss.

## Adjacent paired measurements

The first two grid studies took the median time of each binary across the groups in an observation. This can divide two medians from different groups. The new timer keeps the same alternating four-decision blocks together in native code. It records both durations for each group and selects the group with the median paired ratio. Each printed time comes from that same group. Both binaries still measure full warm-file open, verification, and close with shared prepared table identity. The cell audit still uses the conservative bound on the printed times.

The pilot covered the eight historical misses from the two full grids and all nine targets, with nine matched pairs per cell and method. Each method ran 72 historical candidate pairs, 72 historical baseline self-comparison pairs, and 81 target pairs. Both methods used 31 groups of 24 decisions for history and 45 groups of 48 for targets. The method order was shuffled with seed `265122` on one pinned core. These 450 pilot pairs are separate from the next grid.

| Method | Minimum historical candidate median | Minimum historical self-comparison median | Median absolute self-comparison deviation from 1.0 | Minimum target median |
| --- | ---: | ---: | ---: | ---: |
| Separate native medians | 0.991261× | 0.958434× | 0.026003 | 1.895948× |
| Median of adjacent native pairs | 0.990539× | 0.999561× | 0.001584 | 1.899725× |

The next fixed grid uses the adjacent method with the same verifier, baseline, 9,291 cells, and gates of 1.25× for targets and 0.95× for history. Six fresh passes labeled `1` through `6` supply 167,238 pairs. Three pinned timing workers share the host. Standard observations use 31 groups of 24 complete decisions, and targets use 45 groups of 48. This study keeps the cap rotation and fixture seed formula. It excludes observations from both previous grids and all diagnostics.

```bash
source_dir=research/prime-field-ecdlp-followups
baseline_dir=/tmp/compact-pr264/$source_dir
for label in {1..6}; do
    case $(( (label - 1) % 3 )) in
        0) caps=(0 12378 18558) ;;
        1) caps=(12378 18558 0) ;;
        2) caps=(18558 0 12378) ;;
    esac
    PYTHONPATH=. taskset -c 0 python3 "$source_dir/compact-third-anchor-timing.py" collect \
        "$baseline_dir" final-row-adjacent "$label" --retained-final-row --long-targets \
        --native-blocks --balanced-blocks --paired-group-median --standard-groups 31 \
        --cap "${caps[0]}" --cap "${caps[1]}" --cap "${caps[2]}"
done
for cap in 0 12378 18558; do
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" final-row-adjacent/cap"$cap"-{1..6}.log --retained-final-row
done
```

### Adjacent full-grid results

The independent audit checked all 167,238 fresh adjacent pairs. All nine target medians passed 1.25×, and all 9,282 historical medians passed 0.95×. The repository summarizer agreed at each read cap.

| Read cap | Minimum target ratio | Minimum historical ratio | Minimum among PR #264 targets |
| --- | ---: | ---: | ---: |
| Uncapped | 1.917229× | 0.968340× | 1.292741× |
| 12,378 bytes | 1.878478× | 0.973016× | 1.278778× |
| 18,558 bytes | 1.893041× | 0.970709× | 1.284724× |

The adjacent pool SHA-256 is `66dd9781caa0a591846fb361f339c277b1b563066f15c754c71d72f258da18cb`, computed with the same sorted file names and bytes as the earlier pools.

All three native pools and the caller-inclusive pool measure synthetic warm files on one host. The first two native grids recorded one and seven historical misses, respectively. The caller pool recorded 48 historical misses.

## Following checkpoint

In these fixtures, the six windows and both tail witnesses match phases 0 and 9. The complete body initially fails at phase 0. The four interior offsets 133, 162, 192, and 224 can distinguish the remaining phases. Copying the phase-9 templates into the first three phase-0 interior positions delays the first informative comparison until offset 224. Copying all four keeps the evidence ambiguous.

| Cohort | Informative offset | Phases supported there | Full matching phases |
| --- | ---: | --- | --- |
| First interior row | 133 | {9} | {9} |
| Last interior row | 224 | {9} | {9} |
| Ambiguous | None | {0, 9} across all four | {9} |
| Changed-valid row 120 | 224 | {9} | Empty |
| Invalid row 120 | 224 | {9} | Empty |
| Neither phase matches row 224 | 224 | Empty | Empty |

The independent affine oracle and exhaustive comparison across all 263 phases check 99 compact geometries and 144 decisions per cohort. The changed-valid and neither-phase controls are accepted by arithmetic. The invalid control is rejected.

```bash
source_dir=research/prime-field-ecdlp-followups
PYTHONPATH=. python3 "$source_dir/compact-retained-interior-tie-checkpoint.py"
```

The next objective retains at most two phases in one scan. When exactly two phases survive, compare at most four interior rows. Nominate at most one unique different phase, then require all 257 rows to match. Preserve immediate full matches and unique nominations. Use arithmetic when the evidence remains ambiguous or three phases survive. Test both the first- and last-row recovery workloads, with 18 native targets across the existing fields and read caps and 9,291 historical cells. Repeat the UBSan boundary and historical checks and report caller-inclusive timing separately.
