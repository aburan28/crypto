# Bounded interior witnesses for two retained phases

The warm length-257 certificate body is a rotation of a verified stride-263 seed. Six four-row windows and the two single-row witnesses at offsets 243 and 256 support both phases 0 and 9. The initial complete comparison at phase 0 fails. A scan can retain two phases, then test exact agreement at the four interior offsets 133, 162, 192, and 224.

| Cohort | First informative offset | Surviving phases | Full matches | Affine decision |
| --- | ---: | --- | --- | --- |
| First witness | 133 | {9} | {9} | Accept |
| Last witness | 224 | {9} | {9} | Accept |
| Ambiguous | None | {0, 9} | {9} | Accept |
| Changed-valid row 120 | 224 | {9} | Empty | Accept |
| Invalid row 120 | 224 | {9} | Empty | Reject |
| Neither matches row 224 | 224 | Empty | Empty | Accept |

The last-witness cohort copies the phase-9 rows into the first three phase-0 positions. The ambiguous cohort also copies the fourth row. In the neither-match cohort, row 224 comes from a verified seed row different from both proposed rows. The affine oracle checks all body decisions independently of phase evidence.

## Frozen baseline

The baseline is PR #265 at `a9ed837cbf768b8d9268d68e24cb46f63f7c4fda`. The checkpoint builds each cohort across 61-, 62-, and 63-bit fields and seeds 133–135. It compares all 263 rotations and checks 99 compact geometries and 144 affine decisions per cohort. The frozen UBSan reader checks all six cohorts across four read caps. The first and last witness cohorts supply 18 new native target cells across the three timing caps. The historical grid has 9,291 cells.

```bash
git worktree add --detach /tmp/compact-pr265 a9ed837cbf768b8d9268d68e24cb46f63f7c4fda
source_dir=research/prime-field-ecdlp-followups
PYTHONPATH=. taskset -c 0 python3 "$source_dir/compact-retained-interior-tie-checkpoint.py" \
    --baseline "/tmp/compact-pr265/$source_dir"
```

The affine oracle checked 594 compact geometries and 864 decisions across all six cohorts. The frozen UBSan reader preserved all 216 file decisions with zero retained-prefix replays. The timing grid preserves the earlier study grids and adds two fixtures at each cap.

The frozen native reader recorded 54 warm-file medians. Each uses 45 groups of 48 complete decisions with prepared table identity.

| Informative witness | Read cap | Stream medians | Minimum (µs) | Median (µs) | Maximum (µs) |
| --- | --- | ---: | ---: | ---: | ---: |
| First | Uncapped | 9 | 20.064 | 20.873 | 23.209 |
| First | 12,378 bytes | 9 | 20.280 | 20.843 | 24.147 |
| First | 18,558 bytes | 9 | 19.885 | 21.767 | 22.909 |
| Last | Uncapped | 9 | 19.662 | 21.500 | 22.213 |
| Last | 12,378 bytes | 9 | 20.306 | 21.168 | 22.552 |
| Last | 18,558 bytes | 9 | 18.825 | 20.375 | 22.080 |

## Acceptance

Keep the initial complete comparison. After a mismatch, make at most one retained scan. A third matching phase ends the attempt. Only a two-phase tie receives up to four interior witnesses. A unique different phase requires exact agreement over all 257 rows before replay. The existing verifier handles absent evidence, irreducible ambiguity, and any full comparison mismatch.

Check all 263 witness offsets, an explicit third phase, both retained slots, length-256 and framing boundaries, stride-128 behavior, refill and staging bounds, rejection state, and all historical decisions and path counters. Compare the full open, verify, and close of each warm file with shared prepared identity. Require each of the 18 native targets to meet 1.25× and all 9,291 native historical medians to meet 0.95×. Report caller-inclusive timing and misses by cap.

## Replay condition

The scan compares the fixed evidence at each anchor occurrence and retains the first two matching phases. It advances through nonmatching anchors in one tight inline loop, then resumes at the row after each matching anchor. Encountering a third phase ends the attempt. An empty result or a sole candidate equal to the failed phase also ends the attempt. A sole different phase can proceed directly to the existing full comparison.

With two survivors, body row `i` is compared against seed row `(phase + i) % 263` for each phase, in order at offsets 133, 162, 192, and 224. Both matches advance to the next witness. Neither match ends the attempt. One match nominates a phase only if it differs from the initial phase. The initial mismatch and the alternative full comparison use the same two exact spans as the frozen verifier.

Every exact rotation satisfies every witness, including when the corresponding seed row wraps. Eliminating a phase therefore rules out complete equality for that phase. The bounded scan and interior comparisons only select a candidate. All 257 rows still have to match before replay.

## Matched study

The fixed study uses six native passes with 167,562 matched pairs and three separate caller-inclusive passes with 83,781 matched pairs. Fixture order uses seed `266000 + 31 * ord(label) + cap` and each pass rotates the read caps. Native measurements share prepared table identity, a warm file, and a pinned CPU. The adjacent native timer alternates four-decision blocks and records both times from the group with the median paired ratio. Historical observations use 31 groups of 24 complete decisions, and targets use 45 groups of 48. Caller-inclusive observations use 15 groups of 24 for history and 45 groups of 48 for targets. They include Python file handling and table identity preparation.

The cell median pools the three fixture seeds. The independent audit checks the exact fixture permutation and computes a conservative ratio from each rounded pair. The target-only pilot is separate from both fixed pools.

## Candidate selection

The initial candidate `3b0af72` passed the focused UBSan probes, the complete historical decision and counter audit, and the 61-bit field sweep. Its 54-pair native pilot cleared the target floor in all 18 cells, with minimum 1.437860×. The first three native passes audited 83,781 pairs. All 18 targets passed, with minimum 1.435864×. The historical minima were 0.729491× uncapped, 0.731428× at 12,378 bytes, and 0.720217× at 18,558 bytes. The counts below 0.95× were 30, 32, and 32, including all nine PR #265 target cells. The initial run stopped after this result. Its complete and partial logs are separate from the selected revision's pools.

The compiled initial scan loads the end pointer and jumps around the witness comparisons at each nonmatching anchor. The frozen scan keeps those advances in a short loop. The selection remeasured the 94 affected historical cells and 18 targets with three paired observations per cell, one at each fixture seed. All comparisons used the adjacent native timer. The baseline self-comparison uses a separately compiled copy of the frozen verifier.

| Variant | Minimum historical median | Historical below 0.95× | Minimum target median |
| --- | ---: | ---: | ---: |
| Initial scan | 0.664464× | 90 | 1.422227× |
| Branch hint | 0.830199× | 78 | 1.612774× |
| Separate anchor helper | 0.877346× | 90 | 1.644259× |
| Inline anchor loop | 0.993260× | 0 | 1.796497× |
| Baseline self-comparison | 0.994602× | 0 | |

The inline loop was selected for complete verification. It resumes at the next row after each anchor, so the seed is still traversed at most once. A fresh 54-pair pilot measured a minimum of 1.773442× across the 18 targets. Both pilots, the selection diagnostics, and the retired timing pool are excluded from the selected revision's full grids.

## Reproduction

```bash
source_dir=research/prime-field-ecdlp-followups
baseline_dir=/tmp/compact-pr265/$source_dir
PYTHONPATH=. python3 "$source_dir/compact-retained-interior-tie-probes.py" "$baseline_dir" --with-history
PYTHONPATH=. python3 "$source_dir/wide-certificate-streaming.py" --sanitize --checks-only --read-ahead
for label in {1..6} {X..Z}; do
    pool=native
    first=1
    options=(--native-blocks --paired-group-median --standard-groups 31)
    if [[ $label =~ [XYZ] ]]; then
        pool=caller
        first=X
        options=()
    fi
    case $(( ($(printf '%d' "'$label") - $(printf '%d' "'$first")) % 3 )) in
        0) caps=(0 12378 18558) ;;
        1) caps=(12378 18558 0) ;;
        2) caps=(18558 0 12378) ;;
    esac
    PYTHONPATH=. taskset -c 0 python3 "$source_dir/compact-third-anchor-timing.py" collect \
        "$baseline_dir" "interior-$pool" "$label" --retained-interior --long-targets --balanced-blocks \
        "${options[@]}" --cap "${caps[0]}" --cap "${caps[1]}" --cap "${caps[2]}"
done
for cap in 0 12378 18558; do
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" interior-native/cap"$cap"-{1..6}.log --retained-interior
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" interior-caller/cap"$cap"-{X..Z}.log --retained-interior
done
```

## Verified results

The direct UBSan probes tested all 263 rotations, all four interior witnesses, unresolved evidence, and refusal to nominate a phase when three candidates match the fixed evidence.
Across 360 file decisions the probes counted 2,772 nominations, 1,944 complete alternative comparisons, and 1,512 exact replays. The 2,376 warmed length-256 controls agreed on all 14 counters and made zero retained-prefix attempts. All 36 exact and partial pipe decisions, 396 stride-128 boundary pairs, 144 historical both-slot decisions, and the 24,720-byte staging and refill bounds passed.

The frozen verifier and candidate matched 27,873 historical decisions and all 14 path counters. Complete UBSan field sweeps passed at 61, 62, and 63 bits, and all 36 repository tests passed.

### Native timing

Verifier commit `8ce98e8ed64d7fadfc0af679cbba86401d8dffb6` was measured against frozen PR #265. The repository summarizer and the independent rational audit agreed on 167,562 matched pairs. All 18 target medians cleared 1.25× and all 9,291 historical medians cleared 0.95×.

| Read cap | Targets | First-witness minimum | Last-witness minimum | Historical cells | Minimum historical ratio | PR #265 target minimum |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 6 | 1.854171× | 1.811661× | 3,243 | 0.966685× | 0.996229× |
| 12,378 bytes | 6 | 1.826406× | 1.792290× | 3,024 | 0.973303× | 0.997297× |
| 18,558 bytes | 6 | 1.855638× | 1.828334× | 3,024 | 0.972566× | 0.999727× |

### Caller-inclusive timing

The caller-inclusive pool audited 83,781 matched pairs across the same cells.

| Read cap | Minimum target ratio | Targets below 1.25× | Minimum historical ratio | Historical below 0.95× |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 1.453047× | 0 | 0.936012× | 4 |
| 12,378 bytes | 1.430420× | 0 | 0.927984× | 15 |
| 18,558 bytes | 1.444299× | 0 | 0.935370× | 4 |

The native pool SHA-256 is `a4862fe60380ba5d6fd3ea6dd17843d8f467a78999c13d5ab56cad84d00708cb`. The caller pool SHA-256 is `90422db4cc5a054af32008c5def95cb1e1b1289c75ae64fd5ac0dfba31cc8d49`. Each covers the sorted log names, a NUL byte after each name, and the corresponding log bytes.

These synthetic warm-file measurements used GCC 14.2.0 and Python 3.12.14 on one x86-64 Intel Xeon Platinum 8573C host. The caller-inclusive measurements reflect the additional wrapper work and run-to-run variation.

The GitHub Actions budget prevented the hosted screenshot job from starting. [Hosted annotation](https://github.com/isogeny-labs/isogeny-labs/actions/runs/50355564750/job/155343889657)

## Following checkpoint

The next fixtures make all eight fixed witnesses agree at phases 0, 9, and 18. Complete equality still holds only at phase 9 for the early, last, and ambiguous controls. In the early fixture, row 133 eliminates phase 0 and row 162 eliminates phase 18. In the late fixture, the first two rows keep all three phases, row 192 eliminates phase 0, and row 224 eliminates phase 18. The ambiguity control retains phases 9 and 18 after row 224. The changed-valid, invalid, and neither-match cases test fallback and exact equality.

The affine oracle and exhaustive 263-phase geometry check passed 99 short bodies and 144 decisions per cohort. The selected verifier preserved all 216 file decisions under UBSan across the four read caps and recorded zero retained-prefix replays. A follow-on can retain at most three phases, reject a fourth, and use the same four interior rows to identify one different phase in one scan. It must preserve the one- and two-phase behavior, the length and framing controls, and the full 257-row equality requirement. Two new target fixtures add 18 timing cells to 9,309 historical cells.

```bash
PYTHONPATH=. python3 research/prime-field-ecdlp-followups/compact-retained-three-phase-checkpoint.py
```
