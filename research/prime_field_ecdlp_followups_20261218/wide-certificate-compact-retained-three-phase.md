# Bounded interior witnesses for three retained phases

All eight fixed witnesses in these synthetic length-257 bodies agree at phases 0, 9, and 18 of the stride-263 seed. The initial comparison at phase 0 fails. In the early fixture, row 133 eliminates phase 0 and row 162 eliminates phase 18. In the last-witness fixture, all three phases survive rows 133 and 162. Row 192 then eliminates phase 0, and row 224 eliminates phase 18.

| Cohort | Phases after the interior witnesses | Complete matching phases | Affine decision |
| --- | --- | --- | --- |
| Early elimination | {9} | {9} | Accept |
| Last elimination | {9} | {9} | Accept |
| Ambiguous | {9, 18} | {9} | Accept |
| Changed-valid row 120 | {9} | Empty | Accept |
| Invalid row 120 | {9} | Empty | Reject |
| Neither phase at row 224 | Empty | Empty | Accept |

## Frozen baseline

The baseline is PR #266 at `fa581870f49a29b3ddd8e42f8109d6677e9bdf1d`. Each cohort combines 61-, 62-, and 63-bit fields with seeds 133–135. The independent oracle checks all 263 rotations and all 144 affine decisions per cohort. The frozen UBSan reader checks every cohort across four read caps. The two timing fixtures add 18 target cells across three timing caps and keep all 9,309 historical cells.

```bash
git worktree add --detach /tmp/compact-pr266 fa581870f49a29b3ddd8e42f8109d6677e9bdf1d
source_dir=research/prime-field-ecdlp-followups
PYTHONPATH=. taskset -c 0 python3 "$source_dir/compact-retained-three-phase-checkpoint.py" \
    --baseline "/tmp/compact-pr266/$source_dir"
```

The affine oracle verified 594 compact geometries and 864 decisions. The frozen UBSan reader preserved all 216 file decisions with zero retained-prefix replays.

The baseline recorded 54 native warm-file medians with prepared table identity. Each observation summarizes 45 groups of 48 full open, verify, and close decisions.

| Cohort | Read cap | Stream medians | Minimum (µs) | Median (µs) | Maximum (µs) |
| --- | --- | ---: | ---: | ---: | ---: |
| Early | Uncapped | 9 | 19.059 | 20.078 | 20.740 |
| Early | 12,378 bytes | 9 | 19.029 | 19.580 | 20.813 |
| Early | 18,558 bytes | 9 | 19.186 | 19.357 | 21.160 |
| Last | Uncapped | 9 | 19.161 | 19.779 | 21.270 |
| Last | 12,378 bytes | 9 | 19.372 | 20.710 | 21.499 |
| Last | 18,558 bytes | 9 | 19.122 | 19.613 | 20.224 |

## Acceptance

After one initial full mismatch, traverse the retained seed at most once. Keep at most three phases satisfying the fixed witnesses. A fourth phase triggers fallback. When multiple phases remain, use up to four exact interior rows to eliminate candidates. A unique different phase can attempt one complete equality check over all 257 rows. Use the existing arithmetic verifier for absent or ambiguous evidence and failed complete comparisons.

Check all 263 rotations and explicitly exercise the fourth-phase fallback. Preserve immediate full matches, one- and two-phase recovery, both retained slots, stride-128 behavior, length-256 and framing boundaries, staging and per-refill proof limits, rejection state, and all historical decisions and counters. Require each of the 18 native target medians to meet 1.25× and all 9,309 historical medians to meet 0.95×. Measure complete warm-file open, verification, and close with matched prepared identity. Report caller-inclusive timing and its cap-specific misses separately.

## Replay condition

The existing inline anchor scan keeps the first two matching phases. At a third fixed match, a separate path advances from the next row to the end of the seed. A fourth fixed match returns to arithmetic. The two scan segments visit disjoint ranges, so a retained seed is traversed at most once.

For a three-phase tie, each interior row removes every phase whose seed row differs. A phase with complete equality must survive every witness, because each witness is a row in the present body. The filter stops when zero or one phase remains or when it exhausts the four positions. A sole phase different from the failed one can attempt full equality. Replay requires both exact spans to match across all 257 rows.

## Matched timing protocol

Six native passes supply 167,886 pairs. Three separate caller-inclusive passes supply 83,943 pairs. Pairs share a warm file and a pinned CPU. Native measurements share prepared identity and alternate four complete file decisions at a time, reporting both timings from the group with the median paired ratio. Historical native observations use 31 groups of 24 decisions per binary. Caller-inclusive history uses 15 groups of 24 and includes Python file handling and table identity preparation. Targets use 45 groups of 48 in both pools. The fixture permutation seed is `268000 + 31 * ord(label) + cap`, and the cap order rotates per pass.

The 189-pair pilot covered all 18 new targets and 45 historical controls, including both PR #266 fixtures and selected earlier replay fixtures. The minimum target median was 1.787519×. The minimum historical median was 0.911847× for the 62-bit last-witness PR #266 fixture at 12,378 bytes. In a 27-pair retest, that cell measured 1.003935× against the candidate and 0.998822× in a separately loaded baseline self-comparison. The adjacent near-floor control at 18,558 bytes measured 0.992066× and 1.008256×, respectively. The fixed grids exclude all pilot and retest pairs.

## Reproduction

```bash
source_dir=research/prime-field-ecdlp-followups
baseline_dir=/tmp/compact-pr266/$source_dir
PYTHONPATH=. python3 "$source_dir/compact-retained-three-phase-probes.py" "$baseline_dir" --with-history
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
        "$baseline_dir" "three-phase-$pool" "$label" --retained-three-phase --long-targets --balanced-blocks \
        "${options[@]}" --cap "${caps[0]}" --cap "${caps[1]}" --cap "${caps[2]}"
done
for cap in 0 12378 18558; do
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" three-phase-native/cap"$cap"-{1..6}.log --retained-three-phase
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" three-phase-caller/cap"$cap"-{X..Z}.log --retained-three-phase
done
```
