# Resolving six-window phase ties with one tail row

## Checkpoint

The compact body begins at phase 9 of a verified stride-263 seed. Each witness copies its template from phase 9 into the supported rivals. At phase `p`, a destination starts at seed row `(p + offset) % 263`.

| Body offsets | Matching phases | Omitted rival |
| --- | --- | --- |
| 6–9 | {0, 9, 19, 54, 129, 134, 138} | 148 |
| 20–23 | {0, 9, 19, 54, 134, 138, 148} | 129 |
| 45–48 | {0, 9, 19, 129, 134, 138, 148} | 54 |
| 70–73 | {0, 9, 19, 54, 129, 134, 148} | 138 |
| 96–99 | {0, 9, 54, 129, 134, 138, 148} | 19 |
| 110–113 | {0, 9, 19, 54, 129, 138, 148} | 134 |
| 243 | {9, 19, 54, 129, 134, 138, 148} | 0 |

Every six-witness subset retains phase 9 and the rival omitted by the unused witness. All seven isolate phase 9. Giving phase 0 the tail row changes the joint match to {0, 9}, while the unchanged body still has one full match. The changed-valid and invalid controls modify only body row 120. They preserve all witnesses and have no full match.

The independent affine oracle and exhaustive comparison against all 263 phases check 99 compact geometries and 144 decisions in each of four cohorts across three fields and seeds 133–135. Frozen PR #263 preserved all 144 UBSan file decisions across four read caps and recorded zero retained-prefix replays. All earlier timing grids are unchanged. This study adds nine targets to 9,273 historical cells.

## Reproduce the frozen baseline

Use an available CPU for `taskset`.

```bash
git worktree add --detach /tmp/compact-pr263 4d24034930cea5c9590fb3e3c5108f015344b42b
source_dir=research/prime-field-ecdlp-followups
PYTHONPATH=. taskset -c 0 python3 "$source_dir/compact-retained-tail-row-checkpoint.py" \
    --baseline "/tmp/compact-pr263/$source_dir"
```

Each native baseline observation is the median of 45 groups of 48 complete warm-file open, verification, and close decisions with prepared table identity. The matched study will share the prepared identity and file between baseline and candidate.

| Read cap | Stream medians | Minimum (µs) | Median (µs) | Maximum (µs) |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 9 | 18.015 | 18.683 | 19.253 |
| 12,378 bytes | 9 | 18.639 | 19.054 | 19.962 |
| 18,558 bytes | 9 | 18.014 | 18.743 | 19.223 |

## Exact replay condition

After the initial full mismatch, the existing retained scan checks the six complete four-row witnesses and the single row at body offset 243. The tail row uses one exact row comparison at the corresponding position modulo 263. If the failed phase matches every witness, no different phase can be the sole match. Otherwise, one retained scan can nominate a unique different phase. The verifier compares every one of the 257 present rows before replay. An absent or ambiguous nomination, or a mismatch in either full span, follows the existing fallback path.

A phase that was unique with the previous six witnesses and passed the full comparison also matches the tail row. This additional intersection preserves the earlier successful replay. An initial full match still returns immediately.

## UBSan controls

The direct probes cover all 263 phases, wraparound in all six windows and the tail row, a missing row in each witness, and both empty and ambiguous intersections. The focused stream checks passed 288 file decisions across four read caps. They counted 1,980 nomination attempts, 1,584 complete alternative comparisons, and 1,116 retained-prefix replays. Ambiguous evidence triggered zero alternative comparisons. Both row-120 controls reached the full comparison before falling back to arithmetic.

All 36 pipe decisions matched, including incomplete headers and bodies. The stride-128 nomination matched for 396 pairs with byte-identical prefixes and opposite stride-257 continuations. Both retained slots replayed in 144 historical decisions. The refresh proof probes enforce 24,720 staging bytes, at most one proof attempt per refill, and unchanged rejection snapshots.

All 27,819 historical decisions and 14 path counters matched frozen PR #263. Complete UBSan sweeps passed at 61, 62, and 63 bits. All 36 repository tests passed.

## Matched study

The fixed plan has 12 native passes for 334,152 pairs and three separate caller-inclusive passes for 83,538 pairs. A native pair shares one pinned CPU, one warm file, and prepared table identity. It measures the full open, verification, and close. The caller pool also includes Python file handling and table identity preparation. Both modes alternate four-decision blocks, rotate cap order, and use the fixture permutation seed `264000 + 31 * ord(label) + cap`.

Historical observations use 15 groups of 24 decisions. Target observations use 45 groups of 48. Cell medians pool the three fixture seeds by field and read cap. The independent audit checks fixture permutations and computes the lower bound on each ratio as `(2 * B - 1) / (2 * C + 1)`, with printed times `B` and `C` in nanoseconds.

The native gates are 1.25× for each of nine targets and 0.95× for each of 9,273 historical cells. The target-only pilot had a minimum cell median of 1.447734× over 27 matched pairs. The fixed pools exclude these observations.

## Interim timing diagnostic

The first three native passes covered 83,538 matched pairs. All nine target medians passed, with a minimum of 1.697625×. Of the historical cells, 62 fell below 0.95×. The uncapped, 12,378-byte, and 18,558-byte modes accounted for 22, 21, and 19 misses, respectively. The lowest interim historical median was 0.914731×.

The diagnostic remeasured those 62 cells on a separate pinned CPU. It used three repetitions of all three fixture seeds, 45 groups of 48 warm-file decisions per pair, and the same four-decision alternation and shared prepared identity. One 558-pair pool compared baseline and candidate. A second 558-pair pool compared separately loaded copies of the baseline. All diagnostic medians met 0.95×. The minimum was 0.984049× for the candidate and 0.984384× for the baseline self-comparison. The fixed study continued with the original binary, labels, and fixture orders. Its medians use only the planned observations.

## Reproduce verification and timing

The measured native source is `295af36eabcfe65e5cdf594ad836c580c58464d9`. Use the frozen PR #263 worktree above. Measurements use GCC 14.2.0 and Python 3.12.14 on an x86-64 Intel Xeon Platinum 8573C host. Three timing workers run during UBSan verification, and a fourth joins after the field sweeps.

```bash
source_dir=research/prime-field-ecdlp-followups
baseline_dir=/tmp/compact-pr263/$source_dir
PYTHONPATH=. python3 "$source_dir/compact-retained-tail-row-probes.py" "$baseline_dir" --with-history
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
        "$baseline_dir" "tail-row-$mode" "$label" --retained-tail-row --long-targets \
        --balanced-blocks "${options[@]}" --cap "${caps[0]}" --cap "${caps[1]}" --cap "${caps[2]}"
done
for cap in 0 12378 18558; do
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" tail-row-native/cap"$cap"-{a..l}.log --retained-tail-row
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" tail-row-caller/cap"$cap"-{X..Z}.log --retained-tail-row
done
```

## Native results

All 334,152 matched pairs followed the declared fixture permutations. The repository summarizer and an independent rational-arithmetic audit agreed. All nine target medians met 1.25×, and all 9,273 historical medians met 0.95×.

| Read cap | Target cells | Minimum target ratio | Historical cells | Minimum historical ratio | Minimum among PR #263 targets |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 3 | 1.694181× | 3,237 | 0.970121× | 0.997035× |
| 12,378 bytes | 3 | 1.692039× | 3,018 | 0.964117× | 0.997392× |
| 18,558 bytes | 3 | 1.707245× | 3,018 | 0.964057× | 0.994488× |

## Caller-inclusive results

The separate caller pool audited all 83,538 matched pairs. It includes Python file handling, the wrapper call, table identity preparation, and native verification. All nine target medians met 1.25×. Of the 9,273 historical medians, 64 fell below 0.95×. All nine PR #263 targets met 0.95×. This pool contributed nine paired ratios per cell.

| Read cap | Minimum target ratio | Targets below 1.25× | Minimum historical ratio | Historical below 0.95× |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 1.436187× | 0 | 0.911975× | 29 |
| 12,378 bytes | 1.463594× | 0 | 0.924634× | 11 |
| 18,558 bytes | 1.440756× | 0 | 0.922267× | 24 |

The lowest historical caller median was 0.911975× for the uncapped 62-bit `laterextramiss263-all-leading-periods-offset` fixture. Its native median was 1.009962×.

The native pool SHA-256 is `fc5bf5398d73eb6b0edea6c4ff0aa7884ef490c16e3e4bf81c2d1583e5b744b6`. The caller pool SHA-256 is `d5f0ac88e16bf25a5fac2552665d509bc564ded970c289ac4eae3c97b9e5c6e7`. Each digest covers the sorted log names, a NUL byte after each name, and the corresponding file bytes.

The timings cover synthetic certificates and warm files on one host. Wall-clock timings vary by run.

The GitHub Actions budget prevented the hosted screenshot check from starting. [Hosted check annotation](https://github.com/isogeny-labs/isogeny-labs/actions/runs/50298953909/job/155147784501)

## Following checkpoint

The last present row at body offset 256 can distinguish phases 0 and 9 when the six windows and the row at offset 243 match both. At phase 9 the final row wraps to seed row 2. At phase 0 it corresponds to seed row 256. The construction leaves seed row 256 outside the existing witness placements, so copying row 2 to row 256 gives an ambiguous joint match without changing any of the earlier witnesses.

The four cohorts cover a unique final-row intersection, an ambiguous intersection, a changed-valid mismatch at row 120, and invalid arithmetic at row 120. The independent affine oracle and exhaustive comparison against all 263 phases check 99 compact geometries and 144 decisions per cohort. Each compact body also supplies a framed length-256 control. Its earlier evidence still matches phases 0 and 9, and it has no row at offset 256.

```bash
source_dir=research/prime-field-ecdlp-followups
PYTHONPATH=. python3 "$source_dir/compact-retained-final-row-checkpoint.py"
```

The next objective is to check the final present row with the existing witnesses in the same retained scan. Keep full 257-row equality as the replay requirement, and verify the length-256 boundary under UBSan. Repeat the historical path audit and test nine new native targets and 9,282 historical cells with the same thresholds. Report caller-inclusive timing separately.
