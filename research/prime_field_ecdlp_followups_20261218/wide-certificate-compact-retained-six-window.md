# Intersecting six phase windows in warm length-257 replay

## Checkpoint

The compact body begins at phase 9 of a verified stride-263 seed. Each witness copies the four-row template from phase 9 into its supported rivals. At phase `p`, a destination starts at seed row `p + offset`.

| Body offsets | Matching phases | Omitted rival |
| --- | --- | --- |
| 6–9 | {0, 9, 118, 128, 138, 148} | 18 |
| 20–23 | {0, 9, 18, 128, 138, 148} | 118 |
| 45–48 | {0, 9, 18, 118, 138, 148} | 128 |
| 70–73 | {0, 9, 18, 118, 128, 148} | 138 |
| 96–99 | {0, 9, 18, 118, 128, 138} | 148 |
| 110–113 | {9, 18, 118, 128, 138, 148} | 0 |

Each five-window subset retains phase 9 and the rival omitted by the unused window. All six isolate phase 9. Adding phase 0 to the last witness gives a joint match at {0, 9}, while the exact body still has one full match. The changed-valid and invalid controls modify only body row 120. They preserve the six witnesses and have no full match.

The affine oracle and exhaustive comparison against all 263 phases checked 99 compact geometries and 144 decisions in each cohort across three fields and seeds 133–135. Frozen PR #262 preserved all 144 UBSan file decisions across four read caps and recorded zero retained-prefix replays. All earlier timing grids are unchanged. This study adds nine targets to 9,264 historical cells.

## Reproduce the frozen baseline

Use an available CPU for `taskset`.

```bash
git worktree add --detach /tmp/compact-pr262 7572b4e92d704308ac52503dc0cd91d187475c9b
source_dir=research/prime-field-ecdlp-followups
PYTHONPATH=. taskset -c 0 python3 "$source_dir/compact-retained-six-window-checkpoint.py" \
    --baseline "/tmp/compact-pr262/$source_dir"
```

Each native baseline observation is the median of 45 groups of 48 warm-file open, verification, and close decisions with prepared table identity. The matched study will share the prepared identity and file between baseline and candidate.

| Read cap | Stream medians | Minimum (µs) | Median (µs) | Maximum (µs) |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 9 | 17.711 | 17.997 | 18.308 |
| 12,378 bytes | 9 | 18.043 | 18.365 | 19.465 |
| 18,558 bytes | 9 | 17.904 | 18.051 | 19.480 |

## Exact replay condition

After the initial full mismatch, the retained scan checks the intersection of six complete four-row witnesses. If the failed phase already matches all witnesses, no different phase can be the sole match. The scan probes each possible retained start with the existing anchor filter. A unique different phase may nominate one full comparison across all 257 present rows, using both contiguous spans when the phase wraps. A mismatch leaves the verifier on its existing fallback path.

A phase that was unique with five witnesses and passed the full comparison necessarily agrees at the sixth window. Intersecting with the new witness preserves that replay. The initial full comparison still returns immediately on equality.

## UBSan controls

The direct probes cover all 263 phases, wraparound in each window, a missing row in each witness, and both empty and ambiguous intersections. The focused stream checks passed 288 file decisions across four read caps. They counted 1,980 nomination attempts, 1,584 complete alternative comparisons, and 1,116 retained-prefix replays. Ambiguous evidence triggered zero alternative comparisons. Both row-120 controls reached the full comparison before falling back to arithmetic.

All 36 pipe decisions matched, including incomplete headers and bodies. The stride-128 nomination matched for 396 pairs with byte-identical prefixes and opposite stride-257 continuations. Both retained slots replayed in 144 historical decisions. The refresh proof probes enforce 24,720 staging bytes, at most one proof attempt per refill, and unchanged rejection snapshots.

All 27,792 historical decisions and 14 path counters matched frozen PR #262. Complete UBSan sweeps passed at 61, 62, and 63 bits. All 36 repository tests passed.

## Matched study

The fixed plan has 12 native passes for 333,828 pairs and three separate caller-inclusive passes for 83,457 pairs. Each native pair shares one pinned CPU, one warm file, and prepared table identity. It measures the full open, verification, and close. The caller pool includes Python file handling and table identity preparation. Both pools alternate four-decision blocks, rotate cap order, and use the fixture permutation seed `263000 + 31 * ord(label) + cap`.

Historical observations use 15 groups of 24 decisions. Target observations use 45 groups of 48. Cell medians pool the three seeds by fixture, field, and cap. The independent audit checks permutations and computes the lower bound on each ratio as `(2 * B - 1) / (2 * C + 1)`, with printed times `B` and `C` in nanoseconds.

The native gates are 1.25× for each of nine targets and 0.95× for each of 9,264 historical cells. The target-only pilot had a minimum cell median of 1.537094× over 27 matched pairs. The fixed pools exclude these observations.

## Interim timing diagnostic

The first three native passes covered 83,457 matched pairs. All nine target medians passed, with a minimum of 1.727372×. Of the historical cells, 27 fell below 0.95×. The uncapped, 12,378-byte, and 18,558-byte modes accounted for 2, 4, and 21 misses, respectively. The lowest interim historical median was 0.913350×.

The diagnostic remeasured those 27 cells on a separate pinned CPU. It used three repetitions of all three fixture seeds, 45 groups of 48 warm-file decisions per pair, and the same four-decision alternation and shared prepared identity. One 243-pair pool compared baseline and candidate. A second 243-pair pool compared separately loaded copies of the baseline. All diagnostic medians met 0.95×. The minimum was 0.982381× for the candidate and 0.977258× for the baseline self-comparison. The fixed study continued with the original binary, labels, and fixture orders. Its medians use only the planned observations.

## Reproduce verification and timing

The measured native source is `ffe5f20686a2da7c41d8e28b24e3ba141cdc0c00`. Use the frozen PR #262 worktree above. Measurements use GCC 14.2.0 and Python 3.12.14 on an x86-64 Intel Xeon Platinum 8573C host. Three timing workers run during UBSan verification, and a fourth joins after the field sweeps.

```bash
source_dir=research/prime-field-ecdlp-followups
baseline_dir=/tmp/compact-pr262/$source_dir
PYTHONPATH=. python3 "$source_dir/compact-retained-six-window-probes.py" "$baseline_dir" --with-history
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
        "$baseline_dir" "six-window-$mode" "$label" --retained-six-window --long-targets \
        --balanced-blocks "${options[@]}" --cap "${caps[0]}" --cap "${caps[1]}" --cap "${caps[2]}"
done
for cap in 0 12378 18558; do
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" six-window-native/cap"$cap"-{a..l}.log --retained-six-window
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" six-window-caller/cap"$cap"-{X..Z}.log --retained-six-window
done
```

## Native results

All 333,828 matched pairs followed the declared fixture permutations. The repository summarizer and an independent rational-arithmetic audit agreed. All nine target medians met 1.25×, and all 9,264 historical medians met 0.95×.

| Read cap | Target cells | Minimum target ratio | Historical cells | Minimum historical ratio | Minimum among PR #262 targets |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 3 | 1.746882× | 3,234 | 0.961219× | 0.985454× |
| 12,378 bytes | 3 | 1.719780× | 3,015 | 0.964084× | 0.990473× |
| 18,558 bytes | 3 | 1.736584× | 3,015 | 0.962384× | 0.984703× |

## Caller-inclusive results

The separate caller pool audited all 83,457 matched pairs. It includes Python file handling, the wrapper call, table identity preparation, and native verification. All nine target medians met 1.25×. Of the 9,264 historical medians, 22 fell below 0.95×. All nine PR #262 targets met 0.95×. This pool contributed nine paired ratios per cell.

| Read cap | Minimum target ratio | Targets below 1.25× | Minimum historical ratio | Historical below 0.95× |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 1.489765× | 0 | 0.931030× | 9 |
| 12,378 bytes | 1.476682× | 0 | 0.928513× | 6 |
| 18,558 bytes | 1.479947× | 0 | 0.938844× | 7 |

The lowest historical caller median was 0.928513× for the 62-bit `compactthirdshortersecond272263-start` fixture at 12,378 bytes. Its native median was 0.969907×.

The native pool SHA-256 is `a95672a0eb22bf0311c21f34240482369dbff8f4472ee3f24dfefbc4bca09428`. The caller pool SHA-256 is `f4ab0a66636cc9c55663b36c8806ee722a014cb482f64fc4a0b18fd1ff60f0c0`. Each digest covers the sorted log names, a NUL byte after each name, and the corresponding file bytes.

The timings cover synthetic certificates and warm files on one host. Wall-clock timings vary by run.

The GitHub Actions budget prevented the hosted screenshot check from starting. [Hosted check annotation](https://github.com/isogeny-labs/isogeny-labs/actions/runs/50284338599/job/155098319394)

## Following checkpoint

One additional row at body offset 243 can resolve a tie among the six four-row witnesses. The first six witnesses remain at offsets 6–9, 20–23, 45–48, 70–73, 96–99, and 110–113. Each witness matches phase 9 and all but one of the rivals {0, 19, 54, 129, 134, 138, 148}. The omitted rivals in order are 148, 129, 54, 138, 19, 134, and 0. Every six-witness subset retains phase 9 and the rival omitted by the unused witness. All seven isolate phase 9. Giving phase 0 the last row changes the joint match to {0, 9}.

The changed-valid and invalid controls modify body row 120. The fixture construction checks that stored witness rows are disjoint after reducing positions modulo 263. The independent affine oracle and exhaustive comparison across all 263 phases check 99 compact geometries and 144 decisions in each of the four cohorts.

```bash
source_dir=research/prime-field-ecdlp-followups
PYTHONPATH=. python3 "$source_dir/compact-retained-tail-row-checkpoint.py"
```

The next objective is to check the tail row with the existing six windows in one retained scan, then compare all 257 rows after a unique different phase is found. Repeat wraparound and historical counter checks. Test nine new native targets and 9,273 historical cells with the same thresholds. Report caller-inclusive timing separately.
