# Warm length-257 replay from a verified stride-263 seed

## Checkpoint

For a 257-row record, the first internal stride-257 comparison would need row 257. The previous study supplies 396 pairs whose 257 present rows and 264-row held records are identical. The two length-258 extensions disagree on row 257. A selection rule using the current body and the same held evidence cannot distinguish these extensions. Preserve the existing short nomination at this boundary.

A verified stride-263 template supplies different evidence. At phase 0, exact replay compares the current 257 rows with the first 257 rows of the retained template. At phase 9 the exact comparison uses seed offsets 9–262 for the first 254 rows and offsets 0–2 for the remaining three. Each row has already passed the arithmetic proof for the same table and field. The existing retained-period loop skips a seed when its period exceeds the current record length.

| Cohort | Prefix construction | Affine result |
| --- | --- | --- |
| Exact | Copy all 257 rows from the verified template at phase 0 or 9 | Accept each record |
| Changed-valid | Replace row 112 with a distinct valid template row | Accept after checking the changed row |
| Invalid | Change the claimed result at row 112 | Reject the compact record |

The independent checks verified each of 288 affine decisions and all 198 compact geometries per cohort. The cohorts cover 18 streams, both placements, three fields, and seeds 133–135. Cold and returning records are identical across cohorts and preserve the complete 264-row stride-263 examples. The two target fixtures add 18 native timing cells and preserve all 9,183 historical cells.

## Reproduce the frozen baseline

From the repository root, select an available CPU for `taskset`.

```bash
git worktree add --detach /tmp/compact-pr253 6f809d52c4cee8d49d284183a7ec8c1ef1231437
PYTHONPATH=. taskset -c 0 python3 research/prime-field-ecdlp-followups/compact-retained-prefix-checkpoint.py \
    --baseline /tmp/compact-pr253/research/prime-field-ecdlp-followups
```

The frozen measurements cover warm-file open, verification, and close with prepared table identity. Each reported time is the median of 45 groups of 48 decisions. Candidate comparisons will share the identity and file in one process.

| Read cap | Stream medians | Minimum (µs) | Median (µs) | Maximum (µs) |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 18 | 17.330 | 17.441 | 17.740 |
| 12,378 bytes | 18 | 17.606 | 17.7575 | 18.082 |
| 18,558 bytes | 18 | 17.377 | 17.569 | 17.826 |

## Acceptance criteria

Only replay a prefix after comparing all 257 present rows to previously arithmetic-verified bytes at a valid phase. A mismatch or missing evidence leaves the existing verifier in control. Preserve the no-overlap nomination, earlier choices, and cold admission. Under UBSan check both retained slots, 24,720 fixed staging bytes, at most one proof attempt per refill, unchanged rejection snapshots, and malformed or partial streams.

Require all 18 target native medians to reach 1.25× and all 9,183 historical medians to reach 0.95×. Measure caller-inclusive timings separately.

## Exact replay condition

For a complete 257-row body and an already verified stride-263 slot, the existing pair search proposes a phase using the slot's saved shift. The comparison checks `min(257, 263 - phase)` rows against the suffix starting at that phase, then compares the remaining rows with the seed's prefix. Both spans must match. No bytes or phase metadata are changed, and this check starts no arithmetic proof. On a mismatch the existing retained-slot attempts and arithmetic fallback continue. Framing completes before this check receives the body. The helper runs only for the 257-row body and 263-row reference.

A target-only pilot covered 18 cells with minimum median 2.240006×. The fixed full-grid measurement excludes these observations.


The focused UBSan run verified 504 file decisions and 2,232 exact partial replays. It exercised changed-valid rows, invalid rows in the first span and at the end of the wrapping span, a cold record without a retained seed, and truncated framing. The probe verified 72 pipe decisions and both retained slots in 144 historical target decisions. The proof probes enforced 24,720 staging bytes, at most one proof attempt per refill, and unchanged rejection snapshots. All 27,549 historical decisions and seven path counters matched frozen PR #253. Complete UBSan sweeps passed at 61, 62, and 63 bits, and all 36 repository tests passed.

On the matched GCC build, `.text` grew from 399,841 to 399,953 bytes, and `.period_tie_text` grew from 4,365 to 4,478 bytes. The historical timings include effects of this layout change.

## Reproduce verification and timing

The study freezes PR #253 at `6f809d52c4cee8d49d284183a7ec8c1ef1231437`. The candidate native source is `cea0d189404a0cfabebc0c9690f2a87bc5318c25`. The matched measurements use GCC 14.2.0 and Python 3.12.14 on an x86-64 Intel Xeon Platinum 8573C host. Three pinned timing workers run during UBSan verification, and a fourth joins when field sweeps finish.

The protocol fixes 24 native passes for 662,472 pairs and three separate caller-inclusive passes for 82,809 pairs. Each pair uses one CPU and one warm file. Native pairs share prepared table identity. The historical pairs summarize 15 groups of 24 decisions. Target pairs summarize 45 groups of 48 decisions. Both modes use alternating four-decision blocks, fixed labeled fixture permutations, and rotating cap order. Cell medians pool the three seeds by fixture, field, and cap. Paired ratios use the lower rounding bound of the baseline time and the upper rounding bound of the candidate time.

```bash
source_dir=research/prime-field-ecdlp-followups
baseline_dir=/tmp/compact-pr253/$source_dir
PYTHONPATH=. python3 "$source_dir/compact-retained-prefix-probes.py" "$baseline_dir" --with-history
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
        "$baseline_dir" "length-257-$mode" "$label" --retained-prefix --long-targets \
        --balanced-blocks "${options[@]}" --cap "${caps[0]}" --cap "${caps[1]}" --cap "${caps[2]}"
done
for cap in 0 12378 18558; do
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" length-257-native/cap"$cap"-{a..x}.log --retained-prefix
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" length-257-caller/cap"$cap"-{X..Z}.log --retained-prefix
done
```

## Native results

All 662,472 matched pairs followed the declared fixture permutations. The repository summarizer and an independent rational-arithmetic audit agreed. All 18 target medians met 1.25×, and all 9,183 historical medians met 0.95×.

| Read cap | Target cells | Minimum target ratio | Historical cells | Minimum historical ratio | Minimum among PR #253 targets |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 6 | 2.539766× | 3,207 | 0.977213× | 0.994137× |
| 12,378 bytes | 6 | 2.489585× | 2,988 | 0.987264× | 0.991515× |
| 18,558 bytes | 6 | 2.517460× | 2,988 | 0.986156× | 0.995640× |

## Caller-inclusive results

The separate caller pool audited all 82,809 matched pairs. It includes Python file handling, the wrapper call, table identity preparation, and native verification. 0 of 18 target medians fell below 1.25×, and 16 of 9,183 historical medians fell below 0.95×, including 0 PR #253 targets. This pool contributed nine paired ratios per cell.

| Read cap | Minimum target ratio | Targets below 1.25× | Minimum historical ratio | Historical below 0.95× |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 1.823861× | 0 | 0.931186× | 5 |
| 12,378 bytes | 1.840536× | 0 | 0.934048× | 5 |
| 18,558 bytes | 1.793892× | 0 | 0.924294× | 6 |

The native pool SHA-256 is `526a604312235d9d1524960343f0919ae111a106c95301f1b92c2717478b269e`. The caller pool SHA-256 is `4babc73c5d477b56471422c8798c39404d81f0045524ae106b7e8ba37faaf381`. Each digest covers the sorted log names, a NUL byte after each name, and the corresponding file bytes.

The timings cover synthetic certificates and warm files on one host. Wall-clock timings vary by run.
The GitHub Actions budget prevented the hosted screenshot check from starting. [Hosted check annotation](https://github.com/isogeny-labs/isogeny-labs/actions/runs/50138554911/job/154604601751)

The execution environment interrupted collection. The restart audited and retained 50 complete cap runs, archived four partial logs, and reran the interrupted runs with the same revision, label, and fixture order. The audited pools contain only complete runs.

## Following checkpoint

Two disjoint leading pairs can both match at more than one phase of a retained seed. Copying seed rows 0–3 to offsets 9–12 gives such a tie while preserving the 264-row cold stride-263 witness. A length-257 body at phase 9 then matches those pairs at both 0 and 9. On the checked fixtures only phase 9 agrees on all rows. The pair search can return phase 0, in which case the full check fails and arithmetic still verifies the body.

The independent affine oracle checked 99 such prefixes in nine streams across three fields and three seeds. Exhaustive 263-phase comparisons found one complete match in every prefix. A following study can test a bounded second-phase search guided by a later disjoint pair, then require exact equality over all 257 rows. The changed-valid control replaces row 112 and has no full matching phase. The multiple-match control equates seed offsets `i` and `(i + 9) mod 263` for all `0 ≤ i < 257`. The resulting graph has six components, which receive six distinct affine-valid rows. Exhaustive comparison admits phases 0 and 9. Each control contributes 99 affine-valid prefixes. Together the three cohorts exercise empty, singleton, and two-element full-phase sets while retaining the existing rejection and framing requirements.
