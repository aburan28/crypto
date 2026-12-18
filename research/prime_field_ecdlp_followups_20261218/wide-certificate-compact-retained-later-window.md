# Resolving a later-pair tie in warm length-257 replay

## Checkpoint

Start with the verified stride-263 seeds from PR #255. Copy seed rows 6 and 7 to offsets 15 and 16. The 257-row body begins at phase 9 and keeps both the leading four rows and the later pair at offsets 6 and 7 equal at phases 0 and 9. The third row of the later window distinguishes the two phases. For the ambiguity control, also copy seed row 8 to offset 17. The three-row window then ties, while the complete body still agrees only at phase 9.

The changed-valid and invalid cohorts each change body row 112, away from any witness row. The changed-valid case uses a different row that satisfies the affine relation. The invalid case changes the result while retaining the pair of inputs. The held 264-row records retain their stride-263 witness.

| Cohort | Phases matching rows 6–8 | Phases matching all 257 rows | Affine decision for compact records |
| --- | --- | --- | --- |
| Exact | {9} | {9} | Accept |
| Changed-valid | {9} | Empty | Accept |
| Ambiguous window | {0, 9} | {9} | Accept |
| Invalid arithmetic | {9} | Empty | Reject |

The affine oracle and exhaustive comparisons over all 263 phases checked 144 decisions and 99 compact geometries per cohort across three fields and seeds 133–135. All earlier timing grids remain identical. The extended grid adds nine targets and preserves 9,210 historical cells.

## Reproduce the frozen baseline

Use an available CPU for `taskset`.

```bash
git worktree add --detach /tmp/compact-pr255 fbcc76584cd58f00dd4879fba122d30bfadf3f9d
source_dir=research/prime-field-ecdlp-followups
PYTHONPATH=. taskset -c 0 python3 "$source_dir/compact-retained-later-window-checkpoint.py" \
    --baseline "/tmp/compact-pr255/$source_dir"
```

Each native baseline observation is the median of 45 groups of 48 warm-file open, verification, and close decisions with prepared table identity. The matched comparison will use the same identity and file for the baseline and candidate.

The UBSan build of frozen PR #255 matched all 144 file decisions across four read caps. It attempted the later-pair path on all 11 compact bodies in each valid stream, and on the first compact body in each invalid stream. It recorded zero retained-prefix replays for these cohorts.

| Read cap | Stream medians | Minimum (µs) | Median (µs) | Maximum (µs) |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 9 | 18.814 | 19.566 | 21.747 |
| 12,378 bytes | 9 | 18.682 | 19.570 | 22.214 |
| 18,558 bytes | 9 | 17.921 | 19.839 | 20.526 |

## Exact replay condition

After the initial candidate fails a full comparison, the verifier checks whether the three-row window at body offsets 6–8 also matches that phase. If it does, a different phase cannot be the unique witness. Otherwise the verifier scans retained offsets once. The first-row word is a filter, after which all three rows must compare equal. A second match cancels the nomination. A unique match can trigger one alternative full comparison against that retained seed.

At phase 9 the full comparison covers 254 rows before the retained period wraps and three rows after the wrap. Every replayed row equals an already verified row under the same prepared table identity. The verifier can fall through to arithmetic for missing or ambiguous evidence, incomplete framing, and any complete mismatch. The prefix path reads the retained seed and metadata without modifying either.

The target-only pilot had a minimum native median of 1.694505× across nine cells. The matched timing pools exclude the pilot.

## UBSan controls

The 288 focused file decisions exercised 1,980 later-window attempts, 1,584 full alternative comparisons, and 1,116 replays. The ambiguous controls triggered no alternative comparison. The changed-valid and invalid controls triggered the comparison and fell through to arithmetic. Direct checks exercised all 263 window offsets, including the two wrapped windows, missing evidence, and a second matching phase distinct from the failed phase.

All 36 pipe decisions matched expectations. The stride-128 choice at the in-record boundary agreed across 396 byte-identical prefixes with different continuations. Another 144 historical target decisions replayed both retained slots. The focused PR #255 controls preserved 1,584 retry attempts and 1,116 successful replays. The proof probes enforce 24,720 staging bytes, at most one refresh proof attempt per refill, and unchanged rejection snapshots.

The matched GCC builds grew `.text` from 400,049 to 400,129 bytes and `.period_tie_text` from 4,475 to 4,619 bytes. The full historical timing grid measures the candidate with this layout.

All 27,630 historical decisions and 13 path counters matched frozen PR #255. Complete UBSan sweeps passed at 61, 62, and 63 bits. All 36 repository tests passed.

## Reproduce verification and timing

The study freezes PR #255 at `fbcc76584cd58f00dd4879fba122d30bfadf3f9d`. The candidate native source is `b131541465be8d7b58790dc32bdb0d5d65c55b49`. The matched measurements use GCC 14.2.0 and Python 3.12.14 on an x86-64 Intel Xeon Platinum 8573C host. Three pinned timing workers run during UBSan verification, and a fourth joins when field sweeps finish.

The protocol fixes 24 native passes for 663,768 pairs and three separate caller-inclusive passes for 82,971 pairs. Each pair uses one CPU and one warm file. Native pairs share prepared table identity. The historical pairs summarize 15 groups of 24 decisions. Target pairs summarize 45 groups of 48 decisions. Both modes use alternating four-decision blocks, fixed labeled fixture permutations, and rotating cap order. Cell medians pool the three seeds by fixture, field, and cap. Paired ratios use the lower rounding bound of the baseline time and the upper rounding bound of the candidate time.

The independent audit seeded a Python `Random` with `256000 + 31 * ord(label) + cap`, shuffled the width-major `(bits, seed)` pairs, then shuffled the worklist for each pair using the same generator. It recomputed each ratio as the rational number `(2 * B - 1) / (2 * C + 1)`, where `B` and `C` are the printed times in nanoseconds.

After an executor restart, 58 complete cap logs passed a fresh permutation check and stayed in the pools. The other 23 cap runs restarted in full with their original caps and fixture order. Four partial logs were excluded.

```bash
source_dir=research/prime-field-ecdlp-followups
baseline_dir=/tmp/compact-pr255/$source_dir
PYTHONPATH=. python3 "$source_dir/compact-retained-later-window-probes.py" "$baseline_dir" --with-history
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
        "$baseline_dir" "later-window-$mode" "$label" --retained-later-window --long-targets \
        --balanced-blocks "${options[@]}" --cap "${caps[0]}" --cap "${caps[1]}" --cap "${caps[2]}"
done
for cap in 0 12378 18558; do
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" later-window-native/cap"$cap"-{a..x}.log --retained-later-window
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" later-window-caller/cap"$cap"-{X..Z}.log --retained-later-window
done
```

## Native results

All 663,768 matched pairs followed the declared fixture permutations. The repository summarizer and an independent rational-arithmetic audit agreed. All nine target medians met 1.25×, and all 9,210 historical medians met 0.95×.

| Read cap | Target cells | Minimum target ratio | Historical cells | Minimum historical ratio | Minimum among PR #255 targets |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 3 | 2.057212× | 3,216 | 0.967188× | 0.990522× |
| 12,378 bytes | 3 | 2.047365× | 2,997 | 0.973598× | 0.996375× |
| 18,558 bytes | 3 | 2.053736× | 2,997 | 0.980761× | 0.986504× |

## Caller-inclusive results

The separate caller pool audited all 82,971 matched pairs. It includes Python file handling, the wrapper call, table identity preparation, and native verification. All nine target medians cleared 1.25×. Twenty-six of 9,210 historical medians fell below 0.95×. All PR #255 targets cleared the historical threshold. This pool contributed nine paired ratios per cell.

| Read cap | Minimum target ratio | Targets below 1.25× | Minimum historical ratio | Historical below 0.95× |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 1.619455× | 0 | 0.928005× | 13 |
| 12,378 bytes | 1.603840× | 0 | 0.931172× | 9 |
| 18,558 bytes | 1.646850× | 0 | 0.931732× | 4 |

The native pool SHA-256 is `22fbeb3a5b25fca48685aa73c98fc411a4570ec9f45dbaa445c391d18a860650`. The caller pool SHA-256 is `21eeeb36021c7133b1c743210f8bc86fd69682412185f06c76b2026a333abe9d`. Each digest covers the sorted log names, a NUL byte after each name, and the corresponding file bytes.

The timings cover synthetic certificates and warm files on one host. Wall-clock timings vary by run.
The GitHub Actions budget prevented the hosted screenshot check from starting. [Hosted check annotation](https://github.com/isogeny-labs/isogeny-labs/actions/runs/50200277807/job/154819607613)

## Following checkpoint

When offsets 6–8 tie, body row 9 may still distinguish the phases. In the ambiguous-window cohort, the four-row comparison at offsets 6–9 uniquely identifies phase 9 across all 99 exact prefixes. Another 99 changed-valid prefixes keep that four-row match and fail full equality. The affine oracle accepts both cohorts, and exhaustive enumeration checks all 263 rotations. This gives a bounded next comparison to test while preserving the same complete 257-row acceptance condition.
