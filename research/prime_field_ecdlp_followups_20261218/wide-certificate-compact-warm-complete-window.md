# Warm length-261 compact certificates

The four-row stride-257 offset-0 window spans the entire overlap at offsets 0–3. The offset-1 window has three visible rows at offsets 1–3. The first-prefix window starts at offset 4 and is empty. Stride 263 has zero aligned comparisons. The fixtures retain the 264-row cold and returning records from PR #249 so either held stride can be established through the existing proof.

| Cohort | Compact construction | Stride-257 differences | Stride-128 proof |
| --- | --- | --- | --- |
| Target | Switch positions 0, 1, 10, 11, 257, and 258 | None | Complete and over budget |
| Offset-0 control | Omit switch 257 | Offset 0 | Complete and over budget |
| Short-proof control | Repeat an affine-valid 128-row seed with equal first seven rows | None | Complete and within budget |

All three cohorts preserve the visible offset-1 matches. In the short-proof control, repeating the seed makes stride 257 compare each of the first four rows with its next neighbor in that seed. The equal leading rows satisfy all four comparisons.

Independent affine replay accepted 576 records and checked 396 compact geometries per cohort across 36 streams, both held strides and placements, three fields, and seeds 133–135. Frozen PR #249 nominated stride 128 on all 1,188 compact records. The timing grid adds 36 target cells and preserves all 9,039 historical cells.

## Reproduce the checkpoint

From the repository root, use an available CPU in place of CPU 0 if needed.

```bash
git worktree add --detach /tmp/compact-pr249 4a4085df0fcd3d37909aff01941faf72d43a9129
PYTHONPATH=. taskset -c 0 python3 research/prime-field-ecdlp-followups/compact-warm-complete-window-checkpoint.py \
    --baseline /tmp/compact-pr249/research/prime-field-ecdlp-followups
```

The frozen reader records 108 native stream medians. Each covers 45 groups of 48 warm-file open, verification, and close decisions using a prepared table identity. The matched run will compare the candidate and frozen reader in the same process with shared prepared identity.

| Read cap | Stream medians | Minimum (µs) | Median (µs) | Maximum (µs) |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 36 | 12.968 | 14.5985 | 16.466 |
| 12,378 bytes | 36 | 14.367 | 16.1215 | 29.059 |
| 18,558 bytes | 36 | 12.996 | 14.6640 | 21.716 |

## Acceptance criteria

The warm selector requires the verified held stride, a complete offset-0 match, and a complete over-budget stride-128 proof. Exact arithmetic must succeed before the new slot is installed. Preserve both control nominations, the prior cold rules, and the stride-128 choice for missing or incomplete evidence. Under UBSan check both retained slots, 24,720 fixed staging bytes, at most one proof attempt per refill, unchanged rejection snapshots, and malformed and partial streams.

Each of the 36 native target medians must reach at least 1.25× its frozen baseline. Each of the 9,039 historical medians must reach at least 0.95×. Report caller-inclusive timings separately.

## Selector and exact verification

The length-261 warm selector requires the stride-128 nomination and compares all four stride-257 rows byte for byte. That window is the entire overlap. The three visible rows at offset 1 contribute the same comparisons already covered at offsets 1–3. The complete short seed covers offsets 132–259. A short proof within budget keeps its nomination. An over-budget short proof and an exact four-row overlap supply an empty change list to the existing stride-257 arithmetic proof. The reader installs the warm slot after that proof succeeds.

UBSan checked 396 target nominations and 396 retained stride-128 nominations in each independent control. The probes covered 108 individual controls, 1,872 file decisions, 72 pipe decisions, and 144 target decisions that replayed both retained slots. Across 288 malformed decisions, failed proofs preserved the unread bytes, both retained seeds, and metadata. The probe enforced 24,720 staging bytes and at most one proof attempt per refill. All 36 repository tests passed.

The cold probes checked 576 decisions at each of lengths 261, 262, and 263. They attempted zero long proofs. The 264-row bootstrap checks passed 288 stride-257 decisions and 216 stride-263 decisions. The length-262 study retained all 396 target nominations and 108 individual control nominations. Its 36 former length-261 controls now meet the warm target. All 27,117 historical decisions and seven path counters matched frozen PR #249. Full UBSan arithmetic sweeps passed at 61, 62, and 63 bits.

## Reproduce verification and timing

The matched run freezes PR #249 at `4a4085df0fcd3d37909aff01941faf72d43a9129` and candidate source at `2d16d185ab7ab89c283574c622c39e21ddd67d7b`. It uses GCC 14.2.0 and Python 3.12.14 on an x86-64 Intel Xeon Platinum 8573C host. Three pinned timing workers run during the UBSan sweeps, and a fourth joins when verification completes.

Fifteen native passes contribute 408,375 matched pairs. Three caller-inclusive passes contribute 81,675. Each pair uses a single CPU and warm file. Native pairs share prepared table identity. The historical pairs summarize 15 groups of 24 decisions and the target pairs summarize 45 groups of 48 decisions. Both use alternating four-decision blocks, fixed labeled fixture permutations, and rotating cap order. Cell medians pool the three seeds by fixture, field, and cap. Paired ratios use the lower rounding bound of the baseline time and the upper rounding bound of the candidate time.

```bash
source_dir=research/prime-field-ecdlp-followups
baseline_dir=/tmp/compact-pr249/$source_dir
PYTHONPATH=. python3 "$source_dir/compact-warm-complete-window-probes.py" "$baseline_dir" --with-history
PYTHONPATH=. python3 "$source_dir/wide-certificate-streaming.py" --sanitize --checks-only --read-ahead
python3 -m unittest discover -s tests -q
for label in {a..o} {x..z}; do
    mode=native
    first=a
    options=(--native-blocks)
    if [[ $label =~ [xyz] ]]; then
        mode=caller
        first=x
        options=()
    fi
    case $(( ($(printf '%d' "'$label") - $(printf '%d' "'$first")) % 3 )) in
        0) caps=(0 12378 18558) ;;
        1) caps=(12378 18558 0) ;;
        2) caps=(18558 0 12378) ;;
    esac
    PYTHONPATH=. taskset -c 0 python3 "$source_dir/compact-third-anchor-timing.py" collect \
        "$baseline_dir" "length-261-$mode" "$label" --warm-complete-window --long-targets \
        --balanced-blocks "${options[@]}" --cap "${caps[0]}" --cap "${caps[1]}" --cap "${caps[2]}"
done
for cap in 0 12378 18558; do
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" length-261-native/cap"$cap"-{a..o}.log --warm-complete-window
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" length-261-caller/cap"$cap"-{x..z}.log --warm-complete-window
done
```

## Native results

All 408,375 matched pairs followed the declared fixture permutations. The repository summarizer and an independent rational-arithmetic audit agreed. All 36 target medians met 1.25×, and all 9,039 historical medians met 0.95×.

| Read cap | Target cells | Minimum target ratio | Historical cells | Minimum historical ratio | Minimum among PR #249 targets |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 12 | 1.521575× | 3,159 | 0.964628× | 0.995100× |
| 12,378 bytes | 12 | 1.686659× | 2,940 | 0.973000× | 0.989569× |
| 18,558 bytes | 12 | 1.522260× | 2,940 | 0.973432× | 0.988494× |

## Caller-inclusive results

The separate caller pool audited all 81,675 matched pairs. It includes Python file handling, the wrapper call, table identity preparation, and native verification. All 36 target medians met 1.25×. Eighty-five historical medians fell below 0.95×, including one PR #249 target at the 18,558-byte cap. This pool contributed nine paired ratios per cell.

| Read cap | Minimum target ratio | Targets below 1.25× | Minimum historical ratio | Historical below 0.95× |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 1.294201× | 0 | 0.936817× | 7 |
| 12,378 bytes | 1.361499× | 0 | 0.914673× | 30 |
| 18,558 bytes | 1.291032× | 0 | 0.927195× | 48 |

The native pool SHA-256 is `0c47d7515fe040b6a06ef231f53b20a3ae700165578494e15a34277de9b96b7d`. The caller pool SHA-256 is `10922420b4444bee14837928b0e46c4c918bea54f477b4b637ece72914b8e6a3`. Each digest covers the sorted log names, a NUL byte after each name, and the corresponding file bytes.

The timings cover synthetic certificates and warm files on one host. Wall-clock timings vary by run.
The GitHub Actions budget prevented the hosted screenshot check from starting. [Hosted check annotation](https://github.com/isogeny-labs/isogeny-labs/actions/runs/50047673007/job/154285814670)

## Following checkpoint

At length 260 the stride-257 offset-0 window has three visible rows, which span the entire overlap. The only visible offset-1 rows are offsets 1 and 2. The first prefix and stride-263 overlap are empty. The complete stride-128 seed fills offsets 132–259 and ends at the final row of the record.

The target switches positions 0, 1, 10, 11, 257, and 258. Omitting switch 257 changes only overlap offset 0 and preserves both visible offset-1 rows. The in-budget control repeats an affine-valid stride-128 seed with its first seven rows equal and preserves all three stride-257 comparisons. Every cohort retains the 264-row records used to establish and revisit either held stride.

Independent affine replay accepted 576 records in each of the three 36-stream cohorts, and each cohort supplied 396 compact records with the declared geometry. The current selector chose stride 128 on all 1,188 compact records. The next study can measure 36 native targets and 9,075 historical cells.
