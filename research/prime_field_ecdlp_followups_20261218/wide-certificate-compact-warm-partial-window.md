# Warm length-260 compact certificates

The length-260 record has three stride-257 comparisons, at offsets 0–2. They are the three visible rows of the offset-0 window. The two visible offset-1 rows are offsets 1 and 2. Both windows are shorter than four rows. The first prefix and stride-263 overlap are empty. The 128-row short seed spans offsets 132–259, ending at the last row. The 264-row cold and returning records establish and revisit either held stride.

| Cohort | Compact construction | Stride-257 differences | Stride-128 proof |
| --- | --- | --- | --- |
| Target | Switch positions 0, 1, 10, 11, 257, and 258 | None | Complete and over budget |
| Offset-0 control | Omit switch 257 | Offset 0 | Complete and over budget |
| Short-proof control | Repeat an affine-valid 128-row seed with equal first seven rows | None | Complete and within budget |

All three cohorts preserve both visible offset-1 matches. Independent affine replay accepted 576 records and checked 396 compact geometries per cohort across 36 streams, both held strides and placements, three fields, and seeds 133–135. Frozen PR #250 nominated stride 128 on all 1,188 compact records. The timing grid adds 36 target cells and preserves all 9,075 historical cells.

## Reproduce the checkpoint

From the repository root, use an available CPU in place of CPU 0 if needed.

```bash
git worktree add --detach /tmp/compact-pr250 c10f1e01b242713b865cb0c3e3618dadd9cc2ed6
PYTHONPATH=. taskset -c 0 python3 research/prime-field-ecdlp-followups/compact-warm-partial-window-checkpoint.py \
    --baseline /tmp/compact-pr250/research/prime-field-ecdlp-followups
```

The frozen baseline records 108 native stream medians. Each covers 45 groups of 48 warm-file open, verification, and close decisions using prepared table identity. The matched run will compare the candidate and frozen reader in the same process with shared prepared identity.

| Read cap | Stream medians | Minimum (µs) | Median (µs) | Maximum (µs) |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 36 | 13.186 | 14.0815 | 20.027 |
| 12,378 bytes | 36 | 14.395 | 15.2685 | 16.623 |
| 18,558 bytes | 36 | 13.090 | 13.8805 | 14.739 |

## Acceptance criteria

Require a verified held stride, all three visible stride-257 comparisons, and a complete over-budget stride-128 proof. At length 259 the short seed lacks its final row. Preserve the existing choice for incomplete evidence, both controls, and failed arithmetic. Preserve the prior cold rules. Under UBSan check both retained slots, 24,720 fixed staging bytes, at most one proof attempt per refill, unchanged rejection snapshots, and malformed and partial streams.

Each of the 36 native target medians must reach at least 1.25× its frozen baseline. Each of the 9,075 historical medians must reach at least 0.95×. Report caller-inclusive timings separately.

## Selector and exact verification

The warm length-260 selector requires the stride-128 nomination and compares all three stride-257 rows byte for byte. The offset-1 rows are the last two comparisons in that same byte range. The rotated short proof reads the complete seed at offsets 132–259. At length 259 that range lacks its last row, so the warm selector keeps the short choice. If length 260 has an exact three-row overlap and the short proof exceeds its budget, the selector passes an empty change list to the existing stride-257 arithmetic proof. The reader installs the warm slot after that proof succeeds.

UBSan checked 396 target nominations and 396 retained stride-128 nominations in each independent control. The probes covered 108 focused controls, including the length-259 missing-seed cases, plus 1,872 file decisions and 72 pipe decisions. Both slots replayed in 144 target decisions. Across 288 malformed cases, failed proofs preserved the unread bytes, retained seeds, and metadata. The probe enforced the 24,720-byte staging size and the limit of one proof attempt per refill.

Cold probes checked 576 decisions at each length from 260 through 263, with zero long-proof attempts. The length-264 bootstrap checks passed 288 stride-257 decisions and 216 stride-263 decisions. The length-261 study retained 396 target and 72 individual control nominations. Its 36 former length-260 controls now meet the warm target. All 27,225 historical decisions and seven path counters matched frozen PR #250. Full UBSan arithmetic sweeps passed at 61, 62, and 63 bits, and all 36 repository tests passed.

## Reproduce verification and timing

The matched run freezes PR #250 at `c10f1e01b242713b865cb0c3e3618dadd9cc2ed6` and candidate source at `ea9b21682954b0a0515016e1d5b9dbc07eefc860`. It uses GCC 14.2.0 and Python 3.12.14 on an x86-64 Intel Xeon Platinum 8573C host. Three pinned timing workers run during the UBSan sweeps, and a fourth joins when verification completes.

Fifteen native passes contribute 409,995 matched pairs. Three caller-inclusive passes contribute 81,999. Each pair uses one CPU and one warm file. Native pairs share prepared table identity. The historical pairs summarize 15 groups of 24 decisions, and target pairs summarize 45 groups of 48 decisions. Both use alternating four-decision blocks, fixed labeled fixture permutations, and rotating cap order. Cell medians pool the three seeds by fixture, field, and cap. Paired ratios use the lower rounding bound of the baseline time and the upper rounding bound of the candidate time.

An ELF section comparison of the matched GCC readers found two changed bytes in the 399,857-byte `.text` section. They are the two immediates in the same instruction pair that widens the warm row-count range from 261–275 to 260–275. The `.period_tie_text` section matched byte for byte. This check describes the binaries used on this host.

```bash
source_dir=research/prime-field-ecdlp-followups
baseline_dir=/tmp/compact-pr250/$source_dir
PYTHONPATH=. python3 "$source_dir/compact-warm-partial-window-probes.py" "$baseline_dir" --with-history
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
        "$baseline_dir" "length-260-$mode" "$label" --warm-partial-window --long-targets \
        --balanced-blocks "${options[@]}" --cap "${caps[0]}" --cap "${caps[1]}" --cap "${caps[2]}"
done
for cap in 0 12378 18558; do
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" length-260-native/cap"$cap"-{a..o}.log --warm-partial-window
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" length-260-caller/cap"$cap"-{x..z}.log --warm-partial-window
done
```

## Native results

All 409,995 matched pairs followed the declared fixture permutations. The repository summarizer and an independent rational-arithmetic audit agreed. All 36 target medians met 1.25×, and all 9,075 historical medians met 0.95×.

| Read cap | Target cells | Minimum target ratio | Historical cells | Minimum historical ratio | Minimum among PR #250 targets |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 12 | 1.518343× | 3,171 | 0.961759× | 0.991859× |
| 12,378 bytes | 12 | 1.679744× | 2,952 | 0.967590× | 0.986827× |
| 18,558 bytes | 12 | 1.522003× | 2,952 | 0.963437× | 0.982295× |

## Caller-inclusive results

The separate caller pool audited all 81,999 matched pairs. It includes Python file handling, the wrapper call, table identity preparation, and native verification. One of 36 target medians fell below 1.25×, and 296 of 9,075 historical medians fell below 0.95×. All PR #250 target medians met 0.95×. This pool contributed nine paired ratios per cell.

| Read cap | Minimum target ratio | Targets below 1.25× | Minimum historical ratio | Historical below 0.95× |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 1.234579× | 1 | 0.862744× | 120 |
| 12,378 bytes | 1.307243× | 0 | 0.904940× | 76 |
| 18,558 bytes | 1.250178× | 0 | 0.911875× | 100 |

The native pool SHA-256 is `470852a1e57f70f28e15d93f48545da43fa00cfa8a593e96bc9497cdf341c869`. The caller pool SHA-256 is `0f5981b0a8adac6b6abfc39d16729617403332bcf5dee125276b13a690eb0957`. Each digest covers the sorted log names, a NUL byte after each name, and the corresponding file bytes.

The timings cover synthetic certificates and warm files on one host. Wall-clock timings vary by run.
The GitHub Actions budget prevented the hosted screenshot check from starting. [Hosted check annotation](https://github.com/isogeny-labs/isogeny-labs/actions/runs/50065930475/job/154348529625)

## Following checkpoint

At length 259 the stride-257 overlap consists of two visible offset-0 rows. Offset 1 has one visible row, which is already covered by the second comparison. The first prefix and stride-263 overlap are empty. The usual short seed at offsets 132–259 has 127 rows available. Moving its start one row earlier to offset 131 supplies a complete 128-row seed through offset 258. Its row prediction for record offset `i` uses index `(i − 131) mod 128` in that seed.

The target switches positions 0, 1, 10, 11, 257, and 258. The missing-witness control omits switch 257 and changes only overlap offset 0. The within-budget control repeats an affine-valid 128-row seed whose first seven rows are equal and preserves both stride-257 comparisons. All three cohorts retain the 264-row records that establish and revisit the held stride.

Independent affine replay accepted 576 records and checked 396 compact geometries per cohort. The shifted seed exceeded its budget on the target and missing-witness control and stayed within budget on the short-proof control. The current selector chose stride 128 on all 1,188 compact records. The next study can measure 36 native targets and 9,111 historical cells.
