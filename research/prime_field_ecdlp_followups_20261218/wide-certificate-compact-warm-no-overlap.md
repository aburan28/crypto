# Warm length-263 compact certificates

The compact length-263 record has six stride-257 comparisons and zero stride-263 comparisons. A full stride-257 offset-0 match covers offsets 0–3. The two visible rows of the offset-4 first prefix cover offsets 4–5. Together they force zero aligned stride-257 changes. The offset-1 match is also complete. Both second windows are empty. The cold and returning records retain 264 rows so the held stride can be established through the existing length-264 proof.

All three cohorts have a complete stride-128 proof whose aligned changes exceed the budget of two. The switches below exchange two valid affine rows in the compact record. Offsets are zero-based.

| Cohort | Switched positions | Stride-257 differences | Offset-0 window | Offset-1 window | Visible first-prefix rows |
| --- | --- | --- | --- | --- | --- |
| Target | 0, 1, 10, 11, 257, 258 | None | Match | Match | Both match |
| Offset-0 control | 0, 1, 10, 11, 258 | 0 | Differs | Match | Both match |
| First-prefix control | 0, 1, 10, 11, 257, 258, 262 | 5 | Match | Match | One differs |

Independent affine replay accepted 576 records per cohort. The geometry check covered 396 compact records per cohort across 36 streams, two held strides, two placements, three fields, and seeds 133–135. The frozen PR #247 selector nominated stride 128 on all 1,188 compact records with the corresponding held stride. The warm length-263 grid adds 36 target cells and preserves all 8,967 historical cells.

The selector compares the six consecutive stride-257 rows byte for byte. That one comparison checks the complete offset-0 and offset-1 windows and the two visible first-prefix rows. For a nominated short stride `s`, the warm call requires `2s + 4 ≤ 263`, so the seed at offset `s + 4` is complete. In the fixtures, `s = 128` and the seed covers offsets 132–259. A short proof within budget keeps the short nomination. With the short proof over budget and all six long rows matching, the selector supplies an empty change list to the exact stride-257 arithmetic proof. The reader installs the new slot only after that proof succeeds. The cold path still requires at least 264 rows for the one-row stride-263 witness.

## Reproduce the checkpoint

From the repository root, use an available CPU in place of CPU 0 if needed.

```bash
git worktree add --detach /tmp/compact-pr247 11f43039ca6d5b84287dc93eb3d607ff015e7496
PYTHONPATH=. taskset -c 0 python3 research/prime-field-ecdlp-followups/compact-warm-no-overlap-checkpoint.py \
    --baseline /tmp/compact-pr247/research/prime-field-ecdlp-followups
```

The frozen reader baseline times full warm-file open, verification, and close with a prepared table identity. It records 108 stream medians from 45 groups of 48 verifications for each field, seed, placement, held stride, and cap. These single-reader observations document the starting point. The acceptance run will compare paired measurements from the same process and prepared identity.

| Read cap | Stream medians | Minimum (µs) | Median (µs) | Maximum (µs) |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 36 | 12.777 | 13.088 | 14.320 |
| 12,378 bytes | 36 | 14.352 | 14.816 | 16.515 |
| 18,558 bytes | 36 | 12.776 | 13.301 | 16.164 |

## Acceptance criteria

The warm path must choose stride 257 only when the held period is already available and the exact compact and over-budget short proofs succeed. Both controls, incomplete proof, and failed arithmetic must retain the prior choice. Cold stride-263 admission still requires the existing observed overlap. The sanitizer run must verify both retained slots, the 24,720-byte staging limit, at most one proof attempt per refill, unchanged rejection snapshots, and malformed and partial streams.

Each of the 36 target native medians must be at least 1.25× its frozen baseline. Each of the 8,967 historical medians must be at least 0.95×. Report caller-inclusive timings separately.

## Reproduce verification and timing

The matched runs use frozen PR #247 and candidate source `f58969a906e6d37852470af8f4d6ddcf714dbd95`. They use GCC 14.2.0 and Python 3.12.14 on an x86-64 Intel Xeon Platinum 8573C host. Each pass uses an available CPU, a fixed fixture permutation, balanced four-decision blocks, and a rotated cap order. Each historical pair summarizes 15 groups of 24 decisions. Each target pair summarizes 45 groups of 48 decisions. Pool the three seeds by field, fixture, and cap. Each conservative ratio uses the lower edge of the rounded baseline and the upper edge of the rounded candidate. A preliminary pool was discarded in full after the host showed sustained CPU quota throttling. Three pinned workers collected the timed pool during verification. A fourth worker joined after the UBSan sweeps finished. The handoff retained every complete cap after validating its fixture order and restarted three interrupted caps with the original permutations.

```bash
source_dir=research/prime-field-ecdlp-followups
baseline_dir=/tmp/compact-pr247/$source_dir
PYTHONPATH=. python3 "$source_dir/compact-warm-no-overlap-probes.py" "$baseline_dir" --with-history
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
        "$baseline_dir" "length-263-$mode" "$label" --warm-no-overlap --long-targets \
        --balanced-blocks "${options[@]}" --cap "${caps[0]}" --cap "${caps[1]}" --cap "${caps[2]}"
done
for cap in 0 12378 18558; do
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" length-263-native/cap"$cap"-{a..o}.log --warm-no-overlap
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" length-263-caller/cap"$cap"-{x..z}.log --warm-no-overlap
done
```

## Exact verification

UBSan confirmed 396 target nominations of stride 257 and 396 retained stride-128 nominations in each independent control. The probe suite checked 180 individual controls, 2,160 file decisions, and 72 pipe decisions. Both retained slots replayed in 144 target decisions. In 288 malformed decisions, the failed proof left the unread bytes, both retained seeds, and metadata unchanged. Every instrumented proof used at most one attempt per refill and kept staging at 24,720 bytes.

On the length-263 cold path, 576 valid and malformed decisions attempted no long proof. The preceding length retained its 396 target nominations and 180 individual control nominations. Its 36 provisional length-263 controls now meet the warm target. The reader also passed the existing 288 cold stride-257 decisions and 216 cold stride-263 decisions. All 26,901 historical stream decisions and seven path counters matched frozen PR #247 across the three native timing caps. The full UBSan arithmetic sweeps passed at 61, 62, and 63 bits, and all 36 repository tests passed.

## Native results

All 405,135 matched pairs followed the declared fixture permutations. The repository summarizer and an independent rational-arithmetic audit agreed. All 36 target medians met 1.25×, and all 8,967 historical medians met 0.95×.

| Read cap | Target cells | Minimum target ratio | Historical cells | Minimum historical ratio | Minimum among PR #247 targets |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 12 | 1.537348× | 3,135 | 0.982908× | 0.989580× |
| 12,378 bytes | 12 | 1.682287× | 2,916 | 0.984201× | 0.992155× |
| 18,558 bytes | 12 | 1.532109× | 2,916 | 0.976208× | 0.992197× |

## Caller-inclusive results

The separate caller pool audited all 81,027 matched pairs. It includes Python file handling, the wrapper call, table identity preparation, and native verification. Three target medians fell below 1.25×, and 21 historical medians fell below 0.95×. All 12 PR #247 target medians at each cap met 0.95×. This pool contributed nine paired ratios per cell.

| Read cap | Minimum target ratio | Targets below 1.25× | Minimum historical ratio | Historical below 0.95× |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 1.236583× | 3 | 0.938085× | 4 |
| 12,378 bytes | 1.331549× | 0 | 0.935639× | 7 |
| 18,558 bytes | 1.250093× | 0 | 0.932973× | 10 |

The native pool SHA-256 is `e70097e60facc20e2591de4ec12268acae86cbf4b7e08d432287fba54f3d2676`. The caller pool SHA-256 is `e0ae251238a3f06ccbb0716b4ab40b789f8b098ff7390881e470ecdfb82b0d56`. Each digest covers the sorted log names, a NUL byte after each name, and the corresponding file bytes.

The timings cover synthetic certificates and warm files on one host. Wall-clock timings vary by run.
The GitHub Actions budget prevented the hosted screenshot check from starting. [Hosted check annotation](https://github.com/isogeny-labs/isogeny-labs/actions/runs/50018207009/job/154184638824)

## Following checkpoint

At length 262 the stride-257 overlap has five rows. The offset-0 window covers offsets 0–3 and the offset-1 window covers offsets 1–4. The one visible first-prefix row is already covered by offset 1. The stride-263 overlap is empty. Keep the cold and returning records at 264 so the held stride is established before testing the compact record.

The target switches positions 0, 1, 10, 11, 257, and 258. The offset-0 control omits switch 257 and disagrees only at offset 0. This preserves the offset-1 window and the visible first-prefix row. The final overlap control adds switch 261 to the target and disagrees only at offset 4. This preserves the offset-0 window and loses both the offset-1 match and the visible first-prefix match. At this length an isolated offset-4 first-prefix mismatch with a matching offset-1 window is impossible because both test the same pair of rows.

Independent affine replay accepted 576 records in each of the three 36-stream cohorts. All 396 compact records per cohort showed the predicted geometry and a complete over-budget short proof. The current candidate chose stride 128 on all 1,188 length-262 compact records. The next study can use 36 native target cells and 9,003 historical cells to test this warm transition.
