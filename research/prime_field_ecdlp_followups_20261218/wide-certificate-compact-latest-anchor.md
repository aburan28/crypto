# Latest complete compact anchor checkpoint

PR #234 studies records of 280–284 rows, where stride 263 has a complete four-row window at offsets 13–17 and the offset-18 window is incomplete. The latest possible common offset is the record length minus 267. At 279 rows, the latest complete offset is 12, where the existing two-miss prerequisite rules out an exclusive match.

The enrolled synthetic corpus crosses both winning strides, both held assignments, two change placements, three field widths, and three fixture seeds. Affine replay accepted all 5,760 records in 360 streams. The independent geometry check confirmed both first prefixes, two complete second misses, four aligned differences at each stride, a complete over-budget short proof, a different cold rotation class, and an exclusive latest complete witness for all 3,960 target records. The instrumented frozen PR #233 build nominated stride 128 on all of them. All 36 repository tests passed.

The native comparison uses frozen PR #233 at `82bc86471892e74bfab9b6adc61ec1b44f479fa3`. Both builds receive the same prepared table identity and time opening a warm file, complete table and stream verification, and closing the file. The matched grid will require 360 target cells at 1.25× and 7,887 historical cells at 0.95×. The caller-inclusive timing will report a separate pool.

The frozen baseline accepted every stream and completed 1,080 native target observations. Each observation is the median of 45 groups of 48 decisions. The fixture, field-width, seed, and cap tuples were checked against the complete declared cross product.

| Read cap | Observations | Minimum (µs) | Median (µs) | Maximum (µs) |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 360 | 11.405 | 12.6835 | 22.552 |
| 12,378 bytes | 360 | 12.834 | 14.202 | 20.707 |
| 18,558 bytes | 360 | 11.447 | 12.494 | 15.425 |

```sh
git worktree add --detach /tmp/compact-pr233 82bc86471892e74bfab9b6adc61ec1b44f479fa3
PYTHONPATH=. python3 research/prime-field-ecdlp-followups/compact-latest-anchor-checkpoint.py \
    --baseline /tmp/compact-pr233/research/prime-field-ecdlp-followups
```

## Selector and proof

When both second windows miss and both long proofs fit with four aligned differences, the selector uses the largest complete common offset between 13 and 17. An exclusive match nominates its stride. Complete offset-18 and offset-22 windows retain precedence. At 279 rows the selector keeps the short choice because its latest complete common window is the second window that already missed.

In all 990 target records where stride 263 is both held and selected, the 128-row reference has eight seed differences and exceeds the seven-change budget. The final six seed rows at 257–262 are byte-identical to rows 0–5. For a short compact proof the verifier checks that equality before verifying the first 257 rows. It also checks the repeated six-row blocks of the initial prefix, verifies the displaced row, and verifies the remaining suffix. A changed tail row can reuse arithmetic only when its packed bytes match the verified second-anchor row. The full proof still precedes slot installation.

The frozen UBSan probe matched all 24,480 targeted stream decisions against affine replay at four caps, including 37 bytes. It verified 3,960 positive nominations and 1,800 short controls. Both retained slots served records in all 1,440 target stream and cap combinations. All 4,320 dedicated rejection checks preserved the unread bytes and retained state. The instrument also enforced the 24,720-byte staging size and at most one proof attempt per refill. The probe preserved 4,752 prior positive offset-18 and offset-22 nominations and 720 earlier controls.

The exact comparison against frozen PR #233 matched verification decisions and all seven path counters in 23,661 historical streams. A separate pipe check sent complete files, one-byte-short bodies, and truncated final headers in 113-byte writes for both held assignments, both winning strides, and all three field widths. All 144 reader decisions matched affine replay.

The complete 61-, 62-, and 63-bit UBSan suites passed, including the broad valid and malformed workload sweeps. The repository's Actions budget prevented the screenshot job from starting. [Actions run](https://github.com/isogeny-labs/isogeny-labs/actions/runs/49755068322)

## Native target pilots

Each matched target pilot uses all 360 cells and three fixture seeds. The selector alone had 64 sub-1.25× cells, including 54 where stride 263 was both held and selected. Recognizing the six-row prefix with one explicitly verified displacement reduced the count to 33. Reusing the checked anchor row for byte-identical changed tail rows reduced it to 16. Checking the six terminal seed rows by byte equality yielded one 18,558-byte shortfall at 1.2433× and cleared all other targets. The selected candidate enters the full paired study with all historical fixtures.

The formal comparison declares nine native passes, `a` through `i`, and three separate caller-inclusive passes, `x` through `z`. Each pass has 24,741 observations. Targets use 45 groups of 48 decisions per reader and historical fixtures use 15 groups of 24. Reader order alternates in four-decision blocks. The fixture order is seeded by pass and cap. The median of conservative paired ratios must meet 1.25× in all 360 targets and 0.95× in all 7,887 historical cells.

```sh
export PYTHONPATH="$PWD${PYTHONPATH:+:$PYTHONPATH}"
baseline=/tmp/compact-pr233/research/prime-field-ecdlp-followups
bench=research/prime-field-ecdlp-followups/compact-third-anchor-timing.py
python3 research/prime-field-ecdlp-followups/compact-latest-anchor-probes.py "$baseline" --with-history
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --sanitize --checks-only --read-ahead
for label in a b c d e f g h i; do
    taskset -c 0 python3 "$bench" collect "$baseline" /tmp/latest-native "$label" \
        --latest-window --long-targets --balanced-blocks --native-blocks
done
for cap in 0 12378 18558; do
    python3 "$bench" summarize "$cap" /tmp/latest-native/cap"$cap"-{a,b,c,d,e,f,g,h,i}.log --latest-window
done
```

For caller-inclusive measurements use a separate output directory, labels `x`, `y`, and `z`, and omit `--native-blocks`.

### Original nine native passes

An independent audit matched all 222,669 observations to the declared fixture permutations and used exact fractions for the conservative ratios. All 360 targets and all 144 PR #233 targets cleared their floors. Two of 7,887 historical cells fell short. The uncapped shortfall was 61-bit `compactthirdheld294257-start`. The 18,558-byte shortfall was 61-bit `compactthirdtie290257-start`. Each cleared its floor on 13 of 27 observations.

| Read cap | Target minimum | Historical minimum | Historical cells below 0.95× | PR #233 target minimum |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 1.340217× | 0.946384× | 1 | 0.969529× |
| 12,378 bytes | 1.491677× | 0.952629× | 0 | 0.952629× |
| 18,558 bytes | 1.339062× | 0.948092× | 1 | 0.967847× |

### Calibration and replication protocol

The diagnostic repeated the two shortfall cells against the same frozen baseline and candidate, then compared the baseline with itself using the same file and identity. The diagnostic used three seeds, 11 repetitions per seed, 45 groups of 48 decisions per reader, and randomized reader and comparison order. At the uncapped cell the same-reader median was 1.001460×, with three observations below 0.95×. The baseline-to-candidate median was 0.999063×, with all 33 observations clearing the floor. At the 18,558-byte cell the same-reader median was 0.997542×, with two shortfalls. The baseline-to-candidate median was 0.992995×, and all 33 observations cleared the floor.

The replication predeclared two complete native passes, `j` and `k`, after the original nine passes exposed the shortfalls. Both passes use the same frozen sources, full grid, caps, timing groups, and acceptance floors. The original results, the two-pass replication, and the combined eleven-pass pool are evaluated separately. The combined pool keeps every timing observation from the original and supplemental native passes. The calibration stays outside all three pools. To reproduce the replication, use the native commands with labels `j` and `k`, then summarize the new logs alone and together with the original nine.

### Native replication and combined results

The two supplemental passes matched 49,482 observations to the declared order. All new targets and prior PR #233 targets passed. Both originally flagged cells passed on five of six supplemental observations. Their replication medians were 0.999099× and 1.017210×. Four other historical cells fell below the floor in the supplemental pool alone.

| Read cap | Target minimum | Historical minimum | Historical cells below 0.95× | PR #233 target minimum |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 1.333951× | 0.946375× | 2 | 0.970001× |
| 12,378 bytes | 1.479954× | 0.952224× | 0 | 0.967804× |
| 18,558 bytes | 1.339689× | 0.940047× | 2 | 0.954407× |

The combined audit matched all 272,151 observations and evaluated 33 observations per cell. All 360 new targets and all 7,887 historical cells passed their floors. The two originally flagged cells had combined medians of 0.968774× and 0.978610× and each passed in 18 of 33 observations. The lowest historical cell across all caps cleared its floor in 19 of 33 observations. These results cover synthetic fixtures on the tested Linux guest with the prepared identity and warm-file native path.

| Read cap | Target minimum | Historical minimum | PR #233 target minimum |
| --- | ---: | ---: | ---: |
| Uncapped | 1.349420× | 0.967263× | 0.977042× |
| 12,378 bytes | 1.493414× | 0.953432× | 0.953432× |
| 18,558 bytes | 1.342947× | 0.965631× | 0.975103× |

### Caller-inclusive results

The independent audit matched all 74,223 caller-inclusive observations to the declared fixture order. The caller timing includes Python's per-decision table identity calculation along with file open, complete native verification, and close. At 12,378 bytes, 118 of 120 target cells reached 1.25×. Uncapped reads reached that floor in four cells. The 18,558-byte panel had no cells at that floor.

| Read cap | Target minimum | Targets below 1.25× | Historical minimum | Historical cells below 0.95× | PR #233 target minimum |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 1.163866× | 116 | 0.915659× | 33 | 0.957257× |
| 12,378 bytes | 1.247666× | 2 | 0.905042× | 44 | 0.956809× |
| 18,558 bytes | 1.169766× | 120 | 0.922947× | 24 | 0.948843× |

## Following checkpoint

At 279 rows the latest common complete offset is 12. Both complete windows at that offset already miss. The immediately preceding common window begins at offset 11. To construct a bounded witness in the exploratory corpus, trim the 285-row earlier-anchor stream. Restore the short record's stride-257 tail and copy the known replacement into rows 265, 266, 272, and 275 to favor stride 257. Use rows 265, 266, 271, and 278 to favor stride 263. Each construction preserves both first prefixes, creates two complete second misses, and leaves four aligned differences per stride.

The independent check accepted 1,152 records in 72 streams against affine replay. All 792 short records had an exclusive complete offset-11 window, a complete over-budget short proof, and a different cold rotation class. The frozen PR #234 verifier nominated stride 128 in all 792 cases, as required for its boundary control. The next study can test whether offset 11 supports a bounded exact proof while preserving all complete later-window choices. Carry forward 8,247 historical cells and add 72 targets across the existing cap and field-width grid.
