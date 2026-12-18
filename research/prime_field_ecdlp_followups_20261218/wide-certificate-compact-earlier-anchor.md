# Earlier complete third-window checkpoint

PR #233 studies a complete offset-18 window when the later offset-22 window for stride 263 is incomplete. The corpus crosses lengths 285–288, both held assignments of strides 257 and 263, two change placements, and three field widths. It uses the five cold records from each source stream. In the short records, restore the aligned tail from stride 257 and place the replacement row at zero-based offsets 271, 274, 277, and 280.

The strides differ by six. The repeating six-row prefix makes the restored tail align at both strides wherever their ranges overlap. The first windows end before the four replacements. The second windows contain rows 271 and 277, respectively. At offset 18, the stride-257 window covers rows 275–278 and contains the replacement at 277. The stride-263 window covers rows 281–284 and matches its prefix. Stride 263 needs at least 289 rows for the offset-22 window.

The independent row check verifies both first prefixes, both complete second misses, and four aligned changes at each long stride. The complete short seed has 23 or 25 mismatches at lengths 285 and 286, and 24 or 26 at lengths 287 and 288. Its budget is two. The complete offset-18 window matches stride 263 exclusively. Its offset-22 window has zero to three rows. For streams holding stride 263, the cold and short seeds have different distinct-row counts, which separates their rotation classes.

Affine replay accepted all 2,304 records across 144 streams. All 1,584 short records satisfied the row checks, and the frozen instrumented PR #232 build nominated stride 128 throughout. All 36 repository tests passed.

## Frozen baseline

The matched baseline is PR #232 at `000661f445eb25c1695fd1c982668b670b9c0501`. The native timing uses the prepared fixture identity and measures warm-file open, complete table and stream verification, and close. Each baseline seed observation is the median of 45 groups of 48 decisions.

| Read cap | Seed observations | Minimum (µs) | Median (µs) | Maximum (µs) |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 144 | 11.264 | 11.444 | 16.327 |
| 12,378 bytes | 144 | 12.614 | 12.797 | 15.327 |
| 18,558 bytes | 144 | 11.246 | 11.413 | 13.595 |

```sh
git worktree add --detach /tmp/compact-pr232 000661f445eb25c1695fd1c982668b670b9c0501
PYTHONPATH=. python3 research/prime-field-ecdlp-followups/compact-earlier-anchor-checkpoint.py \
    --baseline /tmp/compact-pr232/research/prime-field-ecdlp-followups
```

## Exact selection

The selector uses offset 18 for the 257/263 pair when the offset-22 window for stride 263 is incomplete. It checks the first prefixes, both complete second misses, a failed short fit, and exactly four aligned changes for each stride. The target corpus independently establishes that its failed short proofs have complete seeds and exceed budget. A complete offset-22 window takes precedence. A shared, absent, or incomplete earlier witness preserves the short choice.

The witness nominates a proof. The aligned comparison identifies every tail row whose packed bytes differ from the seed. After exact arithmetic verifies the complete seed and the four changed rows, every remaining row inherits the result of its byte-identical seed row. A successful proof can update the slots only after these checks. The same-period path also compares the seed against the retained rotation class.

The temporary UBSan probe checks the 24,720-byte staging array and allows one proof attempt per refill. It compares the unread suffix on each attempt and compares both seed spans, both slots' metadata, and input offsets on rejection. The target cases include malformed arithmetic inside the chosen seed and inside a changed tail row, as well as partial headers, partial bodies, and ordinary exact fallback.

The frozen instrumented candidate chose stride 263 on all 1,584 earlier-window nominations. It preserved 1,584 exclusive held and 1,584 exclusive rival offset-22 nominations, 720 earlier negative controls, and 864 later controls. The 8,640 targeted stream decisions matched affine replay across uncapped reads and caps of 37, 12,378, and 18,558 bytes. Both slots served records in every target stream and cap combination, giving 288 distinct-period and 288 same-period cases. Each target made two proof attempts over separate refills. The 1,152 dedicated rejection streams exercised invalid seed or tail arithmetic and preserved the unread bytes and retained state. The independent modulo oracle matched 201,844 signed residual checks across ten odd moduli.

The full 61-, 62-, and 63-bit UBSan suites passed on the frozen candidate. The instrumented verifier preserved 4,752 earlier direct nominations and matched affine replay in 72 complete and partial pipe decisions. Both the frozen instrumented build and the published probe matched all 23,229 historical decisions and seven path counters against PR #232. The historical pool includes 864 distinct-period and 864 same-period cases that used both slots. All 36 repository tests passed.

```sh
export PYTHONPATH="$PWD${PYTHONPATH:+:$PYTHONPATH}"
baseline=/tmp/compact-pr232/research/prime-field-ecdlp-followups
python3 research/prime-field-ecdlp-followups/compact-earlier-anchor-probes.py \
    "$baseline" --with-history
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py \
    --sanitize --checks-only --read-ahead
```

## Matched timing protocol

The native study fixes seven passes, `a` through `g`. Both builds receive the same prepared point table and certificate identity and time opening a warm file, complete native table and stream verification, and closing the file. Each target observation is the median of 45 groups of 48 decisions per reader. Each historical observation uses 15 groups of 24. Reader order alternates in blocks of four decisions, and the fixture order is seeded by pass and cap. Each cell pools three fixture seeds per pass.

The primary study requires a median ratio of at least 1.25× in all 144 target cells and at least 0.95× in all 7,743 historical cells, including every PR #232 target. For each ratio, subtract half a unit of logged precision from the baseline duration and add the same amount to the candidate duration. The caller-inclusive study uses three independent passes, `x` through `z`, with the same cell definitions and floors. Its measured interval includes the Python wrapper and the fixture identity calculation on every decision.

The measurements use GCC 14.2.0 and Python 3.12.14 on Linux 6.18.64, on an Intel Xeon Platinum 8573C guest. Each pass is pinned to one logical CPU.

```sh
bench=research/prime-field-ecdlp-followups/compact-third-anchor-timing.py
for label in a b c d e f g; do
    taskset -c 0 python3 "$bench" collect "$baseline" /tmp/earlier-native "$label" \
        --earlier-window --long-targets --balanced-blocks --native-blocks
done
for cap in 0 12378 18558; do
    python3 "$bench" summarize "$cap" /tmp/earlier-native/cap"$cap"-{a,b,c,d,e,f,g}.log --earlier-window
done
```

For the caller-inclusive study use a separate output directory, pass labels `x`, `y`, and `z`, and omit `--native-blocks`.

### Original seven native passes

The independent audit matched all 165,627 observations to the declared fixture order and computed conservative ratios as exact fractions. All 144 new targets cleared 1.25×, and all 144 PR #232 targets cleared 0.95×. The historical pool had one shortfall among 7,743 cells.

| Read cap | Target minimum | Historical minimum | Historical cells below 0.95× | PR #232 target minimum |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 1.352802× | 0.963951× | 0 | 0.978772× |
| 12,378 bytes | 1.502421× | 0.945395× | 1 | 0.966067× |
| 18,558 bytes | 1.351829× | 0.951542× | 0 | 0.961587× |

### Native replication protocol

The seven-pass result at 12,378 bytes flagged the 61-bit `compactheldbudget294257-start` cell. Its pooled ratio was 0.945395×. The diagnostic compared the frozen PR #232 reader with itself and with the frozen candidate on six historical cells, using the same warm-file verification scope. For each cell, three seeds and nine repetitions gave 27 observations per comparison. Each observation used 45 groups of 48 decisions, and the diagnostic randomized comparison order and reader position.

For the flagged cell, the candidate comparison had a median of 0.997951×. All 27 observations cleared 0.95×. The same-reader median was 1.004421×, with one observation below 0.95×. All six candidate comparisons had cell medians of at least 0.994328×. The diagnostic observations are separate from the performance pools.

The replication predeclared two additional complete native passes, `h` and `i`, after the original pool exposed the shortfall. They reuse the same frozen source, fixture identities, caps, group sizes, and floors. The two-pass summary is separate. The nine-pass summary retains every observation from the original study and the replication. To reproduce the additional passes, use the native command with labels `h` and `i`, then summarize those logs separately and together with passes `a` through `g`.

### Native replication and combined results

The two additional passes matched 47,322 observations to the declared fixture order. All 144 new targets cleared 1.25×. The flagged cell cleared 0.95× on all six new seed observations and had a median of 1.073556×. Other historical cells showed substantial variation in the two-pass pool.

| Read cap | Target minimum | Historical minimum | Historical cells below 0.95× | PR #232 target minimum |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 1.291333× | 0.859457× | 144 | 0.921333× |
| 12,378 bytes | 1.418517× | 0.877314× | 113 | 0.899197× |
| 18,558 bytes | 1.287502× | 0.883560× | 141 | 0.933389× |

The combined audit matched all 212,949 observations, with 27 observations per cell. All 144 targets and all 7,743 historical cells passed their floors. The original flagged cell had a pooled ratio of 0.997694× and cleared 0.95× on 16 observations. The lowest historical cell at 18,558 bytes cleared its floor on 15 observations. This result covers the prepared-identity, warm-file path on the tested guest.

| Read cap | Target minimum | Historical minimum | PR #232 target minimum |
| --- | ---: | ---: | ---: |
| Uncapped | 1.351653× | 0.964960× | 0.965946× |
| 12,378 bytes | 1.494000× | 0.957010× | 0.976556× |
| 18,558 bytes | 1.349789× | 0.951714× | 0.971262× |

### Caller-inclusive results

The independent audit matched all 70,983 observations to the declared fixture order and computed conservative ratios as exact fractions. Every target at 12,378 bytes cleared 1.25×. At the other settings, 47 uncapped cells and 45 cells at 18,558 bytes fell short of that floor. One of the 144 PR #232 target cells fell below 0.95× in this scope.

| Read cap | Target minimum | Targets below 1.25× | Historical minimum | Historical cells below 0.95× | PR #232 target minimum |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 1.204136× | 47 | 0.898521× | 12 | 0.935200× |
| 12,378 bytes | 1.268407× | 0 | 0.928333× | 10 | 0.962336× |
| 18,558 bytes | 1.193703× | 45 | 0.914700× | 17 | 0.956730× |

The repository's Actions budget prevented its screenshot job from starting. The local exact and timing checks completed. [GitHub Actions run](https://github.com/isogeny-labs/isogeny-labs/actions/runs/49739942093)

## Following checkpoint

Test the latest complete four-row witness when stride 263 cannot form the offset-18 window. At lengths 280–284, the latest common complete offset is the record length minus 267, giving offsets 13–17. At length 279 that offset is 12, where the prerequisite second windows both miss.

The exploratory corpus crosses both winning strides, both held assignments, and both change placements. Take the earlier-window stream at length `max(285, length + 4)` and trim it to the new length. For a short record, take its replacement from row 271, restore the stride-257 tail, and put the replacement at row 12. To favor stride 257, put the other three replacements in the last three rows. To favor stride 263, put them in the first three rows of the stride-257 witness after excluding positions at or below 270 and position 275. Both constructions preserve first prefixes and produce two complete second misses and four aligned differences per stride. The complete short proof remains over budget.

The independent exploratory check accepted all 5,760 records in 360 streams against affine replay. All 3,960 short records had the required geometry, a cold seed in a different rotation class, and the stride-128 nomination from PR #233. Enroll the corpus against frozen PR #233 and test a bounded exact proof at the latest complete offset. Preserve the existing complete offset-18 and offset-22 decisions. The next study adds 360 native target cells and carries forward all 7,887 cells from this study as historical controls.
