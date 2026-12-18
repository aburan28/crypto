# Exclusive held third-window checkpoint

PR #232 reverses the decisive offset-22 witness from PR #231. The 16 synthetic workloads cross four record lengths, held strides 257 and 263, and two change placements. They keep the five cold records in each stream. In the short records, restore the aligned row at index 280 for held 257 or index 286 for held 263. Move its replacement to the other index.

Affine replay accepted all 2,304 records in 144 streams. The 1,584 short records had both first prefixes, both complete second misses, four differences at each aligned stride, an over-budget complete short seed, and an exclusive, complete held third window. Every aligned held seed had fewer distinct rows than the cold seed, establishing distinct rotation classes. The instrumented verifier from PR #231 nominated stride 128 on every short record.

## Frozen baseline

Build PR #231 at `b12cdf02920db134ed4abafd130b2edca6576af7` and time its caller-inclusive warm-file verification against the enrolled corpus. Each seed observation is the median of 45 groups of 48 decisions. The baseline accepted every timed stream.

| Read cap | Seed observations | Minimum (µs) | Median (µs) | Maximum (µs) |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 144 | 19.621 | 20.823 | 23.531 |
| 12,378 bytes | 144 | 20.944 | 22.161 | 25.612 |
| 18,558 bytes | 144 | 19.450 | 20.812 | 24.225 |

```sh
git worktree add --detach /tmp/compact-pr231 b12cdf02920db134ed4abafd130b2edca6576af7
PYTHONPATH=. python3 research/prime-field-ecdlp-followups/compact-held-third-checkpoint.py \
    --baseline /tmp/compact-pr231/research/prime-field-ecdlp-followups
```

The new target grid has 144 paired cells. The 7,599 historical cells include all PR #231 targets. The baseline-only observations describe the cost before selection changes. The acceptance comparison will pair both readers on the same fixtures with floors of 1.25× and 0.95×.

## Selector and exact verification

The selector now records the four held-tail changes when the complete held third window matches exclusively. It uses the existing exact same-period rotation guard and verifies the full seed and all changed rows before modifying either slot. The first implementation selected all 1,584 held-only nominations, preserved all 1,584 rival-only nominations, and passed 13,824 targeted UBSan stream decisions. Both slots served records in all 576 target streams of each family. All 1,152 dedicated held rejection streams exercised a rejected proof and preserved the retained bytes, slot metadata, and unread input.

The selected source at `b21b2a4` repeated those results and passed the full 61-, 62-, and 63-bit UBSan suites with the enrolled fixtures. The instrumented build preserved the prior decisions and seven path counters in all 22,797 historical comparisons, including 432 same-period and 864 distinct-period target decisions that used both slots. It also preserved 4,752 earlier direct nominations and passed 201,844 residual checks, 72 partial or complete pipe decisions, and all 36 repository tests. Proof attempts used the 24,720-byte staging array and occurred at most once per refill. The rejection tests exercised invalid arithmetic in the held seed and in a changed tail row, and the instrument compared the unchanged slots, seed bytes, and unread input after each rejected proof.

```sh
PYTHONPATH=. python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py \
    --sanitize --checks-only --read-ahead
```

## Timing studies

The first caller-inclusive pilot tested all 144 target cells. The median ratios across cells were 1.226308× uncapped, 1.302877× at 12,378 bytes, and 1.232896× at 18,558 bytes. It had 36, 5, and 32 target shortfalls. Representative instrumented runs made two proof attempts and zero stride fallbacks on the candidate. PR #231 made four or five proof attempts and six or eight stride fallbacks. Each pair made the same number of read calls.

The second candidate tested a two-multiplication divisibility check. Let `R = 2^64` and recover `q₀ = n p⁻¹ mod R` in the low word. With `|n / p| < R`, the products for possible signed quotients `q₀` and `q₀ − R` have matching low words and high words that differ by `p` modulo `R`. Each product and the residual have magnitude below `2^127`.

Its first complete uncapped native pass had a 1.378562× target minimum and 148 historical shortfalls, with the lowest historical ratio at 0.708331×. A focused caller-inclusive replication on the unstructured `unique` workload gave 0.695053×, 0.702606×, and 0.689847× across the field widths. The selector-only candidate gave 0.988566×, 1.005630×, and 1.000195× on the same panel. The arithmetic experiment stopped after this replication. The selected source restores the earlier bounded-divisibility code, and its formal pools use new samples.

The paired native timing study uses the complete file-open, point-table verification, stream verification, and close path. Both readers receive the same precomputed fixture identity through the native API. It declares five complete passes per cap named `a` through `e`. The caller-inclusive study repeats the same grid for three passes and includes Python's computation of the fixture identity on every decision. Both scopes compare against frozen PR #231, keep the same 144 target and 7,599 historical cells, and use the same 1.25× and 0.95× floors. Paired groups alternate reader order in four-decision blocks. Both studies use 45 groups of 48 decisions for each target observation and 15 groups of 24 for each historical observation.

The six-reader native pilot was run separately across the target grid. The selected selector-only candidate's minimum medians were 1.31382×, 1.42252×, and 1.30781× by cap. The formal study collects new observations for every target and historical cell.

### Five-pass native result

An independent check reconstructed every fixture permutation and verified 116,145 observations with exact ratios that conservatively account for the logged timing precision.

| Read cap | Target minimum | Historical minimum | PR #231 target minimum | Historical misses below 0.95× |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 1.367124× | 0.946204× | 0.964145× | 1 |
| 12,378 bytes | 1.509600× | 0.941902× | 0.955140× | 4 |
| 18,558 bytes | 1.366982× | 0.949022× | 0.978115× | 2 |

The protocol added two complete native replications, `f` and `g`, under the rule declared during the early passes. The combined pool keeps every original observation and uses the same cell-level floors. A separate timing calibration on 15 historical cells made 225 paired observations using the same frozen PR #231 reader on both sides. Twenty-eight of those ratios were below 0.95×. The median of the same-reader observations was 1.001304×. In that calibration the selector-only candidate's median exceeded 0.95× on each of the five controls flagged by the uncapped and 12,378-byte five-pass pools.

### Seven-pass native result

The combined native study matched 162,603 observations against their declared fixture order and checked all pooled ratios with exact fractions. All 144 targets and all 7,599 historical cells met their floors. The weakest historical cells at the first two caps had 11 qualifying observations out of 21. The native result describes warm-file verification with a known fixture identity on the tested Linux guest.

| Read cap | Target minimum | Historical minimum | PR #231 target minimum |
| --- | ---: | ---: | ---: |
| Uncapped | 1.358446× | 0.957230× | 0.968551× |
| 12,378 bytes | 1.507167× | 0.953668× | 0.968188× |
| 18,558 bytes | 1.366982× | 0.953358× | 0.991292× |

```sh
export PYTHONPATH="$PWD${PYTHONPATH:+:$PYTHONPATH}"
bench=research/prime-field-ecdlp-followups/compact-third-anchor-timing.py
baseline=/tmp/compact-pr231/research/prime-field-ecdlp-followups
taskset -c 1 python3 "$bench" collect "$baseline" /tmp/held-third-native a \
    --held-third --long-targets --balanced-blocks --native-blocks
python3 "$bench" summarize 0 /tmp/held-third-native/cap0-{a,b,c,d,e}.log --held-third
```

Repeat with the declared pass labels and summarize each cap. Use `cap0-{a,b,c,d,e,f,g}.log` for the combined uncapped pool and the corresponding filenames for the capped modes. To reproduce the caller-inclusive scope, use a fresh output directory and collect its three passes with `--held-third --long-targets --balanced-blocks`.

### Caller-inclusive result

All three passes completed and an independent check verified all 69,687 observations in their declared order. Every earlier PR #231 target cleared 0.95×. The held targets clear 1.25× at 12,378 bytes. The uncapped and 18,558-byte pools have 30 and 33 held target shortfalls, respectively.

| Read cap | Target minimum | Historical minimum | PR #231 target minimum | Historical misses below 0.95× |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 1.212918× | 0.949793× | 0.971174× | 1 |
| 12,378 bytes | 1.300547× | 0.939491× | 0.963979× | 3 |
| 18,558 bytes | 1.210293× | 0.930053× | 0.971855× | 2 |

## Following checkpoint

Test a complete, earlier offset-18 window when the later offset-22 window is incomplete. For an exploratory corpus, trim source rival-third streams of 289–292 rows to 285–288 rows. In each short record, restore the tail from the aligned stride-257 prefix and put the replacement row at zero-based positions 271, 274, 277, and 280. This preserves both first prefixes, both complete second misses, and four aligned differences at each stride. The stride-263 window starting at offset 18 matches exclusively, while its offset-22 window has zero to three rows. The complete short seed still exceeds budget.

An independent row comparison confirmed that geometry and the short nomination on all 1,584 records, and affine replay accepted all 144 mixed streams. The next study can enroll those controls and verify whether the earlier complete window supports an exact retained proof. Preserve the existing short choice when no complete decisive window is available.
