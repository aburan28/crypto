# Compact ties at length 269 without visible second rows

At length 269, the offset-4 first prefix is complete for stride 257 and exposes two rows for stride 263. Neither offset-12 second window has visible rows. The target has two agreeing longer first rows and two complete earlier windows that match only stride 257.

The complete offset-0 and offset-2 windows cover positions 0–3 and 2–5, respectively. Their union covers every stride-263 comparison. Equality at offsets 4–5 forces all four differences to positions 0–3. At stride 257, the two earlier windows and the full first prefix require equality at offsets 0–7, so exactly four changes force offsets 8–11 to differ.

The [previous checkpoint](wide-certificate-compact-two-partial-windows.md#following-checkpoint) gives the row switches for the target and an independent longer-first disagreement control. Both keep the complete exclusive earlier windows, the two four-change budgets, and a complete over-budget short proof. The cold stride-263 records have a complete offset-2 witness.

The acceptance comparison freezes PR #241 at `2e2ee73ff409d772278a01cd7c6cf8750d821b16`. The native warm-file study requires 36 target medians at 1.25× or higher and 8,751 historical medians at 0.95× or higher. It matches prepared table identity and times complete open, verification, and close. Caller-inclusive timing uses a separate pool.

## Verified starting checkpoint

Independent affine replay accepted 576 records in each of the two 36-stream cohorts. The audit checked 396 target and 396 visible-first disagreement records across both held assignments and placements, all three field widths, and all three seeds. The frozen UBSan selector chose stride 128 on all 792 checked records. All 36 repository tests passed.

Frozen PR #241 accepted all 108 native target observations. The fixture, width, seed, and read-cap identities matched the independent audit. Each observation uses 45 groups of 48 full decisions.

| Read cap | Observations | Minimum (µs) | Median (µs) | Maximum (µs) |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 36 | 13.206 | 16.4705 | 20.170 |
| 12,378 bytes | 36 | 14.600 | 15.7060 | 23.993 |
| 18,558 bytes | 36 | 13.155 | 14.5865 | 23.107 |

```sh
git worktree add --detach /tmp/compact-pr241 2e2ee73ff409d772278a01cd7c6cf8750d821b16
PYTHONPATH=. taskset -c 0 python3 research/prime-field-ecdlp-followups/compact-absent-second-checkpoint.py \
    --baseline /tmp/compact-pr241/research/prime-field-ecdlp-followups
```

## Selector and cold seed

At length 269 the selector checks the complete stride-257 first prefix, the two visible stride-263 first rows, both exclusive earlier windows, and both exact change budgets. Neither second window supplies evidence. The short proof must still have enough rows for a complete seed and exceed its change budget. The visible-first disagreement control independently checks the two observed rows with every other target predicate intact. The prior 268-row control lacks a complete stride-263 offset-2 witness and keeps the short choice.

When the normal complete-first-prefix scan finds no candidate, the complete stride-263 offset-2 window can nominate the cold seed. The uncapped entry reserves space for stride 263 before attempting it. The full arithmetic and aligned-overlap proof must succeed before any retained state changes. Length 270 keeps its existing offset-3 cold witness.

The targeted UBSan trial chose stride 257 on all 396 targets and kept stride 128 on all 396 visible-first disagreement controls and 216 individual short-choice controls. It matched affine replay on 2,592 stream decisions and 72 pipe decisions. Both retained slots were exercised in 144 target decisions. All 576 proof rejections preserved unread bytes and retained state. The wrapper checked 24,720 fixed staging bytes and at most one proof attempt per refill. Another 72 malformed cold bootstrap cases kept the offset-2 witness intact on both sides of a corrupted row, then rejected without changing their proof snapshots. All 26,253 historical stream decisions and all seven path counters matched frozen PR #241.

Full UBSan arithmetic and stream sweeps passed separately at 61, 62, and 63 bits, including malformed inputs. All 36 repository tests passed. The Actions budget prevented the hosted screenshot check from starting. [Hosted check annotation](https://github.com/isogeny-labs/isogeny-labs/actions/runs/49913819311/job/153833988004)

## Predeclared pools

The matched native pilot covered all 108 observations. All 36 target medians exceeded 1.25×. The conservative minima were 1.518136× uncapped, 1.604223× at 12,378 bytes, and 1.519396× at 18,558 bytes.

The native acceptance pool is fifteen passes for 395,415 pairs. The separate caller-inclusive pool is three passes for 79,083 pairs. Each pass contains 26,361 pairs and three seeds per cell. Targets use 45 groups of 48 complete decisions per reader, and historical cells use 15 groups of 24. Both use alternating four-decision blocks, deterministic fixture permutations, and a rotating cap order. The audit takes a median of the paired ratios per cell, using the lower bound `(baseline − 0.0005 µs) / (candidate + 0.0005 µs)` for each logged pair. It independently reconstructs each pass's fixture permutation, including width and seed.

The candidate executable sources are frozen at `aac7068acaaba4c06d3478821f5607940acc3d92`. The run used Intel Xeon Platinum 8573C cores, Linux 6.18.64, GCC 14.2.0, and Python 3.12.14. Up to four workers ran independent passes pinned to separate logical CPUs. Each pair ran both readers on the same CPU against the same warm file. The commands below replay the same grid serially.

```sh
source_dir=research/prime-field-ecdlp-followups
baseline_dir=/tmp/compact-pr241/$source_dir
PYTHONPATH=. python3 "$source_dir/compact-absent-second-probes.py" "$baseline_dir" --with-history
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
        "$baseline_dir" "length-269-$mode" "$label" --absent-second --long-targets \
        --balanced-blocks "${options[@]}" --cap "${caps[0]}" --cap "${caps[1]}" --cap "${caps[2]}"
done
for cap in 0 12378 18558; do
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" length-269-native/cap"$cap"-{a..o}.log --absent-second
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" length-269-caller/cap"$cap"-{x..z}.log --absent-second
done
```

## Native results

All 395,415 pairs matched the declared fixture permutations. All 36 target cells cleared 1.25× and all 8,751 historical cells cleared 0.95×. The repository summarizer and the independent rational-arithmetic audit agreed. All 45 pairs in each slowest target cell exceeded 1.25×.

| Read cap | Target cells | Minimum target ratio | Historical cells | Minimum historical ratio | Minimum among PR #241 targets |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 12 | 1.548244× | 3,063 | 0.966782× | 0.991879× |
| 12,378 bytes | 12 | 1.701148× | 2,844 | 0.974405× | 0.991636× |
| 18,558 bytes | 12 | 1.539101× | 2,844 | 0.969572× | 0.992524× |

These timings cover synthetic certificate fixtures in warm files on one host. The comparisons use the same input, prepared identity, and open-through-close interval for both native readers. The remaining caller cost is measured below.

## Caller-inclusive results

The three caller-inclusive passes contain 79,083 matched pairs. They time Python's file open and close, the wrapper call, table identity recomputation, and native verification. The slowest target median is 1.291672×. Historical results include 92 medians below 0.95×, including one from PR #241. These results use nine pairs per cell. The native acceptance pool uses 45 pairs per cell and shares prepared table identity.

| Read cap | Target cells | Minimum target ratio | Historical cells | Minimum historical ratio | Historical below 0.95× |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 12 | 1.291672× | 3,063 | 0.919911× | 30 |
| 12,378 bytes | 12 | 1.391700× | 2,844 | 0.917179× | 39 |
| 18,558 bytes | 12 | 1.316738× | 2,844 | 0.897881× | 23 |

The native pool SHA-256 is `385f2abce1ec06e514f02661fea00d54f45478d9100ca546dc88edae22e496a3`. The caller pool SHA-256 is `f9dd4ced15c79bf0609ae1ca697d7d72cf85e03385211540d92f0c9a07dac176`. Each digest covers the concatenation of the log filename, a NUL byte, and the log bytes in filename order. Wall-clock timings vary between runs.

## Following checkpoint

At length 268, neither second window is visible and only one stride-263 first-prefix row is visible. Two complete earlier windows at offsets 0 and 1 cover all five stride-263 comparisons. Agreement at offset 4 forces the four differences to positions 0–3. The earlier windows and stride-257 full first prefix still require equality at offsets 0–7. Its aligned overlap has only eleven rows, so at most three can differ. A length-268 target can require exactly three stride-257 differences at offsets 8–10 and exactly four stride-263 differences.

The target uses row switches at 0, 1, 10, 11, 257, 258, 265, and 266 on the restored stride-257 template. The visible-first miss control uses positions 1, 4, 10, 258, 261, 265, and 266. Both have the two complete exclusive witnesses, the three-and-four change counts, and the complete over-budget short proof. For each cold stride-263 record, set row 265 to its row-2 copy to supply the complete offset-1 witness. The cold stride-257 records are simply truncated.

Independent affine replay accepted 576 records in each of the two 36-stream cohorts. The frozen length-269 selector nominated stride 128 on all 792 checked records. The next study can test this asymmetric change budget on 36 native target cells and 8,787 historical cells.
