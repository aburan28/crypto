# Compact ties at length 270 with two partial windows

At length 270, the offset-4 first prefix is complete for stride 257 and has three visible rows for stride 263. The offset-12 second window has one visible row for stride 257 and none for stride 263. The target has longer first-prefix agreement and a shorter second-row mismatch.

The complete offset-0 and offset-3 earlier windows both match only stride 257. They cover aligned positions 0–3 and 3–6, respectively, so their union covers every stride-263 comparison. Equality in its three visible first-prefix positions 4–6 and an exact budget of four changes force the remaining positions 0–3 to differ.

The [previous checkpoint](wide-certificate-compact-overlapping-windows.md#following-checkpoint) gives the row switches for the target and two controls. The shorter second-row agreement and longer first-prefix miss controls each change only one required window comparison. Both preserve the complete exclusive earlier windows, exactly four differences per long stride, and a complete over-budget short proof.

The acceptance comparison freezes PR #239 at `082244942f33be40ebff1283642d4902408a36b7`. The native warm-file study requires 36 target medians at 1.25× or higher and 8,715 historical medians at 0.95× or higher. It matches prepared table identity and times complete open, verification, and close. Caller-inclusive timing uses a separate pool.

## Verified starting checkpoint

Independent affine replay accepted 576 records in 36 streams for each of the three cohorts. The geometry audit verified both held assignments, both placements, all three widths, and all three seeds, including 396 targets and 396 records in each control. The frozen UBSan selector chose stride 128 on all 1,188 checked short records. All 36 repository tests passed.

Frozen PR #239 accepted all 108 native target observations. The independent audit matched the complete fixture, width, seed, and read-cap grid. Each observation uses 45 groups of 48 full decisions.

| Read cap | Observations | Minimum (µs) | Median (µs) | Maximum (µs) |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 36 | 14.006 | 17.1450 | 26.603 |
| 12,378 bytes | 36 | 15.696 | 16.7570 | 30.264 |
| 18,558 bytes | 36 | 13.892 | 15.9150 | 29.292 |

```sh
git worktree add --detach /tmp/compact-pr239 082244942f33be40ebff1283642d4902408a36b7
PYTHONPATH=. taskset -c 0 python3 research/prime-field-ecdlp-followups/compact-two-partial-windows-checkpoint.py \
    --baseline /tmp/compact-pr239/research/prime-field-ecdlp-followups
```

## Selector and cold seed

At length 270 the earlier-window selector compares the three visible stride-263 first rows and the single visible stride-257 second row. It still checks both exclusive earlier matches, both exact change counts, and the complete over-budget short proof. The shorter and longer partial comparisons are independent, as verified by the two exact-budget controls.

The earlier length-271 study used a 270-row control whose longer first prefix is incomplete. That control has all three visible first rows equal and the full offset-3 witness, so it now qualifies for stride 257. The 269-row control with an incomplete offset-3 witness keeps stride 128. The length-271 and longer target nominations are preserved.

The offset-4 bootstrap cannot detect a cold stride-263 seed at this length. When the regular complete-prefix scan finds no candidate, a complete stride-263 match at offset 3 can nominate that cold seed. The uncapped entry reserves space for the full stride-263 seed before attempting this proof. The normal arithmetic, aligned overlap validation, and retention checks still decide whether to keep it. Both held-stride placements with stride 263 require this path for the end-to-end speedup.

An additional UBSan check corrupted the same row on both sides of the cold offset-3 comparison. It kept the four-row match intact while invalidating the arithmetic. All 72 resulting stream decisions rejected and preserved the proof-rejection snapshots.

The selector-only pilot left all 18 stride-263-held cells below 1.25×. Its cap minima were 0.911505×, 0.992204×, and 0.994998×. After adding the bounded cold bootstrap, the 108-observation matched pilot cleared all 36 cells. The new minima were 1.499762×, 1.629003×, and 1.505132×.

The targeted UBSan trial chose stride 257 on all 396 targets and kept stride 128 on all 792 isolated-control records and 252 individual short-choice controls. It matched affine replay on 2,736 stream decisions and 72 pipe decisions. The 144 both-slot decisions confirmed use of both retained periods, and the 576 proof rejections preserved the unread bytes and retained metadata. The wrapper checks 24,720 fixed staging bytes and at most one proof attempt per refill. All 26,145 historical stream decisions and all seven path counters matched frozen PR #239.

Full UBSan arithmetic and stream sweeps passed independently at 61, 62, and 63 bits, including malformed inputs. All 36 repository tests passed. The hosted screenshot job did not start because of the repository's Actions budget. [Hosted check annotation](https://github.com/isogeny-labs/isogeny-labs/actions/runs/49891846296/job/153754632847)

## Predeclared pools

The native acceptance pool is fifteen passes for 393,795 pairs. The caller-inclusive pool is three passes for 78,759 pairs. Each pass contains 26,253 observations and three seeds per cell. Targets use 45 groups of 48 complete decisions per reader. Historical cells use 15 groups of 24. Both use alternating four-decision blocks, a deterministic fixture order, and a rotating cap order.

```sh
source_dir=research/prime-field-ecdlp-followups
baseline_dir=/tmp/compact-pr239/$source_dir
PYTHONPATH=. python3 "$source_dir/compact-two-partial-windows-probes.py" "$baseline_dir" --with-history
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
        "$baseline_dir" "length-270-$mode" "$label" --two-partial-windows --long-targets \
        --balanced-blocks "${options[@]}" --cap "${caps[0]}" --cap "${caps[1]}" --cap "${caps[2]}"
done
for cap in 0 12378 18558; do
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" length-270-native/cap"$cap"-{a..o}.log --two-partial-windows
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" length-270-caller/cap"$cap"-{x..z}.log --two-partial-windows
done
```

## Native results

The timed candidate was `f01839a7c002e395280244ed3bf538f5882fed93`. The independent audit matched all 393,795 paired observations to the declared native fixture permutations. Each cell uses the median of 45 conservative ratios. All 36 target medians exceeded 1.25× and all 8,715 historical medians exceeded 0.95×. The historical pool includes all 36 previous PR #239 targets.

| Read cap | Target cells | Target minimum | Historical cells | Historical minimum | PR #239 target minimum |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 12 | 1.543982× | 3,051 | 0.972945× | 0.981762× |
| 12,378 bytes | 12 | 1.688116× | 2,832 | 0.969548× | 0.990111× |
| 18,558 bytes | 12 | 1.555081× | 2,832 | 0.964995× | 0.991256× |

The historical count below 0.95× was 1,055 after one pass, 138 after three, and 12 after six. All historical medians cleared 0.95× at nine passes and in the complete fifteen-pass pool. The results describe synthetic warm-file workloads on an Intel Xeon Platinum 8573C Linux 6.18.64 guest with GCC 14 and Python 3.12.14.

## Caller-inclusive results

The separate three-pass audit matched all 78,759 observations to the declared fixture order. Each cell uses nine ratios. This pool includes the Python wrapper and per-decision table identity calculation. All 36 target medians exceeded 1.25×, and 129 historical medians fell below 0.95×.

| Read cap | Target minimum | Target cells below 1.25× | Historical minimum | Historical cells below 0.95× |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 1.310083× | 0 | 0.913903× | 32 |
| 12,378 bytes | 1.406599× | 0 | 0.910823× | 43 |
| 18,558 bytes | 1.323564× | 0 | 0.899134× | 54 |

## Following checkpoint

At length 269, neither stride has a visible second row at offset 12. The complete offset-0 and offset-2 windows cover all six stride-263 comparisons. Its two visible first-prefix rows are at offsets 4–5. If both agree, exactly four changes force offsets 0–3 to differ. For stride 257, the two earlier windows and the full first prefix cover offsets 0–7, so exactly four changes force offsets 8–11 to differ.

For the target, start with the restored stride-257 template and swap the two recurrence rows at positions 0, 1, 10, 11, 257, 258, 265, and 266. For the independent first-prefix miss control, use positions 1, 4, 10, 11, 258, 261, 265, and 266. Both keep the two complete earlier witnesses, four changes at each long stride, and the over-budget short proof. For each cold stride-263 record, set row 265 to its row-2 copy to supply a complete offset-2 bootstrap witness. The cold stride-257 records are simply truncated.

Independent affine replay accepted 576 records in each of the two 36-stream cohorts. The frozen length-270 selector chose stride 128 on all 792 tested short records. The follow-up can test bounded nomination with 36 native target cells and 8,751 historical cells.
