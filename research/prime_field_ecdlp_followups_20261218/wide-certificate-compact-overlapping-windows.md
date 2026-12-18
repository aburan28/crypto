# Compact ties at length 271 with overlapping earlier windows

Length 271 is the shortest length with both complete stride-257 and stride-263 first prefixes at offset 4. The stride-257 second window at offset 12 exposes rows 269–270. The stride-263 second window exposes zero rows.

The offset-0 and offset-3 earlier windows overlap at row 3. Together with the shared first prefix at offset 4, they cover all eight aligned comparisons at stride 263. The shared prefix fixes equality at offsets 4–7, so exactly four stride-263 differences force all of offsets 0–3 to differ. The offset-3 window therefore detects the last of those differences. Both earlier windows match stride 257 on the target construction.

The [previous checkpoint](wide-certificate-compact-shorter-second.md#following-checkpoint) gives the row switches for the visible-miss cohort and an agreement control that keeps both exclusive earlier windows and exactly four aligned differences per stride. Independent affine replay and the frozen nomination check run on both cohorts. Each cohort contains 36 streams with 576 records, including 396 short records, across both held assignments, both placements, three field widths, and three seeds.

The acceptance comparison freezes PR #238 at `d0a4d87193740dc6eac9c1a1bc702d8d7834a766`. It requires 36 target medians at 1.25× or higher and 8,679 historical medians at 0.95× or higher. The timed native path shares the prepared table identity across readers and includes complete warm-file open, verification, and close. Caller-inclusive timing uses a separate pool.

## Verified starting checkpoint

Affine replay accepted all 576 records in each cohort. All 396 targets and 396 agreement controls had both first prefixes, two exclusive overlapping windows, exactly four aligned differences per long stride, a distinct cold rotation, and a complete over-budget short proof. The frozen UBSan selector chose stride 128 on all 792 records. All 36 repository tests passed.

Frozen PR #238 accepted all 108 native observations across the complete fixture, width, seed, and read-cap grid. Each observation uses 45 groups of 48 complete decisions.

| Read cap | Observations | Minimum (µs) | Median (µs) | Maximum (µs) |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 36 | 13.154 | 14.2640 | 16.370 |
| 12,378 bytes | 36 | 14.809 | 16.1020 | 18.795 |
| 18,558 bytes | 36 | 13.106 | 14.0615 | 16.164 |

```sh
git worktree add --detach /tmp/compact-pr238 d0a4d87193740dc6eac9c1a1bc702d8d7834a766
PYTHONPATH=. taskset -c 0 python3 research/prime-field-ecdlp-followups/compact-overlapping-window-checkpoint.py \
    --baseline /tmp/compact-pr238/research/prime-field-ecdlp-followups
```

## Selector and controls

The native selector uses the offset-3 window at length 271. The first-prefix checks, visible second-row comparison, exact four-change counts, short-proof rejection, and retained-period arithmetic verification remain in the shared earlier-window path. Lengths 272–275 keep their existing predecessor offsets. At length 271, a complete stride-257 match at offset 0 and its first prefix together imply its offset-3 match. Stride 263 still needs to miss at offset 3. The selector checks both windows directly.

The visible-agreement control keeps both exclusive witnesses and the exact change budgets. The shared offset-3 control has only three stride-263 changes because the new equality at offset 3 joins the shared first prefix at offsets 4–6. When both earlier windows are shared there are zero stride-263 changes. The incomplete first prefix at length 270 and incomplete offset-3 witness at length 269 preserve the short choice. The earlier length-271 fixture with an incomplete offset-5 window does satisfy the complete offset-3 evidence, so it now selects stride 257. The length-272 and longer studies keep their prior nominations.

The UBSan trial chose stride 257 on all 396 targets and kept stride 128 on all 396 visible-agreement controls and 324 individual short-choice controls. It matched affine replay on 3,024 stream decisions and 72 pipe decisions. Both retained slots were exercised in 144 target decisions. All 576 proof rejections preserved the unread bytes and retained-slot snapshots. The proof wrapper checks the fixed 24,720-byte staging array and at most one attempt per refill. All 26,037 historical decisions and all seven path counters matched frozen PR #238.

Full UBSan arithmetic and stream sweeps passed separately at 61, 62, and 63 bits, including malformed inputs. The hosted screenshot job did not start because of the repository's Actions budget. [Hosted check annotation](https://github.com/isogeny-labs/isogeny-labs/actions/runs/49862767939/job/153651746784)

```sh
PYTHONPATH=. taskset -c 0 python3 research/prime-field-ecdlp-followups/compact-overlapping-window-probes.py \
    /tmp/compact-pr238/research/prime-field-ecdlp-followups --with-history
PYTHONPATH=. taskset -c 0 python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py \
    --sanitize --checks-only --read-ahead
python3 -m unittest discover -s tests -q
```

## Predeclared timing pool

The pilot used 108 matched native observations and produced conservative target minima of 1.538191× uncapped, 1.633508× at 12,378 bytes, and 1.510948× at 18,558 bytes. The acceptance pool is fifteen complete native passes and the caller-inclusive pool is three complete passes. Each pool includes all declared observations. Each pass has 26,145 observations, including all three seeds for 36 targets and 8,679 historical cells. The four-decision blocks alternate reader order. Target observations use 45 groups of 48 complete decisions per reader. Historical observations use 15 groups of 24. Every pass uses a seeded permutation of fixture, seed, and field width, with a rotating order of cap settings.

```sh
source_dir=research/prime-field-ecdlp-followups
baseline_dir=/tmp/compact-pr238/$source_dir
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
        "$baseline_dir" "length-271-$mode" "$label" --overlapping-windows --long-targets \
        --balanced-blocks "${options[@]}" --cap "${caps[0]}" --cap "${caps[1]}" --cap "${caps[2]}"
done
for cap in 0 12378 18558; do
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" length-271-native/cap"$cap"-{a..o}.log --overlapping-windows
    PYTHONPATH=. python3 "$source_dir/compact-third-anchor-timing.py" summarize \
        "$cap" length-271-caller/cap"$cap"-{x..z}.log --overlapping-windows
done
```

## Native results

The timed candidate was `29efa71eac5ac2052e59585e5b6d38f525576519`. The independent audit matched all 392,175 paired observations to the declared native fixture permutations. Each cell uses the median of 45 conservative ratios. All 36 target medians exceeded 1.25× and all 8,679 historical medians exceeded 0.95×. The historical count includes all 36 previous PR #238 targets.

| Read cap | Target cells | Target minimum | Historical cells | Historical minimum | PR #238 target minimum |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 12 | 1.547830× | 3,039 | 0.969278× | 0.986341× |
| 12,378 bytes | 12 | 1.698807× | 2,820 | 0.967542× | 0.990175× |
| 18,558 bytes | 12 | 1.543083× | 2,820 | 0.965555× | 0.985990× |

The historical count below 0.95× was 1,461 after one pass, 313 after three, 62 after six, two after nine, and one after ten. All historical medians cleared 0.95× in the complete fifteen-pass pool. Two executor disconnects interrupted cap runs. Recovery retained each complete audited cap log and restarted each incomplete cap with the same pass label, deterministic order, frozen sources, and measurement groups. The interrupted partial logs contained 27,751 observations outside the acceptance pool. The results describe synthetic warm-file workloads on an Intel Xeon Platinum 8573C Linux 6.18.64 guest with GCC 14 and Python 3.12.14.

## Caller-inclusive results

The separate three-pass audit matched all 78,435 observations to the declared fixture order. Each cell uses nine ratios. This pool includes the Python wrapper and per-decision table identity calculation. All 36 target medians exceeded 1.25×, and 227 historical medians fell below 0.95×.

| Read cap | Target minimum | Target cells below 1.25× | Historical minimum | Historical cells below 0.95× |
| --- | ---: | ---: | ---: | ---: |
| Uncapped | 1.274307× | 0 | 0.920236× | 44 |
| 12,378 bytes | 1.406700× | 0 | 0.840062× | 118 |
| 18,558 bytes | 1.303871× | 0 | 0.921397× | 65 |

## Following checkpoint

At length 270 the stride-263 first prefix has three visible rows at offsets 4–6, and the stride-257 second window has one visible row at offset 12. The offset-0 and offset-3 windows are still complete for both strides. Their union covers all seven stride-263 overlap positions. When its three visible first rows agree, exactly four aligned differences force stride 263 to differ at offsets 0–3. Stride 257 still has a complete first prefix and four aligned differences.

Truncating the length-271 fixtures to 270 rows gives both a visible second-row miss and an agreement control. The stride-257 changes are at offsets 8, 9, 10, and 12 in the miss cohort and 8, 9, 10, and 11 in the agreement cohort. A third cohort uses row switches at 0, 1, 10, 12, 257, 258, 265, and 268 on the restored stride-257 template. It preserves the two exclusive earlier witnesses, both exact change budgets, and the shorter second-row miss while breaking the three-row stride-263 first-prefix agreement.

Independent affine replay accepted 576 records in each of the three 36-stream cohorts. The frozen length-271 selector nominated stride 128 on all 1,188 tested short records. The follow-up can test bounded nomination at length 270 with 36 native target cells and 8,715 historical cells, using the two one-condition controls to check both partial windows independently.
