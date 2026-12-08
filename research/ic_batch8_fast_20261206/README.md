# The 8-lane batch walk as an opt-in fast mode (2026-12-06)

**Scope and class:** engineering, one host, one session, the frozen 32-bit
prime instance `icv1-fp32-tm97885-5fc177db` at 802 abscissae (plus a
4,096-abscissae control). This is an **opt-in alternative counted stream**,
not a new leaderboard recipe: the default `walk` rows and tables A–C are
unchanged. The mode is selected by `ic bench --bits 32 --auto --fast` (or
explicitly by `--targets walk-prime-batch-8`).

## Command lines

```
# default walk
./target/release/ic bench --bits 32 --auto --rho-runs 0 --json
# batch-8 (before the --fast flag; the flag now selects the same target)
./target/release/ic bench --bits 32 --auto --targets walk-prime-batch-8 --rho-runs 0 --json
# 4,096 control (explicit unfiltered oracle, both arms)
./target/release/ic bench --bits 32 --factor-base prime-abscissa:size=4096 \
  --oracle mitm-prime-blocked:m=2 --rho-runs 0 --repeats 1 --json
./target/release/ic bench --bits 32 --factor-base prime-abscissa:size=4096 \
  --oracle mitm-prime-blocked:m=2 --rho-runs 0 --repeats 1 \
  --targets walk-prime-batch-8 --json
```

Both arms use the planner's 802-abscissa factor base, the
`mitm-prime-blocked:m=2,filter=1` oracle, the target-pinned stop and seed
`123212651130`. The binary was `main` at `787dc4e77d` (source
`96ffb679c7`); `walk-prime-batch-8` already existed and is unchanged by the
planner flag.

## Paired A/B (5 pairs, interleaved, `taskset -c 8`)

The first pair is warm-up; the means below use pairs 2–5.

| arm | wall (s) | decomposition (ms) | setup (ms) | trials | relations / rank | S | verified |
|:--|--:|--:|--:|--:|--:|--:|:--|
| `walk` | 0.167851 | 150.065 | 14.445 | 1,469,901 | 457 / 457 | 32.956 | true |
| `walk-prime-batch-8` | 0.137025 | 119.383 | 14.315 | 1,302,826 | 453 / 453 | 30.366 | true |

- Row wall: **−18.4%** (`0.137025 / 0.167851`; per-pair range −4.9% to −25.2%).
- Decomposition: **−20.4%**; set-up is unchanged within noise.
- Both arms recover the same planted scalar `3484465129`.

Raw per-run rows are in [`summary.json`](summary.json).

## 4,096-abscissae control: the win does not carry

Three interleaved pairs (`taskset -c 8`, explicit
`prime-abscissa:size=4096` + `mitm-prime-blocked:m=2`, first pair warm-up;
means below use pairs 2–3):

| arm | wall (s) | decomposition (ms) | set-up (ms) | trials | relations / rank | S | verified |
|:--|--:|--:|--:|--:|--:|--:|:--|
| `walk` | 0.414009 | 51.620 | 327.802 | 216,286 | 1,759 / 1,759 | 264.598 | true |
| `walk-prime-batch-8` | 0.418112 | 56.294 | 323.061 | 241,756 | 1,933 / 1,933 | 265.013 | true |

- Row wall: **+1.0%** (`0.418112 / 0.414009`) — inside the ±5–10% local
  wall noise, so the two arms are tied on wall here.
- The counted stream moves the other way: 241,756 trials / 1,933 relations
  against 216,286 / 1,759, and `S` 265.013 against 264.598 (+0.16%).
- Both arms recover the same planted scalar `3484465129`.

The 802-abscissa win is therefore a property of the planner's 32-bit default
base, not of the target stream in general; at 4,096 the batch walk is neutral
on wall and slightly worse on the counted stream. This is a second reason the
mode stays opt-in and `walk` stays the default.

## Why it is opt-in

The 8-lane Montgomery-batch walk changes the sequence of target points, so
the counted stream changes: 1,302,826 trials and 453 relations against
1,469,901 and 457, `S` 30.366 against 32.956. It is therefore not a
stream-preserving optimisation and must not replace the default `walk`
recipe. It is a fast mode for callers that accept a different stream and
still verify the recovered logarithm.

## Caveats

- One host (AMD Ryzen Threadripper PRO 9975WX), one session, isolation L1;
  no replay or independent validator, so this is a descriptive engineering
  measurement, not a validated leaderboard row.
- The 18% wall win is measured at 802 abscissae only. The 4,096 control is
  tied on wall (+1.0%, inside noise) and slightly worse on the counted
  stream, so the ratio may move — or vanish — with the table size and host.
- The measured arms used the explicit target string; the `--fast` flag is a
  selection convenience around the same engine.
