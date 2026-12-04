# ladder: how each counted phase grows with l (frozen protocol)

Lane `ladder`, 2026-12-03. The commit that first adds `SOURCES.sha256` at
this path freezes this protocol, before any measured data. Every result will be
[pcc:unverified]. This is a measurement, not an improvement: it changes no
algorithm and no output.

## 1. Question and evidence before the freeze

The weak-cover family `E(F_{p^6})` has `l ≈ p^6/4`, so rho costs about
`l^(1/2) ≈ p^3`. Its index calculus has a factor base of size about `p`, and a
sparse linear algebra of about `p^2 = l^(1/3)`. The "cube-root" target is an algorithm in which no phase
grows more steeply than `l^(1/3)`. Rounds 1–6 of this
lane cut counted costs at the single size p = 1009. They say nothing about
growth.

This protocol measures, on fresh public targets at four sizes, the exponent in
`l` of each counted phase of the current optimized pipeline (through quadtab).
It compares each one with 1/3 (the target) and 1/2 (rho). The phase with the
largest exponent is the next target in the drive toward the cube root.

**Development runs** (dev binary, one target per size, nonce
`DEVONLY-NOT-A-BEACON-20261203`, all discarded) [pcc:unverified]:

| p | relations | linear algebra | descent (prepare) | rank | lines used |
|---:|---:|---:|---:|---:|---:|
| 127 | not rank-ready | | | 0 | 16,129 (all) |
| 223 | not rank-ready | | | 0 | 49,729 (all) |
| 383 | 2.06e11 | 1.35e10 | 2.57e12 | 202 | 62,464 |
| 661 | 5.92e11 | 4.13e10 | 4.64e11 | 331 | 120,832 |
| 1511 | 2.32e12 | 2.55e11 | 2.44e12 | 747 | 210,944 |

So the ladder starts at p = 383. At p = 1009 the dev binary reproduced the
quadtab run's arm B on t0000: same outputs and the same phase costs.

**Prediction made before the data** (from these single runs): relations
exponent about 0.29, linear algebra about 0.36, the non-descent front about
0.30. The descent varies too much between targets to predict.

The research-kb tool was not reachable from this container, so no
knowledge-base receipt is recorded. This protocol makes no novelty claim.

## 2. The instrument (`build/`)

`build/build.sh` runs the quadtab build unchanged. It then builds the prepare
driver from `l1c1-cost/l1c1_cost.rs` with `build/patch_ladder.py`, which makes
two exact substitutions, each asserted to occur once:

- the domain guard `p != 1009` becomes `p > 2039` (the frozen library's u64
  limit on l is kept);
- the line budget `b_count = Some(1018081)` (= 1009², the whole line space at
  p = 1009) becomes `None`, that is, the whole line space `p²` at every size.

At p = 1009 both are the same as before, and PC (section 5) checks that.
Everything runs with `RELROOTS=1 FROBSPLIT=1 INVTAB=1 FDSQ=1 LASMALL=1
DIVLEAD=1 QUADTAB=1`, the configuration of the quadtab run's arm B.

The descent phase measured here is the one the prepare driver emits: the base
descent. The L1+C1 descent of the e2e composition needs the arm runs and is
not part of this ladder.

## 3. Design

- **Sizes:** p = 383, 661, 1009, 1511 (about ×1.5–1.7 per step, l from about
  2^49 to 2^61).
- **Targets:** indices 0–23 at each size, public kind, drawn by
  `fresh-scaling-gen gen` (the run-1 generator, hash-checked against
  `l1c1-cost/runs/build.log`) under the nonce of section 4. Each must pass
  `fresh-scaling-gen check`. Every target is new; none was used in
  development.
- **Collect seed:** `fresh-scaling-gen seed --role ladder-collect`, per
  (nonce, p, index).
- **Order:** index-major. Within index i the size order is the list rotated
  by i, so a drift in the host cannot line up with size. One process at a
  time, on the local shared host.
- **Every row is kept.** A target that exits non-zero or is not rank-ready is
  recorded with its exit code and line count. It is left out of the cost
  means and counted in the failure table.
- **Budget:** the run stops after the index at which spent CPU passes 3 h.
  It records `budget_truncated` and the analysis runs on what completed.

## 4. Seeds and nonce (policy `isogeny-labs/experiment-seeds/v1`)

Study ID `graph-ic-ladder-20261203`. The nonce is
`fresh-scaling-gen nonce --protocol-sha256 H --commit C --drand-round R --drand-randomness X`:

- H: the SHA-256 of this file;
- C: the freeze commit, the first commit that adds `SOURCES.sha256` at this
  path;
- R: the first drand mainnet round whose time is at least C's committer time
  plus 600 s;
- X: that round's randomness.

If no drand host answers, the disclosed fallback is `R = 0` and `X` = C's tree
id. It is grindable by whoever made the freeze, and the runner records it in
`nonce.txt`.

All randomness is in three logical streams, all derived from the nonce by
the generator's SHA-256 counter streams: target generation (roles `curve`,
`generator`, `target`), and the collect seed (`ladder-collect`). Factor base,
line order and splitting use the driver's seeded PRNGs from the collect seed,
as in every earlier round. There are no arms, so nothing is paired.

## 5. Controls (any failure means STOP; no analysis)

- **SOURCES:** every file in `SOURCES.sha256` checks.
- **Generator:** its hash is the run-1 hash, and run 1's public inputs match
  run 1's `RAW.sha256`.
- **PC:** on the first two run-1 targets at p = 1009, the ladder binary's
  relations, front, descent and linear-algebra costs equal the quadtab run's
  arm B values in `../quadtab/runs/results.tsv`.

## 6. Endpoints (`analyze.py`)

For each phase in {relations, linear algebra, factor base, descent, front (all
phases except descent), total}:

- **α**: the least-squares slope of ln(mean cost) on ln(mean l) over the sizes
  with at least 12 successful targets;
- **α@top**: the local slope between p = 1009 and p = 1511.

Each has a stratified bootstrap 95% interval (targets resampled within size;
20,000 resamples, seed 20261208). Each interval is classed against 1/3 and
against 1/2 as BELOW (upper limit under), ABOVE (lower limit over), or
CONSISTENT. α\* is the largest point α among relations, linear algebra,
factor base and descent.

Per size the analysis also gives:
- the mean costs, the phase shares, the mean CPU time, the line count and the
  rank;
- the distance to rho: Σ total / Σ rho_model, where rho_model is
  `4.579e8 · sqrt(l / l50) · price`, with the registered price (338,229
  bitops per step) and the Karatsuba-model price (213,699). These are
  `e2e-l1c1/compose.py`'s constants. bitop/v1 prices a product of numbers
  below 2^11 the same at every size here, so the per-step price does not
  change across the ladder.

Fewer than 3 usable sizes gives `INSUFFICIENT`.

There is no pass or fail: this is the distance remaining, per phase. §5a
forbids ranking against rho: the rho side is a model, and both sides are lower
bounds.

## 7. Pre-freeze checks

- The dev runs above, and the PC check on t0000.
- **Smoke test.** The runner was exercised from a scratch copy with the
  SOURCES check off, the nonce record stubbed, the dev nonce
  `SMOKE-NOT-A-BEACON` and one index. PC passed, and all four sizes were
  rank-ready at index 0. CPU was 8 s at p = 383, 23 s at 661, 34 s at 1009
  and 62 s at 1511, so 24 indices should take about 50 minutes.
  `analyze.py` was exercised on synthetic rows derived from the smoke rows.
  All of this data is discarded [pcc:unverified].

## 8. Commands

```
S1=<l1c1-cost run-1 scratch> S=<empty dir> bash run.sh
```

Local only, with the build at `-j 1`. There is no paid compute; the only
network use is the drand fetch.
