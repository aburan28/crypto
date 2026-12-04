# nagao-nof4: the pruned F4 replay with a per-replay span check (frozen protocol; primary arm C)

Lane `nagao-nof4`, 2026-12-04. **Frozen.** The commit that first adds `SOURCES.sha256` at this
path freezes the protocol. The coordinator generates `SOURCES.sha256` at the freeze, before any measured data.
Every number in this file is [pcc:unverified]. The development record is `dev/README.md`, and the red-team
review is `dev/REDTEAM.md` (findings F1 to F10).

## 1. Lead and evidence before the freeze

- **v3 (dev).** Pruning the 28 trace rows that were dead on the certification replays, plus skipping the
  back-substitution of the 61 pivot rows that F4 discards, gave R_nagao 0.806 on t0000–t0011 (`dev/README.md`).
- **The red team's main finding (F1).** "Exact" rested on the unproved assumption that 3 agreeing replays give
  the generic ranks. The rank check cannot see a full-step rank above the certified rank.
- **v4 (dev, t0000–t0002, `dev/README.md` section 7, `dev/compare-v4.json`).** v4 adds a sound per-replay
  span check (section 5), the F9 fix, run records (F2), basis hashes and a shadow replay (F1). Results:
  - Every det field except `counted` is identical across arms. Arm A's det is byte-identical to the frozen
    det, `counted` included, on the dev and the freeze-candidate builds alike.
  - Per-replay basis hashes are equal across the arms, and every shadow hash equals its pruned hash
    (2,674 pruned replays compared).
  - With k = 6, **R_nagao is 1.0247 and R_descent_window 1.0208**. The check is 21.4% of the pruned arm's
    Nagao cost.
  - The cost is about linear in k: R_nagao 0.805 at k = 0 (v3 without a check), 0.847 at k = 1 and 0.989
    at k = 5.
  - One combination costs about 0.036 of arm A's Nagao: one pass over the step's reducer block.
  - Every one of the 17 redone steps reached the certified rank in full, and no span check failed.
- **Arm C, found while measuring v4.** The back-substitution skip needs no certification and no span check:
  `back(i)` reads only forward rows. On its own (`F4_BACKSKIP=1`, no row pruning) it gives
  **R_nagao 0.9434 and R_descent_window 0.9522**, with every det field identical and every basis hash equal.
- **Prediction made before the data** [pcc:unverified]:
  - Arm B INCREASES, with R_nagao about 1.02 to 1.03 at every size.
  - Arm C REDUCES, with R_nagao about 0.94 and R_descent_window about 0.95 at p1009.
  - End to end at p1009, arm C is about 0.98 to 0.99 with either cited descent share (section 7).
  - The verdict comes from the rule, not from this prediction.

**Coordinator decision at freeze (2026-12-04).** Arm C is the primary arm, because it is the only part of the
pruning that is exact without a certificate. Arm B is kept as the negative control of the span check: it
measures what the sound certificate costs. The dev numbers above came from t0000–t0002 and t0000–t0011,
none of which is in this run's target set.

### Sources checked

research-kb could not be queried from this container: `scripts/research-kb status` prints "no executable
found", and no research-kb MCP tool is exposed to this session. So there is **no research-kb receipt** (no
`source_id`). These queries must be run, and their receipts added before the freeze:

- "F4 trace replay zero reduction certificate probabilistic"
- "Traverso tracer F4 modular Groebner basis check"
- "Faugere Lachartre back substitution discarded rows"
- the negative form, "pruned F4 replay span check not tried"

As a substitute, not a knowledge-base receipt, the repository was searched with `rg` for "span check",
"zero reduction", "tracer" and "back-substitution". No hit outside this lane records either change as
tried. REDTEAM F6 classes both changes as standard F4 engineering (Joux–Vitse, ePrint 2010/157, and
Faugère–Lachartre).

## 2. The change (`build/patches/`, all behind environment flags)

`build/patches/*.py` are byte copies of `dev/patches/*.py`. `build/build.sh` applies them in this order to the
frozen l1c1-cost tree's `f4_fp.rs`, and only after checking that file's hash
(`bcb86ec1…`, `../l1c1-cost/runs/build.log` line 9):

1. `stepstat`, inert without `F4_STEPSTAT`.
2. `prune`, `prune_diag`, `prune_done`, `prune_redo` and `backskip`: v3, as reviewed in `dev/REDTEAM.md`.
3. `spancheck` (v4):
   - the span check (section 5);
   - the F9 fix: `rref32_deferred` takes `BACK_KEEP` at entry, and `PRUNE_DONE` is cleared after symbolic
     preprocessing;
   - a `PRUNE redo-full` log line with the full-step rank after every redo (F1, F4);
   - the `PRUNE_OFF` gate.
4. `shadow` (v4):
   - `F4_BASIS_HASH=<file>` appends one line per replay: the ordinal, the pruned flag, the redo and check
     counts, and an FNV-1a 64 hash of the returned basis.
   - `F4_PRUNE_SHADOW=1` runs the same replay unpruned before the counted one and appends its hash. The
     shadow run is uncounted: `jv_bitops` is off for it, and the F4 counters are restored after it.
5. `backskip_only` (v4): `F4_BACKSKIP=1` turns on the back-substitution skip without any row pruning.

The patched `f4_fp.rs` hash is `b924f53a…` (`run.sh` checks it). The driver is the committed frozen
`../l1c1-cost/l1c1_cost.rs` (`2cac7460…`), unpatched. With no `F4_*` flag set, the binary reproduces the
frozen counted and wall dets byte for byte (section 8).

**The back-substitution skip needs no check.** In `rref32_deferred`, `back(i)` reduces row i only by
`known[i+1..]`, the forward rows, and writes into a new vector. A skipped row is returned as its forward row.
The skipped rows pivot on an lcm column (`input_lm`), and the new-polynomial filter
(`if input_lm[free_cols[c]] continue`) discards them. So every kept row is the same.

## 3. Design

- **Build.** `build/build.sh`:
  - the l1c1-cost assembly from commits (`../l1-steps-2-3/build/fetch.sh` and `assemble.py`, the l1c1-cost
    `overlay_counted.py` and `Cargo.toml.in`);
  - then the nine patches;
  - then three builds at `-j 1`: `nof4_counted` (`--features counted`, HOOKS=1), `nof4_wall` (the frozen
    linear stage, HOOKS=0), and `nof4_counted_ladder`.
  - `nof4_counted_ladder` is the counted build with the driver passed through the committed
    `../ladder/build/patch_ladder.py`. The frozen driver refuses any p other than 1009, so the ladder rows
    run on it. The p1009 strata use `nof4_counted`.
- **Arms.** One binary per stratum for all arms:
  - **A**: no `F4_*` flag.
  - **B**: `F4_PRUNE=3 F4_PRUNE_CHECK=6 F4_PRUNE_SEED=<per target>`.
  - **C**: `F4_BACKSKIP=1`.
  - Arm l1c1, `NCAP` 8192, stream seed = collect seed (as `dev/runarm.sh`).
  - Every counted run also sets `F4_BASIS_HASH`, which is uncharged; arm A with it is byte-identical to the
    frozen det.
- **Targets (236).**
  - **heldout-1009**: the frozen l1c1-cost targets t0012–t0127 (116). Their statedir inputs, frozen dets and
    `public.json` are checked against `../l1c1-cost/runs/RAW.sha256.part*`, whose part hashes are in
    `COMMIT.sha256`. t0000–t0011 were the development set, and they are excluded.
  - **fresh-1009**: 24 cold targets.
    - Generated by the hash-checked l1c1-cost generator with the nonce
      `NF = SHA-256("isogeny-labs/crypto/nagao-nof4/fresh/v1" ‖ 0x00 ‖ SHA-256(SOURCES.sha256))`, so they
      are fixed by the freeze and unknown before it.
    - Indices 0..63 are taken in order. Each must pass `../l1c1-cost/check_unseen.py`, then
      `l1c1_cost_frozen prepare`, rank-ready. The first 24 are kept, and every refusal is recorded.
    - Collect seed: `gen seed --nonce NF --p 1009 --index i --role nof4-collect`.
  - **ladder**: the 96 ladder rows (p = 383, 661, 1009 and 1511, 24 each), in the ladder's order. Their
    statedirs are checked against the ladder RAW list, and their publics against the ladder `results.tsv`.
    Collect seed role `ladder-collect` with the ladder nonce, as in `../lacscale/`. These statedirs come
    from the ladder build's `prepare`. Arm l1c1 ran on p383 t0000 in the pre-freeze check.
- **Shadow subset (20 targets).** t0012–t0023, the first 4 fresh targets, and index 0 of each ladder prime.
  Each runs SB (arm B with `F4_PRUNE_SHADOW=1`) and SC (arm C with it).
- **Seed manifest** (`out/seeds.kv`, `out/seeds.tsv`; policy `isogeny-labs/experiment-seeds/v1`):
  - Master: `M = SHA-256("isogeny-labs/crypto/nagao-nof4/v1")`.
  - Span-check stream `nof4-spancheck/v1`:
    - The per-target seed is the first 8 bytes, as 16 hex digits, of
      `SHA-256("nagao-nof4/spancheck/v1" ‖ 0x00 ‖ M ‖ 0x00 ‖ stratum ‖ 0x00 ‖ public_sha256)`.
    - In the binary, coefficient (replay ordinal n, step s, combination j, pruned row i) is
      `sm(sm(sm(sm(sm(seed ⊕ D) ⊕ n) ⊕ s) ⊕ j) ⊕ i) mod p`, with sm the SplitMix64 output function and
      D = `0x6e6f663473706e61`.
    - This is an algorithm-internal stream of arm B only, keyed by target and logical position. It does not
      depend on scheduling.
  - Workload streams (collect and stream seeds) are shared by all arms.
  - Wall order: each (target, round) shuffles [A, A2, B, C] with Python `random.Random`, seeded by the
    integer of `SHA-256("nagao-nof4/wall-order/v1|target|round")`.
  - Bootstrap seed: 20261204.
- **Execution route.** The experiment director freezes it in the task card. The lane's earlier frozen runs
  were local, one process at a time, under the shared heavy-process lock, with no paid compute. The
  repository default is isolab-eks, so a local route needs the owner's agreement.

## 4. Gates (any failure means STOP; no verdict)

- **CUSTODY.** The l1c1-cost RAW parts match `COMMIT.sha256`, and every held-out input matches the RAW list.
  The ladder RAW list matches its digest, and its outputs and publics match. The generator and the prepare
  binary match the l1c1-cost `build.log`. The patched `f4_fp.rs` is `b924f53a…`.
- **REPRO.** On every held-out target, arm A's counted det is byte-identical to the frozen
  `arm-l1c1.primary.counted.det.json`, `counted` included.
- **IDENT.** On every target, arm A's det has 27 keys, and arms B and C equal A in every key except `counted`.
- **HASH.** On every target, the per-replay basis hashes are equal across A, B and C (ordinal and hash
  columns).
- **SHADOW.** On the shadow subset, SB and SC dets are byte-identical to B and C. Every shadow hash equals its
  run's hash, so bases are compared on every replay, including residuals with no F_p root.
- **REDO.** In every B log, the number of `PRUNE redo-full` lines equals the number of rank redos plus span
  redos. So every span-check failure is accepted only through a full redo of its step.
- **CAP.** The total number of span checks over all B executions (counted, shadow, and the wall rounds
  counted as 5 times the counted B checks of the wall targets) is at most 2,000,000.
- **WALL.** Every wall det (A, A2, B, C) is byte-identical to the frozen `arm-l1c1.primary.wall.det.json`.
- **Exits.** Every run exits 0.

**Flagged, not stopping:** a B log whose certification line differs from
`97 of 125 trace rows live, ranks [3, 17, 27, 23, 18, 9]` is listed (F1). So are the re-certification
counts.

## 5. The span check and its error bound (REDTEAM F1)

- **What is checked.** After a pruned step passes the rank check, k combinations of its skipped pair rows are
  reduced top-down against three sets of rows:
  1. the pruned step's reducer rows;
  2. its RREF rows (forward rows included);
  3. for a monomial outside the pruned matrix, the reducer that symbolic preprocessing would choose (the first
     alive divisor).

  A pair-row leading monomial, live or pruned, has no reducer, as in the unpruned step. Any nonzero remainder
  redoes the step with every trace row.
- **Why this suffices.** If every pruned row lies in span(pruned step rows) + span(the reducers the unpruned
  step adds), then:
  - those extra reducers lead on columns outside the pruned matrix;
  - by the leading-term argument, the unpruned step's free part equals the pruned one;
  - so its RREF rows, and hence its new polynomials, are identical.
- **Error.** If a pruned row lies outside the span, one combination misses it with probability at most
  1/p + 2⁻⁶⁴, under the model that the stream's outputs are independent uniform 64-bit words. A step check
  misses with probability at most (1/p + 2⁻⁶⁴)^k.
- **k = 6 at every size.** With the CAP of 2·10⁶ checks and p ≥ 383, the union bound over every check of the
  protocol is ≤ 2·10⁶ · 383⁻⁶ ≈ 6.3·10⁻¹⁰ ≤ 10⁻⁹. The expected count is about 7.5·10⁵ checks: 3.95 per pruned
  replay at p1009 in dev, giving about 2.4·10⁻¹⁰. `analyze.py` reports the bound over the checks actually run.
- **Cost.** Every check operation is charged with the replay's prices:
  - multiply-adds as row ops, dense over the RREF row tail as `add_lazy` charges them;
  - monomial-table lookups as probes;
  - monomial products, heap moves and reducer searches as words;
  - coefficient draws as RNG words.
- **What the check does not cover.** The trace replay of arm A itself drops the rows that were useless on the
  learning residual, under the same kind of assumption. That is the baseline, unchanged by this protocol.

## 6. Wall section (REDTEAM F3)

- **Runs.** `nof4_wall` (HOOKS=0, `F4_BASIS_HASH` unset) on t0012–t0035, in 5 rounds. Each round runs A, A2
  (an A/A repeat), B and C in a seeded order.
- **Metric.** `thread_cpu_ns` from `time.json`. Paired ratio of sums over targets, with a target bootstrap.
- **A/A gate.** If the 95% interval of A2/A lies within (0.98, 1.02), the B and C wall verdicts use the
  section 7 rule, labelled indicative. Otherwise they are NOT-RESOLVED.
- **Host.** Not isolated, so every wall result is indicative. Dev wall times at t0000 were 1.34 s (A),
  1.51 s (B) and 1.41 s (C). That is one unrepeated run, so not evidence.

## 7. Endpoints and decision rule (`analyze.py`)

- **Pairing and bootstrap.** Paired by target. A stratified bootstrap resamples targets within six strata:
  heldout-1009, fresh-1009 and ladder-383/661/1009/1511. It uses 20,000 resamples and seed 20261204. Output
  schema `nagao-nof4.analysis/v1`, tagged `"pcc": "unverified"`.
- **Primary: `R_nagao_C`** = Σ nagao(C) / Σ nagao(A) over all 236 targets. The rule, as in lacscale:
  - MATERIAL-REDUCTION if U < 0.8;
  - else REDUCES if U < 1.0;
  - else INCREASES if L > 1.0;
  - else INCONCLUSIVE.

  Here L and U are the 95% bootstrap limits.
- **Secondary.**
  - `R_descent_window_C`, `R_nagao_B` and `R_descent_window_B`, each with the same rule, pooled and per
    stratum.
  - `R_total` per stratum: front from each statedir's `pipeline.summary.json` plus the window.
  - Counted CPU ratios, indicative only.
- **End to end (F8).** Three forms are reported:
  - from `../e2e-l1c1/compose.per-target.json` on the held-out targets, its front plus each arm's window
    (its `descent_l1c1` must equal arm A's window);
  - with the descent share 31% (`../SUMMARY.md`, round 10 line 316, after later front reductions);
  - with the descent share 15.9% (`../e2e-l1c1/README.md`).

  The last two use R_e2e = 1 − s·(1 − R_descent_window).
- **Distance to rho.** The distance per stratum, as in lacscale and ladder amendment 1, priced at bits(p) with
  the registered and Karatsuba models. Both sides are lower bounds, so this is the distance remaining, not a
  ranking (§5a).
- **Span check.** Counts of checks, redos and re-certifications, the flagged masks, and the union bound over
  the checks run.
- **Block Wiedemann (F5).** Unresolved, not negative. Its own costs give a ratio of 0.857 to 1.036 against
  Krylov plus BM, with break-even at a matrix BM of 7.4e4. This protocol does not measure it. The next
  experiment is a count-only matrix-BM prototype on t0000's six sequences.

## 8. Pre-freeze checks

All of these are [pcc:unverified] and discarded.

- **Freeze-candidate build.** `build/build.sh` with a reused cargo target took 2 min 22 s. It produced
  `f4_fp.rs` `b924f53a…`, `nof4_counted` `f9fa6732…` and `nof4_wall` `cc98ff1f…`. With the ladder build
  added it also produced `l1c1_cost_ladder.rs` `3ea153ed…` and `nof4_counted_ladder` `8f53edaf…`.
- **Smoke of `run.sh`.** A reduced copy (t0012–t0013, one fresh target, ladder index 0 at each prime, wall
  2 targets × 2 rounds, sources check bypassed) ran end to end in about 6 min, build included. Every gate
  passed and `analyze.py` ran. The numbers are in `dev/README.md` section 7.4. The first smoke stopped at
  ladder p383 because the frozen driver refuses p ≠ 1009, which is why `nof4_counted_ladder` exists.
- **t0000–t0002 on that build.**
  - Arm A's counted det is byte-identical to the frozen det.
  - B and C differ from A only in `counted`, and their basis hashes are equal to A's.
  - C's `counted` equals the dev build's.
- **t0000 wall.** A's wall det is byte-identical to the frozen wall det, and B and C are byte-identical to A.
- **Ladder p383 t0000 (dev binary).**
  - Arm l1c1 ran to completion on 35 residuals.
  - It certified the same mask and ranks as p1009.
  - A and B agreed on every det key but `counted` and on all 34 basis hashes.
- **Smoke of `run.sh`** (scratch copy, SOURCES check bypassed, 2 held-out targets, 1 fresh target, the 4
  ladder index-0 rows, 2 wall targets × 2 rounds): see `dev/README.md` section 7.4.

## 9. Runtime estimate

| Step | Estimate |
|---|---|
| Custody | about 2 min |
| Two builds, `-j 1`, cold cargo target | about 10 to 15 min |
| Fresh targets: up to 64 candidates, about 43 s per `prepare` | about 20 to 25 min |
| Counted arms A, B and C: about 116k residuals at about 2.7 ms each per arm | about 16 min |
| Shadow subset | about 3 min |
| Wall: 24 targets × 5 rounds × 4 runs of 0.5 to 1.5 s | about 5 to 10 min |
| Analysis: 20,000 resamples | about 3 to 5 min |

**Total: about 1 to 1.3 h** on one core, under the heavy-process lock [pcc:unverified]. The residual count
per ladder target at p1511 is the largest uncertainty: NCAP is 8192, and dev measured up to 1,069.

## 10. Commands

```
S1=<l1c1-cost run-1 scratch> SL=<ladder run scratch> S=<empty dir> LOCK=<shared heavy lock> bash run.sh
```

## 11. Before the freeze (not done here)

- The coordinator generates `SOURCES.sha256` over `PROTOCOL.md`, `run.sh`, `analyze.py`, `build/build.sh` and
  `build/patches/*.py`.
- Record the research-kb receipts (section 1).
- A `bench.record/v1` record, the raw data in S3 by SHA-256, and a resume checkpoint (repository rules).
  `run.sh` keeps the per-run `run.json` records (binary SHA-256, `F4_*` values, det, log and hash-file
  SHA-256), which close REDTEAM F2.
- Not in scope, and still open: arm c1 (F10), an external msolve or Magma reference (F6), and block Wiedemann
  (F5).
