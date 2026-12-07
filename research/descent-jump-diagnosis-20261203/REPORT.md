# Two jumps in the binary 2LP Weil-descent line: one cause

2026-12-03 · branch `claude/descent-jump-diagnosis-20261203` · PR #6700 · study `bdj-20261203/v1`.

All measured numbers here are **[pcc:unverified]**: L0 producer evidence from one shared 4-vCPU / 15 GB container, no
second-host replay, no validation gate, nothing here is a leaderboard row. **Single target only**: every record is one
cold solve, or the relation phase of one cold solve, of one public Q.

## Result

- **Both jumps have the same cause: the small base was not a neutral subset.**
  - #5291 and #5301 took the small base as the first fs classes of #5253's factor-base enumeration. That enumeration
    walks the subfield V = F_{2^{n′}} by its span index over `gen::subfield_basis`, so the first fs classes are the
    elements of V of lowest polynomial degree: an F₂-subspace W_m (plus part of the next coset).
  - At n = 60 (irreducible x⁶⁰ + x + 1) and at n = 54 for D2's smaller base, that subspace lies inside the hyperplane
    Tr(x) = Tr(a). That hyperplane is the set of x-coordinates of halvable points, x(2E).
  - Every relation is P₁ ± P₂ ± P₃ = R with R ∈ ⟨G⟩. So the 2-part of P₃ is fixed by those of P₁ and P₂. If the whole
    small base sits in 2E, a row with two small summands has its third summand in 2E for certain.
  - That doubles the chance that the third summand is small. The prediction is full rows ×2.00 and 1LP rows ×0.840
    against independent classes. The measurement at n = 60 is ×1.99 and ×0.84.
  - The large-prime graph then splits: large classes outside 2E can only meet each other, never SV directly. The SV
    component shrinks (giant fraction 0.80 against 0.885) and the BFS paths to it lengthen (depth 35 against 18).
- **Jump A (D2S, n = 60) is this alignment.**
  - The census replays #5301's unchanged relation phase on its frozen cases and stops at the same checkpoint. Its
    as-run lane reproduces #5301's census bitwise on 12/12 cases.
  - Run on the same relations, a keyed-hash small base gives row weight **8.28** against 21.4. Cycles drop to
    6.53 / 21.5 (mean / max) and BFS depth to 17.8. That is the uniform simulation's 8.29 / 6.54 / 22 / 19.
  - A random F₂-subspace and the span of the *other* end of the basis give the same: 8.29 and 8.30. So it is not
    "subspaces" in general but this particular one.
  - The jump is in all four n = 60 cases (19.6–25.3) and in D2S23 at n = 60 too (18.9 against a hash 6.72). It is
    absent at every rung n = 45..57.
- **Jump B (D2, n = 54) is mostly the same alignment; the re-rooting forest is a constant penalty, not the jump.**
  - On the identical D2 relations, the as-run re-rooting forest reproduces #5291 on 6/6 cases.
  - Row weight on the same relations at n = 54:

    | small base | re-rooting forest | BFS forest |
    |---|---|---|
    | first-fs (as run) | 68 / 94 | 21.5 / 21.0 |
    | keyed hash | 16.0 / 16.0 | 10.6 / 10.6 |

  - At n = 51, where there is no alignment, the re-rooting forest gives 14 and BFS gives 9.6, with either base.
  - So the 14 → 81 jump disappears with the hash base (14 → 16). The re-rooting forest costs a steady ×1.5 over BFS,
    and amplifies the aligned case to ×3–4.5.
  - #5291's attribution of Jump B to the forest is therefore incomplete. #5301's light rows at n = 54 came from its
    larger fs, which is not aligned at n = 54 (class factor 1.001), more than from BFS.
- **Ruled out.**
  - *A 16-bit implementation bug.* No 16-bit type, mask, table or truncated id is on any column, vertex, queue or
    union-find path (`data/audit_16bit.txt`). D2S23 at n = 57 already ran with fs = 72k > 2¹⁶ and matched its
    simulation. The census lanes with fs = 72k–115k at n = 60 match the simulation whenever the base is not aligned.
  - *Percolation of the uniform graph.* The hash lane matches the simulation at n = 54, 57 and 60, and its mean 2LP
    degree (1.62) and giant fraction (0.885) move smoothly. The as-run lane's graph is not near a threshold. It is
    split by the 2-part classes.
  - *One curve or target.* All four cases at n = 60 and both at n = 54 (D2) show it. Every curve at these rungs has
    cofactor h = 4 and Tr(a) = 0.
- **The fix (keyed-hash small base) in the whole cold solve.**
  - At n = 60, D2SH/rho is **37.1 [32.3, 44.4]**, against #5301's D2S **62.5 [53.8, 74.7]**. D2SH/D2S on the same
    cases is 0.594 [0.558, 0.623].
  - At n = 54 and 57 nothing changes: 27.2 and 26.1, with D2SH/D2S 0.990 and 1.001.
  - With linear algebra free (u = 0), D2SH/D2S at n = 60 is 1.007. The whole gain is in the linear algebra.
  - The n = 57 → 60 step is now 1.42× in cost/rho, against 2.4× before.
  - All four preregistered predictions hold.

![census row weight and the gap to rho](figures/jumps.svg)

## What was run

Code: `harness/src/main.rs` and `harness/src/analysis.rs`. Reused unchanged by `#[path]`:

- #5253: field, curves, factor base, A1 stream, `resolve` and rho;
- #5261: `descent.rs`;
- #5291: `graph.rs` (`LpGraph`, the re-rooting forest);
- #5290: `sparse_la.rs`;
- #5301: `bfs.rs` (`BfsLp`).

The protocol is in [`PROTOCOL.md`](PROTOCOL.md) and [`protocol.json`](protocol.json):

- Part A (census) was frozen before any census data, in commit `c317f5ce9`.
- Amendment A1 (the class analysis) was added after the n = 60 census and is labelled post hoc.
- Part B (solves) was frozen before any solve data, in commit `89c5ef158`.

Hashes are in [`SEEDS.sha256`](SEEDS.sha256).

1. **Small-base orderings.** Each ordering relabels the classes `1..F`, with T staying column 0, and the small base is
   labels `1..fs`.
   - `first`: as run.
   - `hash`: ascending keyed SHA-256 `bdj-fbsub|n|ci|x`.
   - `rsub`: a random invertible F₂-linear map of the span coordinates, keyed `bdj-rsub|n|ci`.
   - `hisub`: the bit-reversed span index.

   The descent oracle only asks whether x is in the factor base, so relabelling changes nothing upstream of the graph.
   It is the same as running the solve on a permuted factor base, and `run_d2s_base` does exactly that.
2. **D2S census** (`census`). #5301's cases at n = 54, 57 and 60 (2 curves × 2 targets) run one relation phase, fed to
   one `BfsLp` per ordering. Each lane stops at #5301's first checkpoint with 2-core excess ≥ 1, where D2S calls the
   LA. Recorded per lane:
   - rows by number of large primes;
   - the membership histogram against Binomial(3, ρ);
   - the BFS census;
   - percolation statistics;
   - an `LpGraph` shadow at n ≤ 57.

   D2S23 was run the same way at n = 57 and 60 with `first` and `hash`.
3. **D2 census** (`d2census`). #5291's D2 cases at n = 51 (4) and 54 (2) run for exactly the record's number of
   targets. The relations are fed to `LpGraph` and to `BfsLp` (built once at the end), for `first` and `hash`.
4. **Geometry** (`geom`) and **classes** (`classes`, amendment A1).
   - `geom`: where the first-fs set ends in the span enumeration, for n = 45..60 and all three rules.
   - `classes`: the 2-part class of every factor-base class, from [ℓ]P. It is checked against the halving criterion
     Tr(x) = Tr(a), with 0 mismatches on all curves. It also gives the small base's class mix and the model's full /
     1LP factors.
5. **Cold solves** (`solve`, part B).
   - Arm D2SH: the D2S rule with the hash base, at n = 60, 57 and 54. Full verification and #5301's matched rho
     records.
   - Control D2Sfirst at n = 48: must reproduce #5301.

## Census (part A)

Means over cases. "obs/exp" is relative to Binomial(3, ρ) with ρ the empirical small share. Full table:
[`data/census_summary.md`](data/census_summary.md). [pcc:unverified]

| n | lane | full | 1LP | full obs/exp | 1LP obs/exp | row weight | cycle mean / max | BFS depth | SV-comp. giant frac. |
|---|---|---|---|---|---|---|---|---|---|
| 54 | first (as run) | 3788 | 30603 | 0.98 | 1.00 | 6.05 | 4.42 / 14.8 | 12.0 | 0.946 |
| 54 | hash | 3854 | 30522 | 1.00 | 1.00 | 6.04 | 4.43 / 14.5 | 12.2 | 0.945 |
| 54 | uniform sim. | 3861 | 30682 | — | — | 6.05 | 4.44 / 15 | 16 | — |
| 57 | first (as run) | 3439 | 42772 | 1.00 | 1.00 | 7.08 | 5.39 / 18.5 | 14.0 | 0.918 |
| 57 | hash | 3369 | 42662 | 0.98 | 1.00 | 7.09 | 5.39 / 19.2 | 14.8 | 0.918 |
| 57 | uniform sim. | 3430 | 42496 | — | — | 7.10 | 5.40 / 17 | 14 | — |
| 60 | **first (as run)** | **6129** | **48782** | **1.99** | **0.84** | **21.38** | **21.58 / 54.5** | **34.8** | **0.798** |
| 60 | hash | 3161 | 58496 | 1.02 | 1.00 | 8.28 | 6.53 / 21.5 | 17.8 | 0.885 |
| 60 | rsub | 3175 | 58425 | 1.02 | 1.00 | 8.29 | 6.54 / 22.5 | 17.5 | 0.885 |
| 60 | hisub | 3157 | 58338 | 1.01 | 1.00 | 8.30 | 6.54 / 21.5 | 18.0 | 0.885 |
| 60 | uniform sim. | 3101 | 58379 | — | — | 8.29 | 6.54 / 22 | 19 | — |
| 60 (D2S23) | first (as run) | 17644 | 68152 | 2.00 | 0.72 | 18.89 | 18.54 / 44 | 29.2 | 0.774 |
| 60 (D2S23) | hash | 9038 | 96320 | 1.01 | 1.00 | 6.72 | 5.05 / 18.5 | 14.5 | 0.928 |
| 60 (D2S23) | uniform sim. | 9006 | 96369 | — | — | 6.72 | 5.05 / 17 | 15 | — |

**Re-rooting forest at D2S's fs.** The `LpGraph` shadow on the as-run lane at D2S's larger fs gives weight 7.54
(n = 54) and 9.34 (n = 57), against BFS 6.05 and 7.08. The forest penalty is again about ×1.25–1.3.

**Class model** (`data/classes.jsonl`). It predicts the full-row factor of the as-run small base (P₁, P₂ uniform, P₃'s
2-part forced):

- **2.00** at n = 60 for all three rules, and for D2 at n = 54;
- 1.02 for D2S23 at n = 54;
- 1.00 everywhere else on n = 45..60;
- 1.00 for the hash, rsub and hisub bases everywhere.

At those rungs the as-run small base contains no class whose 2-part has order 4. Measured full factors: 1.97–2.02 at
n = 60 (D2S, D2S23) and 1.93–1.97 for D2 at n = 54.

**Geometry** (`data/geom.jsonl`). At n = 60 under D2S, 91% of the first-fs set is the clean subspace W₁₇ (codimension 3
in V). But the same shape occurs at n = 54 and 57, where nothing happens. What matters is not closeness to a subspace or
fs crossing 2¹⁶. It is whether the subspace sits inside ker(Tr), which depends on the defining polynomial:

- for x^n + x + 1, Tr(t^i) = 0 for 1 ≤ i ≤ n − 2;
- Tr(1) = n mod 2, which is 0 at even n.

## Cold solves with the hash base (part B)

Arm D2SH is #5301's D2S rule unchanged except that the small base is the keyed-hash ordering. Same relation stream,
same rho records (64 per rung, 16 seeds per case). Cost/rho is the ratio of means with a 95% hierarchical bootstrap
(curves, targets, rho seeds; 10000 draws at s=1, u=1). D2SH/D2S is paired per case against #5301's records.
`data/summary.json`. [pcc:unverified]

| n | cases | D2SH/rho (s=1,u=1) | D2SH/D2S (#5301) | D2S/rho (#5301) | row weight | cycle mean / max | BFS depth | LA/fs² | rel/rho | wall s |
|---|---|---|---|---|---|---|---|---|---|---|
| 54 | 4 | 27.2 [23.1, 33.3] | 0.990 [0.981, 1.001] | 27.5 [23.5, 33.0] | 6.04 | 4.43 / 14 | 12.2 | 9.0 | 8.8 | 105 |
| 57 | 4 | 26.1 [23.2, 30.2] | 1.001 [0.999, 1.005] | 26.1 [23.1, 30.0] | 7.09 | 5.39 / 19 | 14.8 | 14.1 | 7.5 | 311 |
| 60 | 4 | **37.1 [32.3, 44.4]** | **0.594 [0.558, 0.623]** | 62.5 [53.8, 74.7] | 8.28 | 6.53 / 22 | 17.8 | 20.6 | 10.1 | 944 |

Cost band at n = 60 (D2SH/rho, D2SH/D2S):

| band | D2SH/rho | D2SH/D2S |
|---|---|---|
| s=1, u=0 | 10.0 | 1.007 |
| s=1, u=0.1 | 12.7 | 0.837 |
| s=1, u=1 | 37.1 | 0.594 |
| s=0.25, u=0 | 10.5 | 1.007 |
| s=0.25, u=1 | 43.9 | 0.584 |

Outcomes of the predictions:

- **P1 holds.**
  - All 16 solves are correct and verified, with 0 LA-row failures and 0 shadow mismatches.
  - D2Sfirst at n = 48 equals #5301 on 4/4 cases.
- **P2 holds.**
  - Row weight 8.28, cycle mean 6.53, BFS depth 17.8.
  - LA/fs² is 20.6, in [15, 28].
  - D2SH/D2S is 0.594, in [0.45, 0.70].
  - D2SH/rho is 37.1, in [25, 45].
- **P3 holds.**
  - D2SH/D2S is 0.990 at n = 54 and 1.001 at n = 57, both in [0.85, 1.15].
  - The D2SH/rho CIs overlap #5301's.
- **P4 holds.**
  - Cost/rho grows 1.36× from n = 54 to 60 and 1.42× from 57 to 60, within the 1.6× limit.
  - #5301 had a 2.4× step at 57 → 60.

The remaining n = 60 excess over n = 57 (37.1 against 26.1) is in the LA: LA/fs² goes from 14.1 to 20.6, with row
weight following the uniform simulation's smooth 7.1 → 8.3. The relation phase relative to rho (rel/rho 10.1) is on
#5301's trend.

## Verification

- **All solves correct:** 16/16 cold solves (12 D2SH, 4 D2Sfirst) are correct and verified, with [d]G = Q and
  d = d_true. None is capped.
- **LA rows:** all 619,543 LA rows were group-law checked, with 0 failures.
- **Shadow:** the `LpGraph` shadow made 548 comparisons at n ≤ 57, with 0 mismatches.
- **Positive control (D2Sfirst, n = 48):** equal to #5301's D2S record on 4/4 cases, in every field except
  `wall_ns`, `check_wall_ns` and the added `small_base` and `note` keys.
- **Census positive controls:** reproduced bitwise on 12/12 D2S, 8/8 D2S23 and 6/6 D2 cases.
- **Replay:** n = 57, ci 0, ti 0 rerun from the frozen manifest (`run.sh replay`, `data/replay_solve.jsonl`). It is
  identical to its `runs_solve.jsonl` record except for wall times.
- **Binary:** the run binary's sha256 `e35c884f…` matches `SEEDS.sha256` both before and after the container restart.
- **Halving criterion:** the class computation agrees with Tr(x) = Tr(a) on every factor-base class, with 0 mismatches.

## Deviations

1. **Amendment A1 is post hoc.** The class analysis was not preregistered: it was added after the n = 60 census
   pointed at the base. It is deterministic and only explains the census, which was itself preregistered.
2. **Container restart.** It killed the first part B process before any record was written (0 lines). The run was
   restarted from the same frozen manifest and binary (`data/run_manifest.txt`), so there was no overlap to compare.
3. **Analysis input.** The frozen `analyze` asserts 16 rho seeds per case, and the n = 48 control has no rho
   references. So `analyze` was run on the 12 D2SH records only (`jq 'select(.arm=="D2SH")'`). The control was checked
   bitwise as above. The binary was not changed.
4. **Build output in the branch history.** Commit `89c5ef158` accidentally included ~44 MB of ignored `harness/target*`
   and `scratch` build output, because `git add -f` was used on the directory. It is untracked again in `3960c109d`
   and `96d38ba6a`. A history rewrite (force-push) was refused by the permission system and was not attempted another
   way. The branch should be squash-merged or rewritten by the owner.
5. **Python** was used only to edit source and text (a few `python3` string replacements in `main.rs` and
   `ACTIVE.md`). All analysis is in Rust (`bdj_harness census-summary | analyze`); jq was used for inspection and
   filtering.

## Not done

- **Measurement infrastructure:** isolab/L2, bench.record, S3, `.resume/`, VALIDATION.json, leaderboard and
  `benchmarks/` rows, and a pcc claim, as for #5291 and #5301.
- **Conductor** is not installed. **research-kb** was not reachable from this session, so there is no prior-art
  receipt.
- **Not rerun:** D2 with the hash base as a full cold solve, and n > 60.
- **Not tested:** a 2-part-aware small base (one balanced across E/hE classes on purpose) beyond the keyed hash.

## Reproduce

    cd harness && CARGO_BUILD_JOBS=3 cargo build --release      # sha256 in SEEDS.sha256
    cd .. && ./run.sh census && ./run.sh solve && ./run.sh replay
    harness/target/release/bdj_harness geom data/geom.jsonl 45 48 51 54 57 60
    harness/target/release/bdj_harness classes data/classes.jsonl 45 48 51 54 57 60
    P=../binary-descent-2lp-sparse-20261127/data; harness/target/release/bdj_harness census-summary data/census_d2s.jsonl \
      data/census_d2s23.jsonl data/census_d2.jsonl $P/runs_d2s.jsonl ../binary-descent-2lp-20261127/data/runs_d2.jsonl \
      $P/predict.jsonl $P/predict23.jsonl data/census_summary.json data/census_summary.md
    mkdir -p scratch && jq -c 'select(.arm=="D2SH")' data/runs_solve.jsonl > scratch/runs_d2sh.jsonl
    harness/target/release/bdj_harness analyze protocol.json scratch/runs_d2sh.jsonl $P/runs_d2s.jsonl data/rho_ref.jsonl \
      data/summary.json figures/jumps.svg
