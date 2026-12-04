# relcut: the crossmul cut in candidate peeling (frozen protocol)

Lane `relcut`, cube-root item 3, 2026-12-04. **Frozen.** The commit that first adds `SOURCES.sha256` at
this path freezes this protocol; the coordinator generates `SOURCES.sha256` at the freeze, before any
measured data. Every number in this file is [pcc:unverified]. The development record is `dev/README.md`
and the red-team review is `dev/REDTEAM.md` (conditions F1 to F5), which this protocol answers.

## 1. Lead and evidence before the freeze

The relation-collection candidate loop inverts one `F_{p^2}` element per peeled base root, to form
`y = -a(x)/c(x)` for the ordinate test `y == +-b.y`. Because `c(x) != 0` is asserted just above, the same
decision is `-a(x) == +-b.y*c(x)` by one cross-multiplication and no inverse. `CROSSMUL=1` takes that
no-inverse path; `CROSSMUL` unset reproduces the frozen qsplit peeling path. bitop/v1 prices one
`field_inv` at `2*bits(p)` field multiplies (bitops.rs), so the removed inversions are a real algorithmic
cut, not an accounting change [pcc:unverified].

- **Dev A/B** (`dev/README.md`, `dev/compare.json`) [pcc:unverified, discarded]. On the l1c1-cost frozen
  p1009 inputs t0000 and t0001, counted relations-phase bitops fell to R_relations 0.986 and 0.984
  (mean 0.985); `dexact.jsonl`, `quotient.json`, the factor base and the chain were byte-identical to arm
  A, and arm A equalled the frozen qsplit relations to the byte.
- **Red-team reproductions** (`dev/REDTEAM.md`) [pcc:unverified, discarded]. Fresh t0002 (0.98562) and
  t0050 (0.98635); four p1009 targets span 0.98445 to 0.98635.
- **Prediction made before the data** [pcc:unverified]: R_relations about 0.985 at p1009, and expected to
  vary across the ladder because `fp::inv` scales with `bits(p)` and the merged rounds vary with `p`. The
  verdict comes from the rule (section 5), not from this prediction.

These dev targets (t0000, t0001, t0002, t0050) are not excluded from the run; they are kept as paired
ladder-free p1009 rows and **marked** `dev=1` in `out/results.tsv`, and the analysis reports
`R_relations` both pooled and with the four marked rows removed (`R_relations_no_dev`).

### Sources checked (F5, recorded blocker)

research-kb and the lead atlas could not be queried from this container: a tool search exposes no
research-kb MCP tool, `scripts/research-kb status` finds no executable, and the atlas tool is not present.
So there is **no research-kb receipt** (no `source_id`) for this protocol, and no novelty claim is made
here. The queries that must be run, and whose receipts must be added before the freeze, are:

- "candidate ordinate check cross-multiplication remove inverse index calculus"
- "elliptic curve point peeling F_p2 inversion avoid division"
- "Montgomery batch inversion relation collection sieve"
- the negative form, "crossmul candidate peeling inverse not tried"

As a substitute, not a knowledge-base receipt, the repository was searched with `rg` for the candidate
ordinate inverse. No hit outside this lane records the cross-multiplication of the peeling ordinate test
as tried; `invtab` (round 11) removed a different inverse (the line sieve's batched `1/(2a)` table), so
crossmul stacks on it without double counting (`dev/REDTEAM.md`).

## 2. The change (`build/patches/crossmul.py`, active only with `CROSSMUL=1`)

`build/patches/crossmul.py` is a byte copy of the reviewed `dev/patches/crossmul.py`
(sha256 `27b7081ba9603ac343e498de3bd4d78739ef41e2a480c5d823ff5b95895ea52f`). It patches
`src/run50/jv_extension_deferred_pair_dlp.rs`. `build/build.sh` applies the full merged chain
relroots..qsplit first, then crossmul, and refuses to continue unless the patched sources match the
reviewed dev build (section 3).

- **Exactness** (`dev/REDTEAM.md`, verified-sound 1). The zero-denominator guard sits before the
  `crossmul_on()` branch, so both arms reach the sign block only when `den != 0`; `F_{p^2}` is a field, so
  multiplication by `den` is a bijection and `-a(x)/den == +-b.y  <=>  -a(x) == +-b.y*den` is exact.
  Acceptance sets and sign order coincide on every branch, so the accepted relation set, the factor base
  and the chain are byte-identical [pcc:unverified].
- **Mechanism (F4).** Per peeled root, **both arms do one `f.mul`, so it cancels; arm B omits the `f.inv`
  entirely** (`count(21)`, a global `FieldInv` priced `2b*add(b)` and one `FieldAdd`). `crossmul_on()` is a
  `OnceLock` env read and charges zero counted work, so arm A's counted det is unchanged.

## 3. Design

- **Build (`build/build.sh`).** The l1c1-cost assembly from commits (`../l1-steps-2-3/build/fetch.sh` and
  `assemble.py`, the l1c1-cost `overlay_counted.py` and `Cargo.toml.in`), then the ten merged patches
  (`relroots frobsplit invtab fdsq lasmall divlead quadtab fqkara qsplit`), then `crossmul.py`. The build
  pins the patched sources to the reviewed dev build before compiling: `jv_extension_deferred_pair_dlp.rs`
  `f776b8d1...`, `jv_sieve.rs` `7c24046f...`, `jv_cover.rs` `dd1229a6...` (`dev/build.sha256`). It then
  produces two binaries from the one patched tree:
  - `relcut_prepare`, the frozen l1c1-cost driver, which admits `p = 1009` only, for the held-out cohort;
  - `relcut_prepare_ladder`, the driver through the committed `../ladder/build/patch_ladder.py`
    (`l1c1_cost_ladder.rs` `3ea153ed...`, `p <= 2039`), for the ladder rows, exactly as `../nagao-nof4/`
    builds `nof4_counted_ladder`.
- **Arms (one binary per stratum, same patched tree).**
  - **A**: `CROSSMUL` unset, flags `RELROOTS=1 FROBSPLIT=1 INVTAB=1 FDSQ=1 LASMALL=1 DIVLEAD=1 QUADTAB=1
    FQKARA=1 QSPLIT=1 DEGSKIP=1` (the frozen qsplit baseline).
  - **B**: the same flags plus `CROSSMUL=1`.
- **Targets (224).**
  - **heldout-1009 (128, F2):** the l1c1-cost frozen inputs t0000..t0127. Their `public.json`,
    `target.primary.tsv` and `pipeline.summary.json` are checked against the l1c1-cost `RAW.sha256.part*`;
    the collect seed is regenerated with the l1c1-cost nonce, role `l1c1-collect`, and must equal the
    `target.primary.tsv` value. t0000, t0001, t0002 and t0050 are the dev targets, marked `dev=1`.
  - **ladder (96, F1):** the 24 rows each at p = 383, 661, 1009 and 1511, in the ladder's row order, with
    the same publics (checked against the ladder `results.tsv`) and the collect seed from the ladder nonce,
    role `ladder-collect`, as in `../lacscale/`.
- **Seeds and repeatability** (policy `isogeny-labs/experiment-seeds/v1`). crossmul draws no randomness, so
  both arms share the workload collect and stream seeds, which are the frozen l1c1-cost and ladder seeds
  above; the paired bootstrap seed is 20261204. There is no per-arm algorithm-internal stream.
- **Streaming (disk-bounded, `~2 GB` free, `1 GB` build floor).** `run.sh` processes one target at a time:
  it runs arm A then arm B into that target's working dir, checks the gates, hashes `dexact`, `quotient`
  and the summary per arm, records the bitops and the hashes, writes a `relcut.run/v1` manifest, and then
  **deletes that working dir before the next**. Only the manifests, the per-arm summary hashes and the
  results table survive; no per-target raw output is kept in scratch between targets. Every build and
  binary run goes through the shared heavy-process lock when `LOCK` is set.
- **Execution route.** The experiment director freezes it in the task card; the executor runs it
  unchanged. The lane's earlier dev runs were local, one process at a time, under the heavy-process lock,
  with no paid compute.

## 4. Gates (any failure means STOP; no verdict)

- **CUSTODY.** The l1c1-cost generator matches the l1c1-cost `build.log`; the 128 held-out inputs match the
  l1c1-cost `RAW.sha256` list; the ladder RAW list matches its digest and the ladder outputs and publics
  match it. The frozen qsplit baseline is pinned by path and sha256 (F3): `../qsplit/runs/results.tsv`
  `71841bec...` and `../qsplit/runs/RAW.sha256` `9b98160a...`.
- **PC0 (held-out p1009, F3).** Arm A's relations-phase bitops equal the frozen qsplit arm-B relations
  (`../qsplit/runs/results.tsv`, `r[6]` 0-indexed = awk field 7:
  t0000 = 958288317754, t0001 = 839035246198, t0002 = 935561686478, t0050 = 1008933612936). When the
  qsplit run scratch is supplied (`SQ`), arm A's `dexact.jsonl` and `quotient.json` are additionally
  compared byte for byte against the frozen qsplit arm-B outputs (`out/t$id/B/`) pinned in that RAW list.
- **IDENTITY.** On every target, arm B's `dexact.jsonl` and `quotient.json` are byte-identical to arm A's,
  the `counts` block (candidate and refusal counts) is equal, and the summary is equal to A's once
  `phases`, `rank_checks` and the wall-clock fields are removed.
- **RANK.** On every target, arm B's `rank_checks` equal A's once every `wall_ns` key is removed.
- **PHASES.** Arm A and arm B list the same phases, and every phase other than `relations` has equal
  `diagnostic_priced_bitops`. The `relations` phase is the one that is allowed to differ.
- **Evidence (F3).** Each target's `relcut.run/v1` manifest records the binary sha256, the collect seed,
  the PC0 outcome, the per-arm relations/front/descent/linear-algebra bitops, and the per-arm sha256 of
  `dexact`, `quotient` and the summary.
- Every A and B run exits 0.

## 5. Endpoints and decision rule (`analyze.py`)

Paired by (stratum, index). A stratified paired bootstrap resamples targets within the five strata
(heldout-1009, ladder-383/661/1009/1511) with 20,000 resamples and seed 20261204. Output schema
`relcut.analysis/v1`, tagged `"pcc": "unverified"`.

- **Primary: `R_relations`** = Sum relations(B) / Sum relations(A) over all targets. The lacscale verdict
  rule: MATERIAL-REDUCTION if U < 0.8; else REDUCES if U < 1.0; else INCREASES if L > 1.0; else
  INCONCLUSIVE, with L and U the 95% bootstrap limits.
- **Per ladder prime (F1): `R_relations@ladder-383/661/1009/1511`** and `R_relations@heldout-1009`, each
  with the same rule. `R_relations` is never reported as a single p1009 mean. `R_relations_no_dev` drops
  the four marked dev rows (F2).
- **Secondary.**
  - `R_front` and `R_total` (total = front + descent), pooled and per stratum.
  - **End-to-end composition**, reported outside tables A to C: each held-out front composed with the
    frozen l1c1 descent (`../e2e-l1c1/compose.per-target.json`, `descent_l1c1` matched by index, not
    credited any saving), as `R_e2e_compose_heldout`.
  - **Distance to rho**, per stratum, in the lower-bound model of ladder amendment 1 and lacscale, priced
    at `bits(p)` with the registered and Karatsuba step models, for arm A and arm B. Both sides are lower
    bounds, so this is the distance remaining, not a ranking (§5a).

## 6. Pre-freeze checks

All of these are [pcc:unverified] and discarded.

- **Build.** `build/build.sh` with the reused cargo target produced `relcut_prepare` `caaab928...` (byte
  identical to the reviewed dev binary) and `relcut_prepare_ladder` `b27e7cbd...`, with the patched
  sources at their pinned hashes, in about 1 min 20 s.
- **Smoke of `run.sh`** (scratch copy, SOURCES check bypassed, held-out t0000..t0002 and one ladder index
  per prime, the prebuilt binaries reused, under the heavy lock). It ran end to end in about 6 min. Every
  gate held: CUSTODY, PC0 (arm A relations equalled the frozen qsplit relations on t0000, t0001 and t0002,
  and the `SQ` byte-for-byte cross-check also held), IDENTITY, RANK and PHASES passed, and every working
  dir was deleted after its target. `analyze.py` ran (smoke mode) and returned the verdict REDUCES.
  R_relations per target: t0000 0.98601, t0001 0.98445, t0002 0.98562; ladder p383 0.99056, p661 0.98662,
  p1009 0.98743, p1511 0.98682. The held-out pool was 0.98540 [pcc:unverified, discarded].

## 7. Runtime estimate

Measured per-arm wall on this host [pcc:unverified]: p383 about 12 s, p1009 about 26 s, p1511 about 44 s.

| Step | Estimate |
|---|---|
| Custody + build (reused cargo target) | about 2 to 4 min |
| Build (cold cargo target) | about 10 to 15 min |
| Held-out 128 x 2 arms at p1009 | about 110 min |
| Ladder 96 x 2 arms (p383 to p1511) | about 80 min |
| Analysis: 20,000 resamples over 224 targets | about 3 to 5 min |

**Total: about 3.5 to 4 h** on one core under the heavy-process lock [pcc:unverified]. Peak disk is the
reused cargo target (about 160 MB) plus at most one target's two working dirs (about 13 MB at p1511) plus
the small manifests, well under the free space; a cold build raises the floor to about 1 GB.

## 8. Commands

```
S1=<l1c1-cost run scratch> SL=<ladder run scratch> S=<empty dir> \
  [SQ=<qsplit run scratch>] [LOCK=<shared heavy lock>] bash run.sh
```

Local only, build at `-j 1`, under the shared heavy-process lock; no paid compute and no network use. Set
`CARGO_TARGET_DIR` to an existing relcut cargo target to reuse it.

## 9. Before the freeze (coordinator, not done here)

- Generate `SOURCES.sha256` over `PROTOCOL.md`, `run.sh`, `analyze.py`, `build/build.sh` and
  `build/patches/crossmul.py`.
- Record the research-kb and lead-atlas receipts (section 1, F5) once reachable.
- Run the full 224-target cohort, then a `bench.record/v1` record with the raw data in S3 by SHA-256, a
  regenerated progress report in `benchmarks/progress/`, and a resume checkpoint, per the repository rules.
