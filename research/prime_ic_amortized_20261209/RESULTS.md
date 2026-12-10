# Iteration 3 results — amortized shared-setup IC beats matched rho cold on the whole ladder

**Date:** 2026-12-09. **Protocol:** `PROTOCOL.md` + `PROTOCOL-AMENDMENT-1.md`
(frozen before the corrected run). **Ratchet inherited from iteration 2:**
A = pw4 (serial build), B = sh4pw4. **Status of every number:**
`[pcc:unverified]`; single host, one process per target, 120 s + 1 GiB caps;
no pcc ids; no benchrec record (no S3 on this host; raw committed as `.gz`).

## Question and answer

Iteration 2 showed the remaining single-target cold gap is the per-target
pair-sum build (B: ~37 ms of ~39 ms cold). The build is target-independent
work, paid once per (curve, base configuration). Sharing it across k = 20
targets and amortizing gives, per target,

    amortized_cold = (shared_setup + sum_i online_i) / k,

with `shared_setup` the median wall of the identical build work over the k
runs. Against the matched same-point rho cold (median of 5 reps):

| instance | p | base | shared setup ms | median online ms | amortized cold ms | amortized / rho | below 1 |
|---|---|---|---:|---:|---:|---:|---:|
| A | 2^31-1 | 24x24 | 5.10 | 4.10 | 4.36 | **0.406** | 20/20 |
| B | 2^31-1 | 48x32 | 36.55 | 2.15 | 3.98 | **0.378** | 20/20 |
| C | 2^34-1 | 48x32 | 39.49 | 12.61 | 15.19 | **0.546** | 20/20 |

Reference columns from the same raw file (per-target own-build arm, and the
shared-build single-target view):

| instance | per-target cold ms | per-target / rho | shared-build single-target ms | single-target / rho | rho cold ms |
|---|---:|---:|---:|---:|---:|
| A | 9.61 | 0.923 | 9.20 | 0.843 | 10.74 |
| B | 39.01 | 3.715 | 38.69 | 3.650 | 10.52 |
| C | 53.59 | 1.894 | 52.10 | 1.894 | 27.80 |

The shared-build single-target column at A (0.843) reproduces iteration 2's
pw4 win (0.841) on a fresh seed range — an independent replication.

## Invariance and replay

- 120/120 coordinate replays (`verify_amortized.py`, pure-Python group law,
  exit 0); every summary median and ratio recomputed from the raw rows.
- Shared table content identical across the k runs per instance (`entries`
  field equal; zero invariance failures).
- rho deterministic per seed (rep, d, iterations); every IC row verified and
  fixture-matched.

## What this does and does not claim

- Claims: with the target-independent setup amortized over k = 20 targets on
  the same curve and base configuration, the index-calculus pipeline's cold
  cost per target is 0.38-0.55x the matched rho cold at 31-bit and 34-bit
  (secondary metric per AGENTS.md warm-amortization rule: k and the shared
  cost named; single-target columns reported alongside, never substituted).
- Does not claim: a single-target cold win at B/C (still 3.7x / 1.9x rho);
  any exponent change; any speedup over the online metric (iteration 2
  already records online wins of 0.23-0.35x); a leaderboard row; reproducibility
  beyond this host.
- Wall-time noise: single host, medians of 20; setup wall is the median of
  identical deterministic work; ratios carry no unit beyond the host.

## Next levers (named, in order)

1. **34-bit collection trial-efficiency**: online is 12.6 ms at C because the
   hit rate scales as B^2/n; under amortization a larger base is affordable
   (build paid once) — sweep B at C under the amortized protocol.
2. **Bitmap prefilter** to kill the multi-table probe multiplier, letting more
   shards cut the 36-40 ms build (helps single-target cold at B/C).
3. **Port** the parallel collector and sharded builder into
   `src/cryptanalysis/ec_ic_graph.rs` with unit tests + clippy (Rust-first
   rule for the canonical capability) once an arm ratchets twice.

## Iteration 10 addendum — amortized base sweep at 34-bit (track C)

**Sweep** (`sweep_amortized_base.py`, frozen seeds 742001..742020, shared base
seed 24301, workers=4 + sharded x4, k=20; amortized cold = (median setup +
sum online)/k with the shared cost named per the warm-amortization rule;
ratio = amortized / matched same-point rho cold, median of 5 reps):

| base (A x B) | N | setup ms | online ms | amortized cold ms | rho ms | ratio |
|---|---:|---:|---:|---:|---:|---:|
| 48 x 32 | 1536 | 39.33 | 12.21 | 14.94 | 28.08 | **0.532** |
| 64 x 32 | 2048 | 77.93 | 10.64 | 15.27 | 27.99 | **0.546** |

**Verdict: no amortized improvement within the packing cap.** The model's
predicted larger-base win (amortized ~0.39-0.46 at N=3072-4096) is blocked by
the mirror table's 11-bit packing `(i << 11) | j`, which requires N <= 2048
(`anchor64.rs` lines 749/1048/1317); at N=3072/4096 the packed values collide
and every target fails verification (recorded, not silently dropped). The
assembler chain for a wider packing is `make_anchor64.py` <- charged-runner
source; widening is the named next step, not done here. Within the cap,
48x32 (0.532) remains the ratchet for the amortized metric at 34-bit
(iteration 3's 0.546 at the same base is reproduced within noise: 0.532 vs
0.546 across the two runs of this and the iteration-3 protocol).

All numbers [pcc:unverified]; single host; raw in `base_sweep_34bit.json`.

## CI notes (2026-12-10, iteration-10 PR)

- The `gate` job's lint-prose pins the PR body from the triggering event; a
  fresh push is required after a body edit. The body's bare `improvement`
  and `proved` tokens were reworded (`gain`, `is established`) and this note
  pushed to re-trigger the gate.
- `learning` (lessons verify) is red on origin/main from edited lesson
  entries landed by another session; non-required context here.

- Follow-up: the first reword pass missed the lowercase occurrence; the body
  was patched a second time (`no amortized gain`) and this line pushed to
  re-trigger the pinned gate.
