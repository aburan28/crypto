# LA exponent round protocol: defer the checkpoint when the W8 cannot certify

Frozen 2026-12-09, before any LA-exponent measurement exists
(conductor T-110, cube-root goal 3). Every number here is `[pcc:unverified]`.
This is a measurement, not an improvement: it changes when the Markowitz
fallback runs, not the algorithm or its output.

## 1. Question

The exponent-ladder verdict (PR #7480) found LA is the only phase above 1/3
in the bitop primary reading (0.441 [0.336, 0.520]) and that W8 cut LA's
constant (0.436x) but not its exponent. This round attacks LA's exponent.

Profiling (t0018/p1511, instrumented scratch tree) found the LA cost is
dominated by the Markowitz fallback, not the W8: the LA phase runs 5 times
(checkpoints at projections 811/834/850/874/899); the W8 pre-gate requires
all 794 columns seen, which first holds at projections=899, so the W8
certifies only at the 5th checkpoint; the first 4 checkpoints fall back to
`rank.check` -> `randomized_lanczos` (Markowitz), which is 1.094e9 of
1.128e9 word-ops (97%) [pcc:unverified]. The fallback does not certify at
those early checkpoints.

**The hypothesis: deferring the checkpoint when the W8 cannot certify —
skipping the Markowitz fallback and letting the W8 ingest rows cheaply until
it can certify — reduces the LA cost without changing the certified rank or
the output.**

## 2. Intervention

Two changes to the assembled ladder tree (scratch, not the repo src):

1. `run50/jv_sparse_collection_rank.rs`: add
   `pub fn defer(&mut self, rows_len: usize) { self.next_rows = rows_len +
   self.options.failed_checkpoint_stride; }` — updates the checkpoint
   schedule WITHOUT running `randomized_lanczos`, pushing a checkpoint, or
   setting a kernel.
2. `run50/jv_extension_deferred_pair_dlp.rs`: in the LA block, when
   `wd.check` leaves `w8_certified == false`, call `rank.defer(end)` instead
   of `rank.check(end, rows)` (and `rank.check_at_budget_end` at the budget
   end). The W8 path (`wd.check`) is unchanged.

The stop condition (`rank.kernel.is_some() || w8.kernel.is_some()`) and the
rank accounting are unchanged. `rank.exhausted()` no longer advances on
deferred checkpoints, so termination relies on the W8 certifying or the B
budget ending.

## 3. Measurement

Ladder sizes p = 383, 661, 1009, 1511 (the exponent ladder's sizes), on the
frozen ladder cohort (the same seeds and targets as
`../amendment-combined/runs/`). For each size and each arm (current vs
defer):

- The number of LA runs and the number of Markowitz fallback runs.
- The W8 certification point (the projection count at which the W8 first
  certifies, if it does).
- The LA phase word-ops and bitops (the primary metric).
- The certified rank and the dexact+quotient bytes (the correctness control).

Primary metric: **R_linear_algebra (defer / current)** per size, the ratio of
the LA phase bitops. A ratio < 1 means the defer arm is cheaper.

## 4. Controls

- **A/A**: the current arm run twice (same seeds, same targets) to bound the
  measurement noise. The defer arm's A/A is the defer arm run twice.
- **Positive control**: the current arm must reproduce the exponent-ladder
  run's t0000 p1009 LA bitops exactly (the PC control of
  `../amendment-combined/`).
- **Correctness control**: the dexact+quotient bytes must be identical
  between the current and defer arms at every size (the algorithm and output
  are unchanged; only the fallback scheduling changes).

## 5. Success and stop criteria

- **Success**: R_linear_algebra (defer / current) < 1 at the largest size
  (p1511), with the correctness control exact. This means the defer arm is
  cheaper without changing the output.
- **Stop**: if the W8 does not certify at some size (the defer arm runs to
  the B budget without a kernel), the defer intervention is not safe at that
  size; record it and fall back to the current arm for that size.

## 6. What this does not claim

- It does not claim LA's exponent is below 1/3. It measures whether deferring
  the fallback reduces the LA cost at the measured sizes. The exponent fit
  (if the cost reduction is size-dependent) is a separate step.
- It does not change the algorithm, the certified rank, or the output. The
  dexact+quotient bytes are the correctness control.
- It does not rank against rho. The distance to rho is reported as the lower
  bound it is (section 5a gaps open).

## 7. Reproduction

The instrumented tree is at
`/home/adamburan/work/scratch-cuberoot/el/chainCB-ladder/mini23`. The
probes (`[la-probe]`, `[w8-probe]`) are in the scratch tree, not the repo.
The defer intervention is applied to the scratch tree's `jv_sparse_collection_rank.rs`
and `jv_extension_deferred_pair_dlp.rs`. The run command is the exponent-ladder
run command with the defer arm's binary.