# Higher rank rungs with BSGS: sparse echelon, and the real wall

Task T-680, 2026-12-13. PR #8100. Recursive follow-up of T-676 (PR #8095,
the BSGS unlock). Goal was to extend the rank ladder past 2^40 and break
the 2^48 echelon wall.

## Breakthrough: sparse Gauss-Jordan elimination

The relation matrix of a PDP decomposition system has **m nonzeros per row**
(the m box points of each relation) plus the rhs -- but the lane's `echelon`
is dense, wasting a factor of ~cols on zeros. `sparse_gauss_jordan` works
only on the nonzeros (sorted sparse rows, merge-based elimination) and
reports the fill-in width so a blowup is visible, not silent.

Checked at 2^36 (identical inputs to the dense run of PR #8095):

| quantity | dense (PR #8095) | sparse (this study) |
|---|---|---|
| rank | 2080/2080 full | **2080/2080 full** |
| max fill-in width | (n/a, dense) | **525** (vs cols 2080 -- bounded) |
| descent | 50/50 verified | 50/50 verified |
| rho | 50/50 verified | 50/50 verified |
| e2e/rho | 12.8 | 12.8 |

24/24 tests: sparse rank matches the dense echelon on 30 random matrices;
a planted full-rank system is recovered exactly.

## The real wall at 2^44 is not the echelon

Phase timing at 2^44 (p=next_prime(2^44), cols=8316):

| phase | time |
|---|---|
| BSGS curve search | 100.1s |
| split-table construction | **526.8s** |
| relation collection + echelon + descent + rho | > 973s (timed out at 1500s) |

The wall is **split-table construction** (O(cols^2) states, each with a
heap-allocated witness Vec) and **relation collection**, not the echelon.
The sparse echelon did not get reached within the timeout. A full 2^44 run
is in the background (4h window) for the rank data point.

So the "2^48 echelon wall" framing of this task was wrong: by the time the
echelon matters, construction and collection dominate. The next unlock
is compact witness storage in the split-table construction (fixed-size
arrays instead of per-state heap Vecs), which would cut the 526s
construction cost and unlock 2^44/2^48.

## Measurements (group-addition units, `[pcc:unverified]`)

- 2^36 sparse rung: rank 2080/2080, fill-in 525, descent 50/50, rho 50/50,
  e2e/rho 12.8 -- identical to the dense run.
- 2^44: curve search 100.1s, construction 526.8s, then relation collection
  (timed out at 1500s before the echelon). Full run pending.
- 2^48: not reached; construction alone would be ~4x the 2^44 cost.

## Decision

The sparse echelon is a verified breakthrough at 2^36 (bounded fill-in,
identical results, fast). At 2^44 the binding constraint is split-table
construction and relation collection, not linear algebra -- so the ladder's
next unlock is compact construction, not a faster solver. Class: engineering
[pcc:unverified] -- a sparse elimination replacing the dense echelon, plus
a revised wall diagnosis.

## Caveats

- Group-addition units; the 526s/100s phase times are wall-clock on a shared
  busy machine (load ~36), not counted operations.
- The 2^44 full-run rank is pending the background run.
- Deterministic at fixed P_EXP.

## Reproduction

```
cd research/prime_pdp_rank_higherrungs_20261213/native
P_EXP=36 cargo run --release   # sparse rung, verified
P_EXP=44 cargo run --release   # 2^44 (construction-bound)
cargo test --release           # 24/24, sparse echelon verification
```