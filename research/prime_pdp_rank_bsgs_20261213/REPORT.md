# BSGS order-finding unlock for the rank ladder

Task T-676, 2026-12-13. PR #8095. The rank ladder (PR #8091) stopped at
2^32 because exact order counting is O(p): ~6h per 2^32 candidate, 43h+ at
2^36, infeasible (days) at 2^40. This removes that ceiling.

## Unlock

BSGS order-finding: ord(g) in O(sqrt(p)) with a sqrt(p) table. The Hasse
bound validates ord(g) = N: a divisor of N at least the lower bound
p+1-2*sqrt(p) is N, since (p+1+2s)/(p+1-2s) < 2 for p >= ~40.

Two correctness edges, both handled and tested:
- If ord(g) < m (m = ceil(sqrt(n_upper))), the baby steps reach the identity
  at j = ord(g) and return it directly.
- The identity is recorded in the baby table as j = 0, so a giant step
  landing on the identity yields k = i*m = ord when m | ord (the r = 0
  case); without it a larger multiple of ord is returned.
- With m >= sqrt(n_upper), the first giant-step hit gives the smallest k: an
  earlier hit would give a smaller positive multiple of ord, contradicting
  minimality.

## Verification

22/22 tests: BSGS order divides the enumerated order and [ord]g = O on
curves at p in {101, 251, 1019, 4093}; on a prime-order curve at 1019 the
generator's BSGS order equals N exactly.

## Measurements (group-addition units, `[pcc:unverified]`)

### Order counting: BSGS vs exact enumeration

| rung | exact enumeration | BSGS | speedup |
|---|---|---|---|
| 2^36 | ~43h (infeasible in practice) | **12s** | ~12,900x |
| 2^40 | infeasible (days) | **16s** | -- |

### Rank ladder rungs (full pipeline: relations, rank, solve, descent, rho)

| rung | p | prime order n | cols | rank | descent | rho | e2e/rho |
|---|---|---|---|---|---|---|---|
| 2^36 | 68719476767 | 68719910557 | 2080 | **2080/2080 full** | 50/50 | 50/50 | 12.8 |
| 2^40 | 1099511627791 | 1099511182337 | 4104 | **4104/4104 full** | 50/50 | 50/50 | 25.3 |

Relations at 2^36: |S|=8420 found 8420/8420; at 2^40: |S|=16516 found
16516/16516; every decomposition re-checked by exact group law; solves
consistent; zero columns 0 at both rungs.

The relation-set size is adaptive: |S| = max(2000, 4*cols + 100). The first
2^36 attempt at |S| = 2*cols gave rank 2079/2080 -- a zero column (a box
point used by no relation; its log is unconstrained and irrelevant to
descent). The 4*cols setting removes zero columns and reaches full rank.

## Decision

The enumeration ceiling is removed: the rank ladder reaches 2^40 with full
rank, verified descent and rho, and BSGS order counting at 12-16s per rung.
2^44/2^48 are now reachable (each BSGS candidate ~1s); the echelon cost at
2^48 (~1.8e13 ops) is the next wall, not order counting. Class: engineering
[pcc:unverified] -- an order-finding replacement plus two extended rungs;
no new decomposition mechanism.

## Caveats

- Group-addition units; box construction, root work, hashing, memory
  unpriced and shared.
- The detached 2^32 exact-enumeration rung (PR #8091 branch) cross-checks
  BSGS against enumeration at 2^32 when it completes.
- Deterministic at fixed P_EXP.

## Reproduction

```
cd research/prime_pdp_rank_bsgs_20261213/native
P_EXP=36 cargo run --release   # 2^36 rung
P_EXP=40 cargo run --release   # 2^40 rung
cargo test --release           # 22/22, BSGS verification
```
