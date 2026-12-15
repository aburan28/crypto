# End-to-end prime-field PDP solve from the full-rank relation source

Task T-246, 2026-12-12. PR #7896. Completes the lane opened by PR #7876
(relation-finding cost), PR #7887 (split-state table below the DP state
space) and PR #7889 (full-rank relation source): the table is now used to
recover and verify discrete logs end to end.

## Design

Fixture: the p=4093 prime-order curve (whole group is the prime subgroup,
n=3967), box b=30, m=4, split-state table.

Phases, all charged:

1. **Construction**: split-state table (1680 group additions).
2. **Relation collection**: query subgroup targets [k]g for k=1..200; every
   found decomposition is a relation row with the free discrete log as the
   right-hand side (pre-registered rule: if rank < cols, double |S|; not
   needed — rank 30/30 at |S|=200).
3. **Linear algebra**: Gauss-Jordan solve of the 200x31 system over F_n for
   the 30 factor-base logs; consistency checked against every relation row.
4. **Descent**: the 3766 held-out targets (complement of S) are decomposed
   through the table, their scalars summed from the logs recovered by the linear solve,
   and every recovered scalar checked two ways: [t]g == target and t == k
   mod n [pcc:unverified].
5. **Matched rho reference**: deterministic additive-multiplicative walk on
   the same subgroup and the same targets, charged per attempt.

Falsification target (declared before running): success requires every
held-out scalar recovered and checked, system consistency, and a complete
cost ledger; a ledger without a checked recovery is a diagnostic.

## Measurements (toy tier, group-addition units, `[pcc:unverified]`)

| phase | adds | lookups |
|---|---|---|
| construction | 1680 | — |
| relation collection (\|S\|=200, 200/200 found) | 2711 | 2511 |
| descent (3766 targets, all recovered, all verified) | 51669 | 44137 |
| **e2e total** | **56060** | — |
| matched rho (3766 targets, all recovered, all verified) | 400325 | — |

**e2e / rho = 0.140** [pcc:unverified] (7.1x lower total cost on the warm workload). Linear
algebra ~186000 field operations (derived: rank x rows x (cols+1); labeled,
not counted in the binary). Cold single target: rho ~106 adds on the sqrt(n)
scale; the e2e one-time cost is ~4391 adds, so the e2e arm is warm-only —
the cold comparison favors rho at this size.

## Two rho implementation facts worth recording

1. A degenerate collision (b1 == b2 mod n) yields no scalar; retries from
   perturbed starts are standard and charged.
2. Retries from [j]g + T can converge onto the failed trajectory (if the
   walk's early steps happen to add g, every such start lies on it). The
   reliable remedy is to read the identity hit itself: the walk reaching O
   means O = [a]g + [b]T, so t = -a * b^{-1} mod n when b is invertible.
   This turned 31 stubborn targets into successes without extra walks.
   Both fixes are tested (planted-scalar recovery test).

## Decision

The lane's relation source is now an end-to-end solve component: 100%
held-out recovery with exact verification, priced against the matched rho
reference on the same targets. Class: engineering (measured total-cost win
at the warm workload, same verified answers) [pcc:unverified]. The cold
single-target question and the single-target PDP cost question stay open,
and no rho-exponent or deployed-curve claim is made: n=3967 is toy tier and
the rho reference is the lab's exact walk, not a tuned leaderboard rho.

## Caveats

- Group-addition units only; verification counted as one addition
  equivalent per target; linear algebra derived and labeled; box
  construction, root work, hashing, memory unpriced and shared.
- The rho reference is a deterministic toy walk with retries, not
  `rho.prime_fast` or a negation variant; it is matched on targets and
  group, not tuned.
- Held-out targets are the complement of S, not adversarial; the 100%
  recovery rate reflects the fixture's density.
- Deterministic: repeated runs byte-identical raw-result.json
  (sha256 64161562...).

## Reproduction

```
cd research/prime_pdp_e2e_solve_20261212/native
cargo test --release   # 17/17
cargo run --release    # writes runs/raw-result.json; all hard checks pass
```