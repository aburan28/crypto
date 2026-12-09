# Admitting the fused memory path under VisitAccountingV1 (2026-12-09)

**Status:** code-correctness review of the `crypto.f4-fp.visit-accounting/v1` layer in
`src/cryptanalysis/f4_fp.rs`, plus the change it justifies and an in-tree equivalence test.
Not an experiment, benchmark, or leaderboard row; no measurement, so no PDF/graph. All
claims `[pcc:unverified]` pending CI (the library test crate does not compile within this
container's 16 GB; the equivalence test runs in CI's `rust (library)` job).

## Background

The accounted entry point (`solve_visit_accounted_v1`) only runs on the *frozen default*
F4 profile: its preflight (`visit_accounting_resolved_configuration_error`) rejects any
call whose resolved configuration is not the default. When the fused multi-pivot reduction
(`mem_site`), the reducer accumulator pool (`acc_pool_on`), the symbolic interning-size hint
(`mono_hint_on`) and the lazy packed basis (`lazy_poly_on`) became the production default
(PR #6179), the accounting layer had been frozen on the *one-update* path, so those four
getters returned their resolved value **and** `&& !visit_accounting_active()` — i.e. an
accounted call silently fell back to the one-update path. The accounted ledger therefore
did not describe the configuration that actually runs in production.

## Review: does the fused default change any counted quantity?

Every sealed counter is one of: field/row operations, symbolic/matrix structure, root &
traversal, deliveries, or memory (allocation/payload). Taking the four optimisations in
turn:

1. **`mem_site` (fused reduce / B' build / blocked pairs).** The only counters the reduce
   layer touches go through `count_ops(n)`, which charges a **fusion-independent** model:
   per row operation `n` it charges 1 `FieldMultiplication`, 1 `FieldAddition`, 2 `RowReads`,
   1 `RowWrite`, 1 `RowOperation`. Both paths charge `count_ops` with the same summed `n`:
   the one-update path calls `add_lazy`, which charges `count_ops(n_free - from)` per pivot;
   the fused path accumulates the same `ops += n_free - bstart[j]` per pivot into one
   `MemGroup` and calls `count_ops(ops)` once at flush. Same total. Fusion changes only the
   number of accumulator *streams* (a real speedup), which `count_ops`'s fixed 2-reads/1-write
   model does not attempt to track, so it is invariant by construction.

2. **`acc_pool_on` (reducer accumulator pool).** Reuses zeroed `u64` buffers instead of a
   fresh `vec![0u64; n_free]` per reducer. The reduce hot path uses plain (untracked) `Vec`,
   so no allocation/payload counter is charged there (see memory note below). No operation
   count changes. Counted effect: none.

3. **`mono_hint_on` (interning table initial capacity).** Sizes `Packed::symbolic`'s
   `MonoTable` from the previous step's column count instead of 256. `MonoTable::get_or_insert`
   charges no counter (the `HashProbes`/`WordOperations` charges via `count_probes` are in
   root-finding membership hashing, not interning). The number of term ids, symbolic rows,
   matrix rows/cols/entries, and divisibility tests is fixed by the mathematics, not by the
   table's initial capacity. Counted effect: none.

4. **`lazy_poly_on` (lazy packed basis).** Its activation guard `lazy_now` already requires
   `matches!(account, VisitAccount::Off)`, so it **never runs under accounting**. The
   `&& !visit_accounting_active()` in `lazy_poly_on` was redundant. Counted effect: none.

**Memory counters.** `AllocationRequests` / `PayloadBytes{Requested,Acquired,Released}` are
charged only through `VisitTrackedVec` payload leases. The matrix-reduce and basis-update
hot path (where all four optimisations live) uses plain `Vec`, so those counters are never
charged there; they stay at zero and `memory_balanced` holds trivially. The payload leases
that do fire (root-finding workspace, `glv_invariant_base::RootWorkspaceBuffer`) are
untouched by the four flags. The layer already declares `memory_tracking_complete = false`
(sticky blocker `memory_tracking_gap`) and `operation_tracking_complete = false`
(`operation_tracking_gap`) and `work_ownership_complete = false`; admitting the fused path
changes none of those flags and keeps `accounting_complete = false` exactly as before.

**Conclusion of the review:** admitting the fused default changes **no** sealed counter and
leaves the reconciliation (`memory_balanced`, phase-sum-equals-total) and the three
incompleteness blockers exactly as they were. The accounted ledger simply now describes the
configuration that actually runs.

## Change

- `mem_site`, `acc_pool_on`, `mono_hint_on`, `lazy_poly_on`: `&& !visit_accounting_active()`
  → `&& !force_frozen_oneupdate()`. In production `force_frozen_oneupdate()` is a constant
  `false` (folds away), so the four getters return their resolved value and an accounted call
  runs the fused production default.
- `force_frozen_oneupdate()` is settable only under `#[cfg(test)]` (thread-local + RAII guard
  `ForceFrozenOneUpdate`), so the equivalence test can reproduce the former one-update path in
  the same process and diff the two ledgers. The production preflight (resolved-default guard)
  is unchanged and still rejects any non-default environment override.

## Finding: the accounted *visit* entry does not reach the fused reduction

Empirically (`examples/acct_probe.rs`), `solve_visit_accounted_v1` on a
multivariate system stops at the packed-symbolic branch
(`block("uninstrumented_branch", ... "packed symbolic preprocessing is not yet
allocation-complete")`) with disposition `Incomplete`, `row_operations = 0`, a
small fixed `field_multiplications` (12 at n=2, 30 at n=3) and no visited
solutions. So for any system that uses packed symbolic preprocessing (the
production default) the accounted entry aborts *before* `reduce_pairs_fl`; the
fused reduction (`mem_site`) is not reachable through it today. This does not
change the admission conclusion — the four flags still perturb no counter on
what the accounted entry runs — but it means the fused reduction's
counter-neutrality must be proved where it actually runs, i.e. at the `f4`
level.

## Proof (two tests)

1. `fused_reduce_matches_one_update_field_ops` (the substantive proof). On
   seeded dense quadrics (n = 2, 3; four seeds each) it runs `f4` on the fused
   default and on the forced one-update path (via `ForceFrozenOneUpdate`, both
   on one pool worker) and asserts identical basis leading monomials,
   consistency verdict, matrix shape `(max_rows, max_cols, steps)`, and —
   decisively — identical charged row operations (`FIELD_OPS_THREAD` delta).
   VisitAccountingV1 maps that delta 1:1 onto RowOperations / FieldMultiplications
   / FieldAdditions / RowReads / RowWrites through `count_ops`, so identical
   `count_ops` totals are identical accounted row counters. It asserts the two
   runs take opposite `mem_site` branches (non-vacuous) and that real reduction
   occurred (`row operations > 0`).

2. `fused_default_matches_frozen_oneupdate_accounted_ledger` (the entry point).
   It runs `solve_visit_accounted_v1` fused vs forced-one-update on the same
   systems and asserts the whole sealed ledger is equal counter-by-counter
   (35 non-timing counters) with equal disposition, blocker and visited
   solutions — i.e. admitting the fused default perturbs no sealed counter of
   an accounted call. (Those multivariate calls stop at the uninstrumented
   branch, as above; the equality is still the claim being pinned.)

The two timing fields (`wall_ns`, `thread_cpu_ns`) are intentionally outside
the equality.

## Reproduce

    cargo test --lib --release -- cryptanalysis::f4_fp::visit_accounting_tests::fused_reduce_matches_one_update_field_ops
    cargo test --lib --release -- cryptanalysis::f4_fp::visit_accounting_tests::fused_default_matches_frozen_oneupdate_accounted_ledger
