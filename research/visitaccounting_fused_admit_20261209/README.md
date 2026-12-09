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

## Proof: `fused_default_matches_frozen_oneupdate_ledger`

New test in `mod visit_accounting_tests`. For eight seeded dense multivariate quadratic
systems (n = 3, 4; four seeds each) it runs the accounted solver twice on its own fresh
single-thread pool — once on the fused default, once inside `ForceFrozenOneUpdate` (guard and
solve on the same worker, so the worker's effective flags are forced for exactly that call) —
and asserts, per system:

- `mem_site(1)` is observed on in the fused run and off in the forced run (the two runs really
  take opposite branches, so the equality is not vacuous);
- all 35 non-timing counters of `record.total` are equal (wall/CPU ns excepted);
- `solver_disposition`, blocker code and the visited solution sequence are equal.

The two timing fields (`wall_ns`, `thread_cpu_ns`) are intentionally outside the equality.

## Reproduce

    cargo test --lib --release cryptanalysis::f4_fp::visit_accounting_tests::fused_default_matches_frozen_oneupdate_ledger
