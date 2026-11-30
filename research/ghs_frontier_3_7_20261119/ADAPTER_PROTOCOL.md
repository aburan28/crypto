# Restricted-GHS ECBench adapter protocol

Status: frozen implementation/correctness protocol. This document does not
authorize a timing run and does not change a frontier or leaderboard row.

Date frozen: 2026-11-29

Implementation PRs: #5654 (frozen V1, merged) and #5681 (complete-accounting
V2, merged); planning PR #5610 merged

## Purpose

Add a native ECBench workload and solver boundary for the restricted
GHS-weak plane-quartic family `E_0/F_{q^3}` used by the matched WS5
protocol. The adapter must let ECBench record and replay the existing strong
rho implementation without exposing a planted or known scalar to the solver.

The existing ECBench `ghs_fp6` / `transfer.ghs_cover` route is a distinct
Joux--Vitse family over `F_{p^6}`. It is an infrastructure reference only and
does not discharge this protocol.

## Frozen development control

The only implementation control run before measurement admission is:

| field | value |
|:--|:--|
| characteristic `q` | 223 |
| instance-search seed | 1 |
| instance-search cap | 200,000 attempts |
| target law | `ghs_ic_repeat_v1` (the historical IC preamble and first scalar, repeated for every target index) |
| target seed | 1 |
| rho seed | 3 |
| batch width | 8 |
| partition count | 32 |
| multiplication kernel | five-evaluation candidate (`mul5`) |
| setup table | reused for initial walkers |

This is a deterministic correctness/replay control, not throughput evidence.
It may be executed by unit or integration tests. No elapsed time from it is
admissible for a performance claim.

## Solver-secrecy boundary

The workload builder may reconstruct the historical scalar transiently in
order to derive the public target coordinates. It must store `planted = null`,
label the target with `ghs_ic_repeat_v1`, and pass only the two encoded target
coordinates plus the independent rho seed into the measured solver.

The strong-rho implementation must expose a point-input entry point. The
legacy scalar-input entry points remain source-compatible controls. ECBench's
parent process independently checks every returned candidate with
`[k]G = Q`.

## Exact construction and replay identity

The search form records `(q, instance_seed)` and uses the historical cap of
200,000 attempts. Before a measured child starts, ECBench must replace it with
an explicit form containing the selected quadratic `u`, full curve order,
prime subgroup order, generator, plane-quartic coefficients, and search-attempt
receipt. The explicit constructor re-derives the curve and quartic from `u`,
checks `order = 4*ell`, prime `ell`, the order-`ell` generator, the exact
quartic coefficients, and smoothness. Like ECBench's other explicit forms, it
trusts the full-order and search-attempt receipts rather than recomputing the
group order or replaying the search in the measured child; the parent retains
the deterministic search specification.

Curve, method, workload, source, binary, target-law, target-seed, target-index,
and algorithm-seed identities remain in the normal ECBench record.

## Accounting boundary

The first adapter records, by setup/walk/verification phase:

- logical elliptic-curve group additions (the ECBench GAE ledger);
- base-field multiplications, inversions, additions, and exact small divisions;
- cubic-field multiplications, squarings, inversions, and batch inversions;
- RNG, hash, canonicalisation, look-ahead, DP/table, cycle, and scalar work;
- steps, distinguished points, restarts, look-ahead work, cycles, and cycle
  escape additions.

Raw base-field and native counters are not the matched M-eq pricing result.
The adapter must mark unpriced native work and say that calibrated
`r_inv`, `r_lmul`, and band weights have not been applied. Phase wall-time
coverage is incomplete until the producer adds phase clocks. Consequently the
adapter can establish correctness and replay only; it cannot promote a
frontier row.

Canonical target decoding plus on-curve and subgroup validation happen before
the adapter's solve clock and phase counters. That uncharged input-validation
work is explicit in the report and is another reason correctness records are
not performance records.

## Complete-accounting successor

The registered `rho.ghs_plane_strong_v1` report is frozen at the boundary
above. It must not be reinterpreted or changed in place. The distinct
`rho.ghs_plane_strong_v2` successor starts its target-dependent clock before
canonical coordinate decoding, counts the selected native field route for the
curve and subgroup checks, and records exclusive wall clocks for target
validation, setup, walk/collision recovery, and internal scalar verification.
Those method phases sum exactly to its `solve_wall_ns`; its generic online
window maps validation, setup, and the walk to `rho_solve`, and maps internal
candidate verification to `recovery_check`.

V2 remains diagnostic-only. The parent runner's independent post-return
candidate check is outside the method's phase ledger. The record therefore
exports checked disjoint-sum ledgers for `method_call + parent_audit` and
`process_wall + parent_audit`; the nested solve phases are not added again.
Native non-field work is still explicitly unpriced in a raw V2 record, and the
matched M-equivalent calibration has not been applied. Consequently complete
method-phase coverage does not authorize a timing run, an end-to-end claim, or
a leaderboard change.

The offline native L2 route carries V2 through the existing ECBench image,
replay-all, isolation, A/A, and exact-Pod readback path. Its q=223
reference/control spec is byte-identical and the frozen measurement-contract
digest is checked in the bundle, image, Pod output, and launcher readback.
This is route qualification code, not an executed measurement or authorization.

The source-bound implementation and calibration boundary is frozen in
`ws5_matched_ghs/measurement_contract.json`. It binds V2 and its transitive
producer/runner source closure, maps `fq_mul`, `fq_inv`, modular scalar
multiplication, and the inherited band operations, and retains the weights
`0, 0.1, 1`. A result calibration must carry 600 interleaved triples, positive
kernel medians, ratios derived from those medians, kernel and receipt hashes,
and the same receipt for IC and rho. The separate operator preflight requires
all ten infrastructure/custody receipts and is not satisfied by the empty
template.

## Required controls

1. Search and explicit forms produce identical cryptographic curve facts,
   generator, target, and workload identity while retaining distinct search
   versus explicit provenance text.
2. The point-input solver recovers the development target without receiving
   its scalar.
3. The report's phase GAE values sum exactly to `total_gae`; phase field
   counters sum to the complete-route field tally.
4. Replaying the same public input produces the same candidate and counters.
5. A corrupted target or recovered scalar fails the independent multiplication
   check; it must not be recorded as accepted.
6. The standalone scalar-input q=223 control retains its answer and counter
   trajectory after the source-sharing refactor.
7. V2 recovers the same scalar and walk counters as frozen V1, every V2 method
   phase has a wall clock, the phase clocks sum to `solve_wall_ns`, the online
   phases sum to the same wall time, and validation field counters are included
   in the complete field tally.
8. A returned candidate has a parent-audit clock and both checked disjoint-sum
   ledgers; a censored execution has none. Overflow is refused without partial
   ledger mutation.
9. Source drift, missing calibration medians, a ratio inconsistent with its
   medians, fewer than 600 triples, different IC/rho receipts, an absent
   operator receipt, or a non-L2/digest-bound preflight refuses admission.

## Requirement-to-evidence map

| Requirement | Current evidence | Remaining obligation |
|:--|:--|:--|
| Complete V2 method route | four exclusive V2 phases sum to `solve_wall_ns`; merged PR #5681 | isolated measured records |
| Parent verification in E2E boundary | checked method-plus-audit and process-plus-audit record ledgers | admitted records with successful parent checks |
| Frozen source identity | 11-file SHA-256 closure in `measurement_contract.json` | final Git revision, binary and image digests |
| Matched M-eq calibration | executable schema/formula/median/ratio/600-triple checks | 33 real `(q, seed)` receipts |
| Same pricing for IC and rho | each calibration requires `applied_to=[historical_ic,rho]` | raw arms bound to each receipt |
| L2 and custody admission | native q=223 ECBench route plus contract-bound build/image/Pod/readback controls; ten-receipt preflight validator | published digest, executed qualification, authorized operator receipts, then the frozen full-grid launch envelopes |
| Frontier or leaderboard update | explicitly false in implementation contract | complete grid, replay, independent validation and PCC standing |

## Measurement remains blocked

The matched q-grid, repetitions, diagnostics, deadlines, resource envelope,
calibration triples, bootstrap rule, and conjunctive promotion gates remain
exactly those in `PROTOCOL.md` and
`research/quartic_ghs_strong_rho_parallel_20261118/IMPLEMENTATION_SPEC.md`
section 18. They require the admission receipts in
`problems/ghs-strong-rho-measurement-admission.md`. A failed admission check is
an infrastructure outcome, not permission to shrink or substitute the run.
The offline q=223 route spec does not replace any grid cell, repetition,
calibration receipt, or promotion gate.
