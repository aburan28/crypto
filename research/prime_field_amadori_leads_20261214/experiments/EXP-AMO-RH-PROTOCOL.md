# EXP-AMO-RH — receipt infrastructure + join-table-seeded hybrid enumeration

Status: **frozen 2026-12-16 before any implementation or measurement run.**
All predictions and thresholds are `[pcc:unverified]`. Goal 2 of the APS
recursive chain after merged PR #8311 (L4 join), merged PR #8406 (L2B native
solver) and the audit-response PR #8511. Owner request 2026-12-16: extend the
Amadori technique for prime-field ECDLP and make it usable at scale.

Two deliverables, one protocol:

- **A — receipt infrastructure** closing the five open receipt gaps of the
  L2B audit-response (EXP-AMO-L2B-PROTOCOL.md, "Receipt gaps: closed vs
  open"): explicit derived stream maps; materialized paired-workload hashes;
  external independent replay tooling independent of the producer driver;
  signed output inventories; failure-complete charged accounting for the
  uncharged-fallback path. Until these close, no new comparison claim is
  qualified.
- **B — hybrid enumeration at 31–48 bits** per SCALE_SYNTHESIS.md §4.2: "a
  hybrid that seeds candidate subsets from the join tables and decides them
  with the native solver (charged per base), at 31–48-bit sizes.
  Acceptance: cold cost below both pure arms on the same frozen fixtures."

## Questions

- A: can every run record be made independently replay-verifiable — a third
  party re-derives the whole case from the record plus the fixture alone,
  without the producer driver — and can the uncharged root-finder fallback
  path be made failure-complete in the ledger?
- B: at 31–48-bit curve sizes, does the join-table-seeded hybrid meet the
  §4.2 acceptance (cold cost below both pure arms)?

## Mechanism A (frozen): receipt infrastructure

### A1. Explicit derived stream maps

Every v2 record materializes, per attempt, the exact derivation stream:

- the target scalar `d = target_scalar(fixture_id, replicate, r)` (the
  `target-selection` stream, frozen cross-implementation in
  `aps_pair_root_join.rs`),
- per attempt `n`: the seed `child_stream_seed(fixture_id, replicate,
  "base-selection", n)` and the **materialized base points** `[x, y, u, v]`
  of every drawn point, in draw order.

The replay tool re-derives the base from the seed alone (SplitMix64 +
`draw_base` with the recorded `q = [d]G`) and must reproduce the materialized
base exactly. Acceptance R1: exact reproduction on every v2 record, else
FAIL.

### A2. Materialized paired-workload hashes

For the hybrid and join arms, the pair tables of every attempt are hashed
canonical-form: SHA-256 over the sorted `(RootKey, sorted payload list)`
serialization (insertion order never enters the digest). Per-attempt digests
are recorded (`pair_workload_digests`), plus `table_inserts` and
`common_keys` per attempt. Acceptance R4: the digest is invariant under
payload insertion order and changes under any payload/key change (unit
tested); the replay tool rebuilds the tables from the re-derived base and
recomputes both digests, must match (R2).

### A3. Failure-complete charged accounting for the fallback path

`NativeCounters` gains `fallback_events: Vec<FallbackEvent>` (`#[serde
(default)]`, backward compatible with v1 records) where
`FallbackEvent = { x: [u64; 4], gcd_degree: u32, roots_returned: usize }`,
recorded at the exact point `roots_counted` returns `None` and the
uncharged `find_roots_fp64_cz` fallback fires; and `cz_attempt_cap: u64`
(`#[serde(default = 64)]`, the frozen cap; production never changes it;
tests may lower it to force the path). The record's `ledger_complete` flag
is `rootfind_fallback == 0`. Acceptance R5: on every record
`rootfind_fallback == fallback_events.len()` and the flag is consistent; a
forced-cap test (cap = 1 on a degree-≥3 gcd with multiple roots) produces
events with the correct subset and gcd degree; any record with
`rootfind_fallback > 0` fails cell/rung acceptance with full event detail
(no silent uncharged work).

### A4. Signed output inventories

After all records of a run directory are written, the driver signs an
inventory: `INVENTORY.json = { entries: [{ path, sha256, bytes }],
inventory_sha256, public_key_hex, signature_hex, created_utc }`, where
`inventory_sha256 = SHA-256` of the canonical (sorted by path) entries
serialization and `signature_hex` is an **ed25519** signature of that digest
by the run's ephemeral key (`ring` 0.17 — already in the lockfile via
rustls-ring; no new version enters the lock; declared dependency addition).
The private key is written beside as `inventory.key` and is a **seal key,
not a custody key**: anyone holding the public key can verify the seal, but
the producer could re-sign tampered content — content independence comes
from A1–A3/R2, not from the signature alone (declared). Acceptance R6: the
signature verifies against the recorded public key; any file modification
or deletion in the directory makes verification FAIL.

### A5. External independent replay tooling

New binary `src/bin/aps_receipt_replay.rs` — a separate executable that
never calls the producer driver. For each v2 record it, from the fixture
alone:

1. regenerates the a3 fixture from its frozen generator spec and asserts
   equality with the recorded fixture fields;
2. re-derives the target scalar and every base (A1/R1);
3. re-runs the arm's solver on the re-derived base and compares the verified
   tuple set, ledger totals, counters, fallback completeness, gate verdicts
   and witness recomputation (`d` from the labels, `[d]G = Q`);
4. rebuilds the pair tables and recomputes the digests (A2/R2) where the arm
   has them;
5. verifies the inventory (A4/R6) when one is present.

Exit code 0 only when every record verifies. Acceptance R2/R3: the tool
passes on an untampered run directory and **rejects** a directory where any
single byte of any record field, ledger count, base point or inventory entry
was flipped (tamper test, unit + integration, frozen list in "Test plan").

## Mechanism B (frozen): hybrid enumeration

`hybrid_solve(curve, base, g, q, r, led, ctr, stop_on_success)`:

1. build both pair tables exactly as `join_base` does (`build_pair_table`
   on parts 0–1 and 2–3), fully charged to the ledger;
2. iterate common keys in sorted `RootKey` order; for each, emit the unique
   candidate index tuples `idx = [i1, i2, i3, i4]` from the two payload
   lists, deduplicated by `idx` (same dedup semantics as `join_and_verify`);
3. decide each candidate with the native solver `solve_subset` (charged per
   base), collecting every verified root;
4. in ladder mode stop at the first verified informative relation; in
   exhaustive mode decide every candidate.

There is no algebraic difference between the join arm's affine verification
and the native decision: both decide the same link system on the same
candidate set — the common-key condition is exactly the vanishing of the
Sylvester resultant (exact per the L4 theorem, verified by the toy parity
9/9 and the resultant control 256/256), and `solve_subset` decides the
existence of a zero-sum for the same 4-tuple. The hybrid therefore replaces
the join arm's per-candidate affine check (~≤320 charged ops over the 8 sign
patterns) with the native decision (~200–400 charged ops) — same
per-draw success set, same supply, higher per-candidate constant. This
analysis is frozen as prediction P2 below; the run measures it.

## Scope and enumeration (frozen)

- **Arms per (fixture, replicate)**: `hybrid` (above), `join` (the existing
  L4 ladder arm, `join_base` with `stop_on_success = true`), `native` (the
  L2B rung arm, `native_solve_whole_v` under the retry loop). All three on
  the same drawn bases (same streams).
- **Profile**: balanced parts only (the join arm's better profile on 5 of 6
  rung-replicate pairs measured 2026-12-15; unequal is out of scope).
- **Retry cap**: `LADDER_CAP = 64` attempts (frozen in L4); a case that
  exhausts it is recorded `found_informative = false` with the full charged
  cost of 64 attempts.
- **Budgets**: wall 300 s per case for the `native` arm at sizes where one
  base enumeration is expected to exceed it (recorded `censored = true` with
  the subsets completed); no wall budget for `hybrid`/`join` (their per-case
  costs are the measurement; the durable-job wrapper bounds the panel).
- **Cold cost** = `total_field_ops + total_group_ops` summed over attempts
  until the first verified informative relation (the rung-record metric),
  with the complete per-attempt ledger recorded alongside.

## Fixtures and seeds (frozen)

- **Fixtures**: the deterministic a=−3 prime-order generator
  `prime_fast::find_a3_curve(bits, residue_mod_4 = 3)` at
  `bits ∈ {31, 40, 48}` → fixture ids `A3-31`, `A3-40`, `A3-48`
  (`p ≡ 3 mod 4`, `a = p − 3`, smallest-x generator, prime order `r`).
  **M31 is excluded** (audit 2026-12-16: the M31 task is not re-launched;
  no new smaller-field trials for it — the 31-bit fixture is a new,
  independent curve, not an M31 trial, and nothing in this run is M31
  evidence). The old schedules, the H16/panel seed manifest (blob
  `028c3a55d2b5241a80a81c6351d89923fd837400`) and the `rr-native-*` record
  dirs are untouched; this experiment has its own seed manifest (the
  `target-selection` and `base-selection` streams of the new ids).
- **Replicates**: 0, 1, 2. Target `d = target_scalar(fixture_id, replicate,
  r)`; `Q = [d]G` (ladder convention; the fixture carries `q = (0, 0)` as
  placeholder). Base draws via `child_stream_seed(fixture_id, replicate,
  "base-selection", attempt)`; base size `s = ladder_base_size(r)`
  (expected ≈ 144 / ≈ 1356 / ≈ 5400 — computed at runtime, recorded).
- **Toy parity fixtures** (receipt demonstration only, not the hybrid
  acceptance): T101/T211/T1009 at their frozen s=16 bases — hybrid verified
  set must equal the exhaustive oracle (H-parity, frozen below).

## Acceptance and decision rules (frozen)

### Receipt acceptance (A)

- **R1** stream-map re-derivation exact on every v2 record.
- **R2** replay tool recomputes verified sets, ledgers, counters, gates,
  witnesses and pair digests from the fixture alone; all match.
- **R3** tamper rejection: the tool exits non-zero with a reason on every
  tamper in the frozen list; passes untampered.
- **R4** digest canonicality (order-invariance, sensitivity) unit-tested.
- **R5** fallback completeness on every record + forced-cap test.
- **R6** inventory signature verification + modification/deletion rejection.

Any of R1–R6 failing after implementation leaves the receipt gaps OPEN:
no new comparison claim is qualified and the infrastructure is fixed before
merge (kill rule K2).

### Hybrid acceptance (B) — verbatim from SCALE_SYNTHESIS §4.2

> Acceptance: cold cost below both pure arms on the same frozen fixtures.

Operationally: for each fixture, over the 3 replicates, median hybrid cold
cost < min(median native cold cost, median join cold cost), where a censored
native arm counts as "high" (it did not complete within budget; the hybrid
passing that fixture then rests on the completed join arm only and the
record says so — no stronger claim).

### Qualification band (declared now, before any run)

Predicted outcome (P2): the hybrid cannot pass acceptance against the join
arm — the native decision replaces a verification that is never free, so
hybrid cold cost ≥ join cold cost structurally, with the per-attempt
overhead amortized over ≈0.05 candidates/draw to ≤ ~2%. Frozen
qualification: if acceptance fails **only** against the join arm, and on
every uncensored fixture hybrid < join × 1.02 and hybrid < native × 0.1
(native completed), the run record qualifies the hybrid as "at parity with
the join arm within the declared decision-overhead band; structurally
dominant over native enumeration at 31–48 bits", and the hybrid lead is
**stopped under the kill rule** (no retry reduction, no supply gain for cold
cost — the §4.2 hope is falsified by measurement, as the L2 1.05× solve
hypothesis was before it). If acceptance passes against both arms on every
fixture, the hybrid lead proceeds to the next measurement (batched
inversion/sqrt per §4.3) under a fresh protocol.

### Kill rules

- **K1 (hybrid)**: acceptance fails on every fixture → hybrid lead stopped,
  clean-negative run record; deliverable A ships independently.
- **K2 (receipts)**: any R1–R6 failure → receipt gaps stay open, no
  qualification, fix before merge.
- **K3 (censoring)**: not a kill; censored arms are recorded as censored
  and no claim extends beyond the completed evidence.

## Frozen predictions (fixed before any run)

- **P1 (structural)**: hybrid < native × 0.1 on every fixture where native
  completes. Rationale: Θ(s²) table build + ≈0.05 decisions/draw vs Θ(s⁴)
  enumeration; measured rung ratios 7–631× (2026-12-15) support it. Expected
  magnitudes: ≈300× at 31 bits; censored (not completed) at 40/48.
- **P2 (vs join)**: hybrid ≥ join on every fixture and replicate; the
  acceptance against the join arm FAILS. Rationale: identical per-draw
  success sets (exact resultant ⟺ link-system solvability), additive
  decision overhead, ≈0.05 candidates/draw ⇒ expected gap 0–2%.
- **P3 (supply)**: hybrid recovers the same relation set per successful draw
  as the join arm (identical seeding); the 1/8.8 supply gap vs whole-V
  enumeration persists. (Descriptive; measured on toy parity.)
- **P4 (descriptive)**: join cold cost grows ≈ Θ(√r · log p) across 31→48
  bits (≈10× per 9-bit step in the table term, retry ≈ constant).

A prediction is confirmed or falsified by the run record as written; none
is adjusted after the fact.

## Charged ledger (frozen)

The existing `aps_pair_root_join::Ledger` (complete charging at the
primitive: field ops, group ops, table inserts, base draws and rejections,
join probes, sign-pattern checks, final checks, inversions) is the only cost
account; wall times are diagnostics on the shared host. The hybrid arm adds
no uncharged work: table build charges as in `join_base`; every native
decision charges through `solve_subset`; the fallback path is the A3
failure-complete event stream.

## Record schemas (frozen)

- `exp-amo-rh/case/v1` — one record per (fixture, replicate, arm), fields:
  `schema, source_commit, fixture { id, p, a, b, r, g, q_placeholder,
  generator_spec { kind: "a3", bits, residue_mod_4 } }, arm, replicate,
  base_size, attempts_used, found_informative, censored, derived_streams {
  target_scalar, attempts: [{ attempt, seed, base_points }] },
  pair_workload { per_attempt: [{ digest_t1, digest_t2, table_inserts,
  common_keys }] } | null, native_counters (hybrid/native arms),
  fallback_events, ledger_complete, per_attempt_ledgers, costs { cold_field,
  cold_group, cold_total, wall_ms, budget_ms, censored }, verdicts { parity,
  acceptance }, source_commit.
- v1 L2B records (`exp-amo-l2b/cell/v1`, `exp-amo-l2b/rung/v1`) are NOT
  rewritten; the replay tool reads them as "receipts absent" (reported, not
  failed) — their claims stay governed by the L2B audit-response.
- Run directory: `research/prime_field_amadori_leads_20261214/runs/rh-20261216/`
  + `RECORDS.sha256` (same format as the existing dirs) + `INVENTORY.json`
  + `inventory.key`.

## Test plan (frozen)

Unit (lib): stream-map re-derivation (A1); digest canonicality + sensitivity
(R4); fallback event capture + forced-cap completeness (R5, with
`cz_attempt_cap = 1`); inventory sign/verify + tamper rejection (R6);
`hybrid_solve` on T101/T211/T1009 exhaustively — verified set == oracle
(H-parity); `hybrid_solve` vs `join_base` on the T16 first base — equal
verified zero-sum sets (P3 mechanism check); `find_a3_curve` regeneration
determinism for the three fixtures.
Integration (bin + test): the replay tool on a synthetic run directory
built by the receipts writer — PASS untampered; REJECT on each tamper in:
{record field flip, ledger count flip, base-point flip, seed flip, digest
flip, inventory entry hash flip, file deletion, inventory signature flip}.
The tamper list is frozen; every entry must reject.

## Sources checked (KB + repo)

- EXP-AMO-L2B-PROTOCOL.md audit-response section (receipt gaps list,
  blocker table) — PR #8511 branch, 2026-12-16.
- SCALE_SYNTHESIS.md §3 (retry factor dominance), §4.2 (hybrid design +
  acceptance, verbatim), §5 (honest limits).
- EXP-AMO-L4-PROTOCOL.md + `aps_pair_root_join.rs` (pair tables, resultant
  control, ladder conventions, `LADDER_CAP`, `ladder_base_size`).
- `prime_fast.rs`: `find_a3_curve` (deterministic a=−3 prime-order
  generator, MAX_BITS = 62), `point_order_hasse` (Hasse-interval BSGS).
- Merged PR #8050 replay doc (`research/prime_field_evidence_status_20261211/STATUS.md`):
  the record-replay precedent — witness/custody separation, independent
  verification from fixtures alone.
- KB receipts for this session: "hybrid enumeration join table elliptic
  curve discrete logarithm", "receipt replay certificate independent
  verification benchmark record signed", "charged accounting failure
  complete fallback path counter ledger" — best hit
  `source:6fd87d049de9d19c9c3be46f8559f87b` (crypto:docs/ACTIVE.md), which
  surfaced the merged replay lane PR #8050 (no conflict).

## Non-claims

- No PCC claim, leaderboard row or speed claim; every number is
  `[pcc:unverified]` until the claim gates run.
- No deployed-curve attack; toy/synthetic fixtures only.
- Nothing here is M31 evidence and the M31 task is not re-launched.
- No exponent or sub-rho claim from these cells; slope statements across the
  three sizes are three-point descriptive fits.
- The inventory signature is a seal, not a custody signature (A4); content
  independence is A1–A3/R2.
- Old records, schedules and seed manifests are preserved; no rewrites.