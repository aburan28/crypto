# EXP-AMO-SCALE — Amadori hybrid mechanism at 56/60 bits; the 64-bit blocker

Status: **frozen 2026-12-17 before any measurement run.** All predictions and
thresholds are `[pcc:unverified]`. Goal 3 of the APS recursive chain after
merged PR #8512 (Goal 2 receipts + hybrid enumeration, `5011687c02`) and
merged PR #8534 (Goal 2 closeout, `93fc49fa95`). Owner request: extend the
Amadori technique for prime-field ECDLP and make it actually usable at scale.

Predecessor protocol: `EXP-AMO-RH-PROTOCOL.md` (frozen 2026-12-16), whose
merged panel (`runs/rh-20261216/`, 36 records) was independently replayed on
merged main (durable job `g3-replay-20261217`: `RESULT: PASS (36 verified, 0
skipped, 0 failed)`, seals OK). This protocol extends that mechanism to larger
fixtures with **no code change**; the scale delta is fixture size plus a
memory-calibration probe.

## Questions

- Does the frozen hybrid/join mechanism complete at 56-bit curve sizes within
  a generous cap on this machine, and does it scale to 60 bits?
- What is the exact resource blocker at 64 bits, stated with arithmetic, and
  what would unblock it?

## Mechanism (frozen: reuse, no new solver code)

The EXP-AMO-RH mechanism is reused exactly as frozen there:

- `hybrid_solve` — both pair tables built as `join_base` does, common keys in
  sorted `RootKey` order, native `solve_subset` decisions per candidate;
- `join_base` — the L4 ladder arm (`stop_on_success = true`);
- the native retry loop — `native_solve_whole_v` under the retry loop, 300 s
  budget per case;
- `ladder_base_size(r)` (smallest multiple-of-4 k with k⁴ ≥ 3r), balanced
  parts `[s/4; 4]`, `LADDER_CAP = 64`, target/base seed streams
  (`target_scalar`, `child_stream_seed(..., "base-selection", n)`).

If any code change is needed to run at 56/60 bits, that is a protocol
deviation: it must be declared, committed and reviewed **before** the first
run, and the frozen mechanism text above must be amended in the same commit.
No deviation is expected (the driver `aps_pair_root_join_check.rs` parses any
`A3-<bits>` id and `find_a3_curve` supports bits ≤ 62).

## Memory model (frozen derivation; probe-calibrated)

The binding resource is pair-table memory. Derivation (verified against the
48-bit records):

- balanced parts give each ladder table `(s/4)²` pairs; each pair emits 2
  distinct `RootKey`s; total insertions per attempt per arm = `s²/4`
  (48-bit anchor: `5392²/4 = 7,268,416` — matches the recorded
  `table_inserts` exactly);
- `hybrid_solve`/`join_base` keep **both** tables alive simultaneously during
  the join loop, plus a `keys: Vec<&RootKey>` view;
- per-entry cost model `B ≈ 88–96 B` (hashbrown ≈ 56 B/key at 7/8 load +
  glibc 16 B payload rounded to a 32 B chunk + 8 B per key in the view);
- peak ≈ `2 tables × 2(s/4)² entries × B = B · (s²/8)`.

| size | expected r    | expected s  | entries/table | total entries (2 tables) | projected peak @ 88–96 B |
|------|---------------|-------------|---------------|--------------------------|--------------------------|
| 52   | ≈ 4.5e15      | ≈ 10,700    | ≈ 1.4e7       | ≈ 2.9e7                  | ≈ 2.5–2.8 GB             |
| 56   | ≈ 7.2e16      | ≈ 21,560    | ≈ 5.8e7       | ≈ 1.2e8                  | ≈ 10–11 GB               |
| 60   | ≈ 1.15e18     | ≈ 43,116    | ≈ 2.3e8       | ≈ 4.6e8                  | ≈ 41–45 GB               |
| 64   | ≈ 1.8e19      | ≈ 86,252    | ≈ 9.3e8       | ≈ 1.9e9                  | ≈ 164–178 GB             |

Expected s values are computed at runtime by `ladder_base_size` and recorded;
the table is the frozen model, not the measurement. The unequal 4:2:1:1
profile makes the peak worse (table t1 alone holds `s²/4` insertions); it is
out of scope (balanced only, as in EXP-AMO-RH).

**64-bit blocker (stated, not dropped):** projected peak ≈ 164–178 GB exceeds
the 91G machine RAM and the 44G `exp compute` cap under the frozen
two-tables-alive implementation. Raising the exp cap cannot help. The
fixture generator additionally caps at `MAX_BITS = 62` (`prime_fast::
find_a3_curve`), so `A3-64` cannot even be constructed today. Unblock path:
a space-reduced/streaming table implementation (separate future goal); not a
cap raise, not this protocol.

**60-bit gate (frozen):** the 60-bit stretch runs only if the 52-bit probe's
measured per-entry cost `B_probe` projects a peak
`B_probe × 4 × (s60/4)²` entries ≤ 37.4 GB (85% of the 44G compute cap; at
the expected `s60 ≈ 43,116` this means `B_probe ≲ 80 B/entry`). If the gate
is closed, K-B applies and 60 bits is declared blocked pending the
space-reduced implementation.

## Scope and enumeration (frozen)

- **Probe (calibration)**: fixture `A3-52`, hybrid arm only, replicate 0, one
  case, wrapped in `/usr/bin/time -v` under `exp compute`. Purpose: measure
  actual peak RSS, fit `B_probe`, calibrate the 56/60 projections. Its record
  and RSS log land in the run directory (below) and are replay-verifiable.
- **56-bit primary panel**: arms `hybrid`, `join`, `native` × replicates 0, 1,
  2 = 9 cells. Native budget 300 s per case (carried from EXP-AMO-RH; a
  censored native cell is recorded `censored = true`, not a kill).
- **60-bit gated stretch**: arms `hybrid`, `join` × replicates 0, 1 = 4 cells,
  only if the gate above opens; no native arm at 60 (Θ(s⁴) enumeration is
  budget-censored by construction at ≥ 48 bits; a rerun adds no information).
  If replicate 0 is censored/OOM'd, K-B fires and replicate 1 is not run.
- **Per-cell wall caps** (wrapper bounds, not the driver's): 6 h per cell at
  56 bits, 12 h per cell at 60 bits, enforced by `timeout` around each cell
  invocation inside the durable job. A killed cell gets no record; the run
  summary records it as capped with the elapsed time (deviation from EXP-AMO-RH
  declared: there, hybrid/join had no wall bound at all because the panel was
  minutes-scale; here the durable wrapper is the bound).
- **Retry cap**: `LADDER_CAP = 64` attempts; exhausted cases recorded
  `found_informative = false` with the full charged cost of 64 attempts.
- **Profile**: balanced parts only.

## Fixtures and seeds (frozen)

- **Fixtures**: the deterministic a=−3 prime-order generator
  `prime_fast::find_a3_curve(bits, residue_mod_4 = 3)` at
  `bits ∈ {52, 56, 60}` → fixture ids `A3-52` (probe), `A3-56`, `A3-60`
  (`p ≡ 3 mod 4`, `a = p − 3`, smallest-x generator, prime order r;
  MAX_BITS = 62 so 60 is constructible, 64 is not).
- **M31 is excluded** as in EXP-AMO-RH: no new smaller-field trials for M31;
  these fixtures are new independent curves and nothing here is M31
  evidence. The old schedules, the H16/panel seed manifest (blob
  `028c3a55d2b5241a80a81c6351d89923fd837400`) and the `rh-20261216` records
  are untouched; this experiment has its own seed manifest (the
  `target-selection` and `base-selection` streams of the new ids).
- **Replicates**: 0, 1, 2 (56-bit); 0, 1 (60-bit gated). Target
  `d = target_scalar(fixture_id, replicate, r)`; `Q = [d]G`; base draws via
  `child_stream_seed(fixture_id, replicate, "base-selection", attempt)`;
  base size `s = ladder_base_size(r)` (expected ≈ 10,700 / ≈ 21,560 /
  ≈ 43,116 — computed at runtime, recorded).

## Acceptance and decision rules (frozen)

### Receipt acceptance (R)

- **R1**: every record in the run directory passes
  `aps_receipt_replay` (exit 0) on the merged tree — the external verifier,
  never the producer driver.
- **R2**: the run directory carries `RECORDS.sha256`, `INVENTORY.json` and
  `inventory.key` (seal, not custody, as declared in EXP-AMO-RH A4).

Any R failure leaves the scale result unqualified: the infrastructure is
fixed before the result is cited.

### Frontier acceptance (F)

- **F1**: hybrid completes all 3 replicates at 56 bits within the 6 h cap,
  each with ≥ 1 verified informative relation.
- **F2** (only if the 60-bit gate opens): hybrid completes both gated
  replicates at 60 bits within the 12 h cap.

The **frontier declaration** is the largest size with F-completion:

- **K-A**: 56-bit hybrid capped/OOM'd/failing F1 on any replicate → stop the
  panel at 56; clean negative; frontier stays 48 bits (the mechanism does not
  scale to 56 on this machine under the frozen two-tables-alive
  implementation).
- **K-B**: F1 holds and (the 60-bit gate is closed, or the 60-bit stretch is
  capped/OOM'd on any replicate) → declare the **56-bit frontier**; 60 bits
  is blocked pending a space-reduced table implementation (separate goal).
- **K-C**: F1 and F2 hold → declare the **60-bit frontier**; 64 bits remains
  blocked as stated above.
- **K-D (probe)**: probe implied `B_probe ∉ [40, 200] B/entry` or probe peak
  RSS > 4.0 GB → the memory model is wrong: stop before the panel, recompute
  the 56/60 projections from the measurement, and amend this protocol in a
  committed amendment before any panel run (no run on a stale model).

Acceptance of the experiment = R1 + R2 + the frontier rule outcome + F1 (and
F2 if gated). Hybrid-vs-join cold-cost parity is **descriptive** here (the RH
panel measured join within ~0.028% of hybrid); no acceptance criterion rides
on it at scale.

## Frozen predictions (fixed before any run)

- **P1 (probe)**: implied `B_probe ∈ [60, 140] B/entry` and peak RSS ∈
  [2.0, 3.5] GB at the expected `s ≈ 10,700` (model: ≈ 2.9e7 entries ×
  88–96 B ≈ 2.5–2.8 GB). Outside → K-D.
- **P2 (56-bit timing)**: per-attempt hybrid `cold_total` median ∈ [5, 200] s
  (48-bit anchor 2.09 s × the s² table term ≈ 16× ≈ 33 s, band ×[0.15, 6]);
  wall median per replicate ≤ 2 h; completion within the 6 h cap.
- **P3 (60-bit timing, if gated)**: per-attempt hybrid `cold_total` ≤ 8× the
  56-bit median (model ×4); wall median per replicate ≤ 4 h; completion
  within the 12 h cap.
- **P4 (attempt counts)**: attempts per case ∈ [2, 32] at every executed size
  (48-bit observation: 4/15/5 across replicates; expected common keys per
  attempt ≈ s⁴/(64r) ≈ 3/64, size-independent by construction since
  s⁴ ≈ 3r).
- **P5 (56-bit memory)**: measured peak RSS at 56 bits within [8, 13] GB
  (model 10.2–11.2 GB). If > 14 GB, per-entry cost grows with table size
  (load-factor/allocator effects): recompute the 60-bit projection from the
  56-bit measurement before running the gated stretch, and record the
  deviation.

A prediction is confirmed or falsified by the run record as written; none is
adjusted after the fact.

## Charged ledger (frozen)

The existing `aps_pair_root_join::Ledger` (complete charging at the
primitive: field ops, group ops, table inserts, base draws and rejections,
join probes, sign-pattern checks, final checks, inversions) is the only cost
account. Wall caps and `/usr/bin/time -v` RSS are diagnostics beside the
ledger, never substitutes. The probe's RSS log is committed beside its
record; no new record field is added (the schema below is frozen unchanged so
the existing replay tool verifies these records without modification).

## Record schemas (frozen)

- `exp-amo-rh/case/v1` — unchanged from EXP-AMO-RH (the replay tool verifies
  this schema; no new fields are added for this experiment).
- Run directory:
  `research/prime_field_amadori_leads_20261214/runs/scale-20261217/` with
  `probe-52/` beside the panel records, plus `RECORDS.sha256`,
  `INVENTORY.json`, `inventory.key`, and `probe-52/rss-time-v.txt`.
- Older record dirs (`rh-20261216`, `native-20261215`, `ladder`) are not
  rewritten.

## Test plan (frozen)

1. **Probe**: `/usr/bin/time -v` around the driver invocation under
   `exp compute`; parse `Maximum resident set size`; fit `B_probe`; evaluate
   P1/K-D and the 60-bit gate.
2. **Panel**: S3 resume checkpoint complete (`scripts/checkpoint.sh init` +
   `push`, no `TODO(checkpoint)` markers) before launch; durable job
   `exp compute --durable --name g3-scale-20261217 --workdir <worktree>
   --log /tmp/opencode/g3/scale.log -- <driver>`; each cell wrapped in
   `timeout <cap>`.
3. **Replay**: `aps_receipt_replay` on the run directory at the merged tree;
   exit 0 required (R1); seals verified (R2).
4. **Hygiene**: file-scoped rustfmt clean on every touched file; no code
   change is expected — if one appears, the mechanism amendment comes first.

## Sources checked (KB + repo)

- EXP-AMO-RH-PROTOCOL.md (frozen predecessor; structure mirrored; its
  acceptance/kill-rule/prediction/ledger/record-schema sections are the
  template).
- `runs/rh-20261216/` (36 merged records): hybrid `cold_total` medians
  3.51e6 / 9.09e7 / 2.09e9 ns at 31/40/48 bits; wall medians 0 / 1 / 47 s;
  48-bit attempt counts 4/15/5; `table_inserts` = s²/4 verified exactly
  (7,268,416) — the memory-model anchor.
- `src/cryptanalysis/aps_hybrid.rs` (`hybrid_solve`: both tables alive during
  the join loop) and `src/cryptanalysis/aps_pair_root_join.rs`
  (`join_base`, `build_pair_table`, `RootKey`, `ladder_base_size`,
  `partition_sizes`) — the two-tables-alive basis for the blocker arithmetic.
- `src/cryptanalysis/prime_fast.rs`: `find_a3_curve` (deterministic a=−3
  generator, `MAX_BITS = 62`).
- KB receipt for this session: revision `60cbb2d67f504d5689d28ad66770ed53`,
  `last_refresh` 2026-12-15T15:53:51Z — queries on hybrid enumeration memory
  scaling and pair-table sizing surfaced no prior Amadori run at 56–60 bits
  in the KB (no conflict; scores are relevance, not truth).
- Independent replay of the RH panel on merged main (`g3-replay-20261217`):
  PASS, 36 verified, 0 skipped, 0 failed — the timing baseline this protocol
  extrapolates from is itself receipt-verified.

## Non-claims

- No PCC claim, leaderboard row or speed claim; every number is
  `[pcc:unverified]` until the claim gates run.
- No deployed-curve attack; toy/synthetic fixtures only.
- Nothing here is M31 evidence; the M31 task is not re-launched.
- No exponent or sub-rho claim; the 64-bit block is a resource statement with
  arithmetic, not an impossibility proof.
- The inventory signature is a seal, not a custody signature (EXP-AMO-RH A4);
  content independence is the replay tool (R1).
- Old records, schedules and seed manifests are preserved; no rewrites.