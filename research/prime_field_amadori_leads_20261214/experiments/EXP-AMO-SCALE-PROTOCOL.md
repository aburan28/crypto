# EXP-AMO-SCALE — Amadori hybrid mechanism at 56/60 bits; the 64-bit blocker

Status: **frozen 2026-12-17 before any measurement run**, with two
amendments: **amendment 1 (driver reality), committed before the first
run**, and **amendment 2 (K-D recomputation: measured memory model, gate
outcome, 60-bit blocked declaration, record storage), committed after the
probe and the calibration run and before any panel run** — see the
"Amendment 2" section at the end; no frozen text is rewritten.

Amendment 1 aligned the run layout with driver reality:
the probe runs all three arms (the driver has no arm-restriction knob), wall
caps are per invocation, probe and panel are separate top-level run
directories (`rh_finalize` and `aps_receipt_replay` are non-recursive), the
probe RSS log lands beside the sealed directory (a file added after finalize
fails inventory verification), and P2's cited anchor is relabelled from
case-level to per-attempt — **band and thresholds unchanged; no prediction
was adjusted**. No run had happened when the amendment was committed. All
predictions and thresholds remain `[pcc:unverified]`. Goal 3 of the APS
recursive chain after merged PR #8512 (Goal 2 receipts + hybrid enumeration,
`5011687c02`) and merged PR #8534 (Goal 2 closeout, `93fc49fa95`). Owner
request: extend the Amadori technique for prime-field ECDLP and make it
actually usable at scale.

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

### Driver reality (verified against the source before the first run; amendment 1)

Read on `9b37a6ce1c` (branch head, driver unchanged from EXP-AMO-RH):

- `RH_ARMS = ["hybrid", "join", "native"]` — the `Rh` command runs **all
  three arms** for every (fixture, replicate) it is given; there is no
  arm-restriction knob. `--fixture` and `--replicate` are repeatable
  single-value flags (clap `Vec`), so one invocation = one fixture ×
  replicate × three arms.
- Records are written atomically per arm (`write_record_atomic` after each
  arm), and `rh_record_present` skips an arm whose record already exists —
  re-invocation is resume-safe, and a killed invocation can leave partial
  arm records on disk.
- `rh_finalize` runs at the end of **every** successful invocation: it
  writes `run-summary.json`, `RECORDS.sha256` and a freshly signed
  `INVENTORY.json` (new ephemeral key each time, old seal overwritten). It
  reads the directory **non-recursively** (top-level files only), as does
  `aps_receipt_replay` (top-level `*.json` only). Nested run directories are
  therefore invisible to sealing and replay.
- `verify_inventory` fails on **any unrecorded regular file** ("unexpected
  file not in inventory"), so nothing may be added to a sealed directory
  after finalize without re-sealing.
- `rh_stamp_fixture_acceptance` rewrites a fixture's records with the
  acceptance verdict once (and only once) the full 3 × 3 arm × replicate
  panel is on disk; partial panels stay `None`.

Amendment 1 aligns the protocol's run layout, probe description and wall
caps with these facts. No code change results from it.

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
- peak ≈ `2 tables × 2(s/4)² entries × B = B · (s²/4)` (per table: `(s/4)²`
  pairs × 2 keys = `s²/8` entries; verified: 52-bit total 2.9e7 = s²/4,
  × 88–96 B = 2.5–2.8 GB as tabled).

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

- **Probe (calibration; amendment 1)**: fixture `A3-52`, replicate 0, **one
  invocation** — the driver runs all three arms per invocation (hybrid, join,
  native under its 300 s budget), wrapped in `/usr/bin/time -v` under
  `exp compute`, `--out runs/scale-20261217/probe`. Purpose: measure actual
  peak RSS of the whole invocation (the arms run sequentially in one
  process; peak = max over arms, and hybrid/join carry the tables), fit
  `B_probe`, calibrate the 56/60 projections. The three arm records and the
  invocation's own seal land in the probe run directory (below) and are
  replay-verifiable on their own. The RSS log cannot live inside the sealed
  directory (`/usr/bin/time` reports at process exit, after finalize, and
  `verify_inventory` rejects unrecorded files): it is written to
  `runs/scale-20261217/probe-rss-time-v.txt`, a sibling of the probe
  directory, committed to git beside it and cited by the run report.
- **56-bit primary panel**: arms `hybrid`, `join`, `native` × replicates 0,
  1, 2 = 9 cells, executed as **three per-replicate invocations** (one
  invocation covers all three arms of one replicate). Native budget 300 s per
  case (carried from EXP-AMO-RH; a censored native cell is recorded
  `censored = true`, not a kill).
- **60-bit gated stretch**: replicates 0, 1 (amendment 1: the driver also
  runs the native arm at 60 bits — there is no way to suppress it; it is
  censored by the frozen 300 s budget like every arm at ≥ 48 bits, its record
  is kept as a censored record, and no decision rides on it). Hybrid and join
  cells: 4, only if the gate above opens. If replicate 0 is capped/OOM'd,
  K-B fires and replicate 1 is not run.
- **Wall caps (amendment 1: per invocation, not per cell)**: 6 h per
  invocation at 56 bits, 12 h per invocation at 60 bits, enforced by
  `timeout` around each per-replicate invocation inside the durable job's
  loop. An invocation covers all three arms of its replicate; the caps are
  generous against the projections (expected invocation wall ≈ minutes, with
  native contributing its 300 s). A killed invocation gets no record for the
  arm it was killed in; partial arm records are handled under "Seal
  recovery" below. Deviation from EXP-AMO-RH declared there: hybrid/join had
  no wall bound at all because the panel was minutes-scale; here the durable
  wrapper is the bound.
- **Seal recovery (amendment 1)**: every successful invocation re-seals its
  run directory at exit, so after a fully successful loop the panel seal is
  current. If the last invocation was killed and left partial arm records,
  the directory's seal is stale and replay would fail on "unexpected file";
  recovery is one seal-recovery invocation (`--out` = the panel directory,
  any already-completed fixture × replicate — every completed arm is skipped
  via `rh_record_present` and `rh_finalize` re-seals with everything
  present). Partial records are kept, never deleted; the run report states
  the cap and elapsed time per invocation. Replay runs only after seal
  recovery.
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
- **P2 (56-bit timing; amendment 1: anchor relabelled, band unchanged)**:
  per-attempt hybrid `cold_total` median ∈ [5, 200] s. The frozen anchor was
  cited as "2.09 s per attempt", but 2.09 s is the 48-bit **case-level**
  `cold_total` median (the sum over attempts, per the record schema). The
  corrected per-attempt anchor is `cold_total / attempts_used` ≈ 4.18e8 ns
  ≈ 0.42 s, consistent across all three 48-bit replicates (1.67e9/4,
  6.27e9/15, 2.09e9/5); × the s² table term (≈ 16× at 56 bits) ≈ 6.7 s —
  inside the frozen band [5, 200] s, which is not adjusted. Wall median per
  replicate ≤ 2 h; completion within the 6 h cap.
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
- Run directories (amendment 1 — two separate top-level directories; a
  nested `probe-52/` would be invisible to the non-recursive finalize and
  replay):
  - `research/prime_field_amadori_leads_20261214/runs/scale-20261217/probe/`
    — the probe invocation's three records plus its own `RECORDS.sha256`,
    `INVENTORY.json`, `inventory.key` and `run-summary.json`, sealed by that
    invocation's finalize;
  - `research/prime_field_amadori_leads_20261214/runs/scale-20261217/panel/`
    — the panel records plus the seals of the **last successful invocation**
    (every invocation re-seals the directory at exit; intermediate seals are
    overwritten by design);
  - `research/prime_field_amadori_leads_20261214/runs/scale-20261217/probe-rss-time-v.txt`
    — the probe's `/usr/bin/time -v` output, beside (not inside) the sealed
    probe directory, committed to git and cited by the run report.
- Older record dirs (`rh-20261216`, `native-20261215`, `ladder`) are not
  rewritten.

## Test plan (frozen)

1. **Probe**: one invocation `--out .../scale-20261217/probe --fixture A3-52
   --replicate 0` under `/usr/bin/time -v` and `exp compute` (amendment 1:
   all three arms run; peak RSS is the invocation max); parse `Maximum
   resident set size` from the sibling RSS log; fit `B_probe`; evaluate P1/K-D
   and the 60-bit gate **before** the panel launches.
2. **Panel**: S3 resume checkpoint complete (`scripts/checkpoint.sh init` +
   `push`, no `TODO(checkpoint)` markers) before launch; durable job
   `exp compute --durable --name g3-scale-20261217 --workdir <worktree>
   --log /tmp/opencode/g3/scale.log` running a loop of per-replicate
   invocations `--out .../scale-20261217/panel --fixture <A3-56|A3-60>
   --replicate <n>` (60-bit ones only if the gate opened), each wrapped in
   `timeout 21600` (56 bits) / `timeout 43200` (60 bits); seal recovery per
   "Seal recovery" above if the last invocation was killed.
3. **Replay**: `aps_receipt_replay` **separately** on the probe directory and
   on the panel directory at the merged tree (both non-recursive); exit 0
   required for each (R1); seals verified (R2).
4. **Hygiene**: file-scoped rustfmt clean on every touched file; no code
   change is expected — if one appears, the mechanism amendment comes first.

## Sources checked (KB + repo)

- EXP-AMO-RH-PROTOCOL.md (frozen predecessor; structure mirrored; its
  acceptance/kill-rule/prediction/ledger/record-schema sections are the
  template).
- `runs/rh-20261216/` (36 merged records): hybrid `cold_total` medians
  3.51e6 / 9.09e7 / 2.09e9 ns at 31/40/48 bits (**case-level** sums over
  attempts; the 48-bit per-attempt anchor is 4.18e8 ns, see P2 amendment 1);
  wall medians 0 / 1 / 47 s;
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

## Amendment 2 (2026-12-17, pre-panel): K-D recomputation — measured memory model, gate outcome, 60-bit blocked declaration, record storage

Committed after the probe and one calibration run and **before any 56-bit
panel run**, which is the K-D procedure itself ("stop before the panel,
recompute the 56/60 projections from the measurement, and amend this
protocol in a committed amendment before any panel run"). It appends to the
frozen text above; no frozen prediction, threshold or rule is rewritten.
P5 is **superseded** by §4 below (its text is preserved above unchanged).
All figures here are `[pcc:unverified]`.

### 1. K-D fired on the probe (measured, not modelled)

Probe: fixture `A3-52`, replicate 0, one invocation, all three arms
(`runs/scale-20261217/probe/`; RSS log `probe-rss-time-v.txt`, sibling):

- peak RSS **7,887,328 KiB = 8.08 GB** (`Maximum resident set size`);
- `s = 10,784`; `table_inserts = s²/4 = 29,073,664` **exactly** — the
  frozen counting anchor holds at 52 bits;
- hybrid and join: 11 attempts each, `found = true`, `censored = false`
  (case-level `cold_total` 1.983e10 ns, per-attempt ≈ 1.80e9 ns; join −
  hybrid = −1,537 ns, relative ≈ 7.8×10⁻⁶ % — descriptive only, no
  acceptance criterion rides on it); native censored at its 300 s budget,
  recorded as censored;
- implied per-entry cost, no fixed-term correction:
  8,076,623,872 B / 29,073,664 = **277.8 B/entry** (0.271 KiB/entry).

Both K-D conditions fired: implied B ∉ [40, 200] B/entry **and** peak RSS
> 4.0 GB. **P1 is falsified** (it predicted B ∈ [60, 140] and RSS ∈
[2.0, 3.5] GB). The frozen 88–96 B/entry model under-measured by a factor
≈ 2.9–3.1 at 52 bits. Unit note: GNU `/usr/bin/time` `kbytes` is KiB
(`ru_maxrss` on Linux); the earlier session shorthand "≈ 271 B/entry"
conflated KiB with decimal B — the corrected figure is 277.5 B/entry
(§2), and every verdict that used 271 (K-D fired, gate closed) holds
unchanged at 277.5.

### 2. Calibration measurement (two-point fit)

To separate the entry-proportional term from fixed overhead, a second RSS
measurement at a different size: fixture `A3-48`, replicate 0, one
invocation, fresh run directory `runs/scale-20261217/probe48/`, RSS log
sibling `probe48-rss-time-v.txt` (same wrapper: `/usr/bin/time -v` under
`exp compute`):

- peak RSS **1,978,812 KiB = 2.03 GB** (1.98 GiB) at `s = 5,392`, insertions
  7,268,416; wall 7:03; hybrid/join 4 attempts `found = true`; native
  censored; all three records written and sealed by the invocation's
  finalize;
- **determinism check**: the rerun reproduces the merged `rh-20261216`
  A3-48 rep0 hybrid record exactly — `attempts_used = 4`,
  `costs.cold_field = 1,671,737,630`, `costs.cold_group = 130`,
  `costs.cold_total = 1,671,737,760 ns`, byte-for-byte on the counted
  fields. The calibration is therefore the *same computation* as the
  independently replayed merged panel, with peak RSS the only new
  observable — the 48-bit point of the fit is not a different workload.

Two-point fit RSS(s) = F + B·s²/4 through (7,268,416 entries, 1,978,812
KiB) and (29,073,664 entries, 7,887,328 KiB):

- **B = 277.5 B/entry** (0.271 KiB/entry);
- **F ≈ 9.1 MiB** — small, so RSS is essentially the entry-proportional
  term. This is consistent with the analytical decomposition of the
  allocation path (verified against `aps_hybrid.rs` /
  `aps_pair_root_join.rs` before the probe): hashbrown ≈ 48 B entries at
  7/8 load; the `keys: Vec<&RootKey>` view's first 4-element allocation
  (64 B) rounded to an 80 B glibc chunk per key; hashbrown's hash array
  and growth transients; both tables alive during the join loop;
  fragmentation. All terms scale with entry count, hence the clean fit;
  the single-point probe estimate (277.8 B/entry with F = 0) agrees
  within 0.2%.

### 3. Recomputed projections (predictions, not measurements)

RSS(s) ≈ 9.1 MiB + 277.5 B × s²/4, with the expected `s` values of the
frozen table:

| size | expected s  | entries s²/4   | projected peak RSS        | vs frozen gate 37.4 GB |
|------|-------------|----------------|---------------------------|------------------------|
| 56   | ≈ 21,560    | ≈ 1.162e8      | ≈ 32.25 GB (30.0 GiB)     | **passes** (86% of gate; 75% of the observed 42.95 GB effective cap) |
| 60   | ≈ 43,116    | ≈ 4.647e8      | ≈ 128.9 GB (120.1 GiB)    | **fails** — 3.4× the gate |
| 64   | ≈ 86,254    | ≈ 1.854e9      | ≈ 516 GB (480.6 GiB)      | fails; also exceeds the 91G machine RAM |

Cap bookkeeping (observed, not assumed): the `experiments-compute.slice`
unit sets `MemoryHigh=36G`, `MemoryMax=44G` (systemd G = 10⁹ B), but the
runtime parent `experiments.slice` `memory.max` is 42,949,672,960 B =
40 GiB = 42.95 GB, which binds first. The frozen gate (37.4 GB = 85% of
44G) is therefore slightly optimistic against the effective cap; every
verdict below holds under both readings (85% of 42.95 GB = 36.5 GB; the
56-bit projection passes that too).

### 4. Gate outcome; 60-bit blocked declaration; P5 superseded

- **The frozen 60-bit gate is closed by measurement.** The gate requires
  `B_probe × s60²/4 ≤ 37.4 GB`, i.e. `B_probe ≲ 80 B/entry` at
  `s60 ≈ 43,116`; measured B ≈ 277.5 B/entry ≫ 80, projected peak
  128.9 GB ≫ 37.4 GB (and > 91G machine RAM, so even an uncapped host
  cannot run it under the frozen two-tables-alive implementation). **No
  60-bit run is scheduled.** Per K-B, 60-bit hybrid/join is **declared
  blocked** alongside 64-bit, pending a space-reduced/streaming table
  implementation (separate future goal; not a cap raise).
- **P5 superseded (pre-panel, per the K-D procedure).** The original P5
  band [8, 13] GB rested on the falsified 88–96 B model. Amended
  expectation for the 56-bit panel: measured peak RSS ≈ 32.25 GB
  (30.0 GiB), sanity band [26, 40] GB. The binding constraint for the
  panel is the hard cap, not the (60-bit) gate: an invocation OOM-killed
  above 42.95 GB fires K-A (stop at 56, clean negative, frontier stays
  48 bits); a completed invocation is evaluated on F1 as written. If the
  measured 56-bit peak lands outside [26, 40] GB, record the deviation
  and recheck the blocked-class arithmetic before any future gated run.
- The 56-bit panel schedule is unchanged: three per-replicate
  invocations, arms hybrid/join/native, 6 h cap each, durable job,
  seal-recovery step.

### 5. Record storage decision (GitHub 100 MB limit; S3 transport unavailable)

The probe records are 112,524,877 B pretty-printed each — over GitHub's
100 MB per-file hard limit — and record size scales ≈ linearly with `s`
(48-bit: 54,680,326 B; 52-bit: 112,524,877 B; ×2.058 per ×2 s), so the
nine panel records are projected ≈ 232 MB pretty-printed each (≈ 2.1 GB
total). Measured compression of the probe hybrid record: `xz -9` →
21,721,028 B (5.18×); `zstd -22` → 20,398,442 B (5.52×). Projected panel
record under `xz -9`: ≈ 45 MB, under the 100 MB limit.

S3 transport is unavailable on this box (`aws` has no credentials —
`NoCredentials`; the `isogeny` profile gets `AllAccessDisabled` on the
bucket), so the `tools/artifacts` push path cannot be used. Decision,
following AGENTS.md §13 (do not pre-compress text to get under the limit;
compress only when the file cannot be pushed at all):

- records **under** GitHub's 100 MB per-file limit are committed **loose**
  (plain JSON): the three `probe48/` records (54,680,326 / 54,680,323 /
  54,677,508 B) follow the merged `rh-20261216` panel precedent (same size
  class, same `large-file-ok` label);
- records **over** the limit cannot be pushed regardless of label (git
  protocol hard limit), so compression is forced: the three `probe/`
  records (112,524,877 B each) and the nine panel records (≈ 232 MB each
  projected) are committed as `<name>.json.xz` (`xz -9`; ≈ 21.7 MB each
  for the probe, ≈ 45 MB each projected for the panel);
- the seal files (`RECORDS.sha256`, `INVENTORY.json`, `inventory.key`),
  `run-summary.json` and the sibling RSS logs are always committed plain;
  `probe48/` joins the run layout as the calibration evidence of §2;
- replay (R1): for a directory with `.xz` records, hydrate with `xz -d`
  into a fresh temp directory together with the seals, then run
  `aps_receipt_replay` there — `xz -d` reproduces the exact bytes the
  seals pin, so `RECORDS.sha256` and the signed inventory verify
  unchanged; `probe48/` replays in place (records committed loose);
- PR #8537 carries the `large-file-ok` label (the large-files/artifacts
  escape hatch, as on merged PR #8512) — a declared deviation from the
  S3-first artifact policy, caused by missing credentials, not by
  preference;
- the pretty-printed originals stay on this machine under
  `runs/scale-20261217/` and are never rewritten; for the compressed
  records the committed `.xz` blobs are the durable copy.

### 6. What amendment 2 does not change

- The mechanism, fixtures, seeds, replicates, wall caps, retry cap,
  profile, record schemas (`exp-amo-rh/case/v1`, unchanged), acceptance
  rules R1/R2, F1, and the K-A/K-B/K-C frontier rules — unchanged. K-D's
  recomputation is done, so the panel launches on the amended model.
- P1–P4 texts — unchanged; P1 is falsified by the probe as recorded in
  §1, and K-D fired and was discharged by this amendment.
- No new solver code, no new record fields, no M31 work, no claim
  promotion: the non-claims above apply to this amendment verbatim.
