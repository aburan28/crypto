# EXP-AMO-CHAIN — Relocating APS relation collection to a small-degree isogeny destination

Status: **frozen 2026-12-19 before any implementation or measurement
run.** All predictions and thresholds are `[pcc:unverified]`. Follow-up to
the frozen EXP-AMO-L2B protocol (the native single-relation APS mechanism
relocated here) and to the measured facts of the merged G3 scale panel
(EXP-AMO-SCALE-PROTOCOL.md and amendments 1–2, PR #8537, merge
`4165c97298`). Owner direction, verbatim: Goal 4 approval "yes i would
like that"; mechanism "Both: re-examine + new mechanism"; scheduling "all
of above in parallel but focus on the chains". Governing requests:
"plesae extend the amadori technique for ecdlp", "and figure out a way to
make it actually usable at scale", "yes do that and please keep
recursiveley setting goals here". This protocol freezes the design only;
it asserts no mechanism advantage and records no result.

## Questions

The APS single-relation mechanism (EXP-AMO-L2B: fraction-free elimination
of σ/τ into univariate P₃/P₄ in α, Euclidean gcd, counted small-degree
root finder, back-substitution through `decode_root`) collects and solves
on the instance curve E itself, with E's own small-coordinate factor base.
Question: does **relocating the whole instance** — generator and target —
to a small-degree isogeny destination E′, and collecting APS relations
**natively on E′**, lower the charged total cost (chain construction +
transport + native collection + pullback verification, net of the APS
solve) against a matched native baseline on E?

The chain formulation is distinct from the four foreclosed or open prior
mechanisms cited below: it does not transport a factor base, push
relations forward, shop isogeny classes for index-calculus cost, or
decompose a chain-encoded factor base. It moves the target and generator
along a certified Velu chain and runs the native APS elimination at the
destination, charging every hop.

## Prior art (what this does NOT re-run)

- **A11 — isogeny-transported / volcano-level factor bases**
  (`LEAD-ICP-isogeny-transported-relation-yield`,
  `source:6dc4aae8f15ea3520242d94af9fcf8e8`, disposition
  `exhausted_at_scale`). Exact forecloses list: walking the isogeny
  volcano to a curve with better relation yield; transporting the factor
  base along an isogeny; crater versus floor index calculus; pushing the
  factor base forward along an isogeny with a kernel-closed base.
  Measured facts retained as priors here `[pcc:unverified]`: mean yield
  C(B+m−1, m)/N is base-independent (KN-FIND-007); isogenous curves share
  #E; the closure ledger records that an isogeny pushforward with a
  kernel-closed base collapses to index calculus on E′ with base |B|/ℓ —
  a relabeling. A11's revisit_when ("a coverage or variance excess that
  grows with field size; finish the 17 missing EXP-ECTD-0cf008 arms,
  32,768 targets each, via isolab-eks") is **not** invoked: no base is
  transported and no relation is pushed forward. The instance is
  relocated and collection is native at the destination, which the
  forecloses list does not cover.
- **B4 — class-representative IC selection**
  (`LEAD-STR-class-representative-ic-selection`,
  `source:1f0143c0861dc3a520739fdfb3eb4c44`, `closed_obstructed`, owner
  decision 2026-12-01). Counted gain exactly 0, wall gain at most about
  0.25% `[pcc:unverified]`: isogenous curves share #E, so rho benefits
  equally. Its preregistered revisit condition — a three-arm study
  showing charged S gain net of transport — never ran; the closure rests
  on B4 alone. This protocol is that measurement for APS specifically and
  adopts the 0.25% band as its kill condition.
- **Deuring / isogeny-graph smoothness factor bases**
  (`LEAD-ICP-deuring-isogeny-factor-base`,
  `source:ef2e2041b1a7d14bb7bbf66989db4495`, `open_unexamined`): path
  decomposition of E(F_p) points as a relation source. Cited only; not
  run here.
- **PKM chain factor base, Gröbner decomposition**
  (`crypto-autoresearcher:problems/pkm-isogeny-chain-factor-base-no-fast-decomposition.md`,
  status `open`): at toy scale the chain encoding makes Gröbner
  decomposition *slower* than structureless encodings of the same set
  (Singular + msolve; block order leaves about 2× over dense at m = 3,
  1.1–1.2× at m = 4) `[pcc:unverified]`. Scope distinction: decomposition
  cost of a chain-encoded base versus APS relation yield at a
  destination. Cited, not re-run. The stopped PKM tower cells (owner stop
  2026-12-01, "no further PKM cells") are not reopened; the PKM
  solver-axis toy diagnostics (PR #8520) are a separate line, not
  duplicated.

## Mechanism (frozen)

1. Instance: E/F_p with generator G and target Q = [d]G, d unknown, in
   the repository's fixture formats.
2. Chain: φ = ψ_k ∘ … ∘ ψ₁, each ψ_i a Velu isogeny of small prime degree
   ℓ_i from a kernel point on the intermediate curve. Native
   construction: `src/isogeny/velu.rs` (`velu_isogeny_from_kernel`,
   `velu_isogeny_2`, `velu_isogeny_odd`, `compose_isogenies`,
   `VeluIsogeny::evaluate`). Kernel certification and route records via
   `src/bin/isogeny_walk.rs` (ICV1/EC1 records, kernel-certified IW1
   routes, `isogeny_walk verify`). The chain benchmarks
   (`src/bin/chained_transfer_bench.rs`, `src/bin/endo_chain_bench.rs`,
   `src/bin/cryptopro_b_chain_sweep.rs`) are the declared cost references
   for hop and transport pricing; they are not re-run here.
3. Transport: φ(G) and φ(Q) computed natively, one Velu evaluation per
   hop per point.
4. Collection on E′: the native APS mechanism of EXP-AMO-L2B runs on the
   transported instance (φ(G), φ(Q)) with the destination curve's own
   small-coordinate factor base B′. No base is transported; no relation
   is pushed forward; every relation is native to E′.
5. Solve: APS on E′ recovers d mod r′, where r′ = ord(φ(G)). Declared
   precondition: deg φ coprime to r, so r′ = r and d is the original
   scalar. A cell violating the precondition is recorded as
   `noninvertible_transport` and excluded from the yield metric, never
   silently dropped.
6. Verification (acceptance certificate, every run): check [d]G = Q
   natively on E through the existing `decode_root` path.

Boundary handling, per cell and recorded, never silently dropped: kernel
point not on the intermediate curve or of wrong order → `kernel_defect`;
transport evaluation returns None → `transport_defect`; φ(G) = O →
`degenerate_transport` (excluded, recorded); APS root finder returns no
candidate → the cell records `no_relation` as in L2B, counted, never
discarded.

## Memory model (frozen derivation; carried from G3)

The chain route does not shrink the APS table: the table is over the
destination's factor base, the same size class as the native one. The G3
fitted memory model (amendment 2, `[pcc:unverified]`)

```
RSS(s) ≈ 9.1 MiB + 277.5 B × s²/4
```

with s48 = 5,392 (2.03 GB measured), s52 = 10,784 (8.08 GB measured),
s56 = 21,564 (32.19–32.26 GB measured) applies unchanged. The G3 56-bit
frontier and the 60-bit block (K-B: 128.9 GB ≫ the 42.95 GB
`experiments.slice` memory.max cap) carry over verbatim. This protocol
runs only where the native APS already fits under that cap: **≤ 52 bits**.
Chain construction and transport add O(k) field operations and O(1)
points of memory; they are charged in the ledger but never gate memory.

## Scope (frozen)

- Toy bits first: shared fixtures P_toy T101 (p = 101), T211 (p = 211),
  T1009 (p = 1009) and P_ladder T16 (p = 65,353), T20 (p = 550,813), P24a
  (p = 16,777,199) from `EXPERIMENTS.json` `shared_fixtures`, 3
  replicates per cell, native and chain arms paired per fixture and
  replicate.
- The 52-bit rung (fixture A3-52, the a = −3 bench-curve family of the G3
  protocol) runs only if the toy cells pass acceptance and the yield
  signal exceeds the A/A noise band; it is a durable job
  (`exp compute --durable --name g4-chain-<date>`), 6 h wall cap per
  invocation, resume-skip on `run-summary.json`, stop-on-failure.
- Degree ladder (declared before any run): total degree D = Π ℓ_i over
  D ∈ {2, 3, 4, 6, 8, 12, 16}, each ℓ_i prime, built as a deterministic
  greedy small-degree walk (each hop the smallest prime degree with a
  non-degenerate kernel point), certified by `isogeny_walk verify`.
  Transport cost is charged per hop. No degree extension beyond the
  ladder, and no fixture extension, without a new protocol.
- Run layout follows the SCALE precedent: probe and panel as separate
  top-level run directories; `rh_finalize` and `aps_receipt_replay` are
  non-recursive; replay directories run sequentially.

## Fixtures and seeds (frozen)

Shared fixtures from `EXPERIMENTS.json` (P_toy and P_ladder as listed
above); the 52-bit rung uses A3-52 per the G3 fixture definition (largest
prime p < 2^52 in the declared residue class, a = −3, smallest b giving
prime order, smallest-x generator). Seeds follow the frozen seed policy
(`docs/experiment-seeds.md`): the seed manifest is frozen before outcomes;
the APS stream seeds are derived per L2B. Chain kernel choices are a
declared deterministic walk, not a random selection, so the chain is a
pure function of the fixture and the degree ladder. No seed is selected
after outcomes.

## Acceptance and kill condition (frozen)

- Every run: pullback verification [d]G = Q passes natively on E; the
  destination scalar equals the native scalar wherever both arms ran
  (parity check).
- The yield metric is charged: verified APS relations per charged unit of
  work, destination arm versus native arm on the same fixture and
  replicate, in the repository's counted units.
- **Kill condition (frozen before any run):** if the chain arm's charged
  gain net of chain construction and transport — equivalently the yield
  gain after charging every chain cost — is **≤ 0.25% at every degree in
  the ladder on every toy fixture**, the chain route for APS is closed
  permanently at this scope (the B4 band, owner-decision framing). No
  degree extension and no fixture extension without a new protocol.
- A verification failure, a parity failure or an inventory failure is a
  defect: a new record, the affected cell re-run, never a silent drop.
- A timeout, crash or OOM is infrastructure signal, never evidence
  against the hypothesis (rule 5); the cell is re-run or recorded as
  censored.

## Frozen predictions (fixed before any run)

All `[pcc:unverified]`; fixed before any run.

- **P1 (base-independent yield, from A11's measured facts):** the mean
  APS relation yield at the destination is within the A/A noise band of
  the native yield, with no monotone gain in chain degree D.
- **P2 (charged overhead):** the charged total cost of the chain arm
  exceeds the native arm by at least the chain construction + transport
  cost (k Velu constructions + 2k point transports + verification), net
  of any yield difference, at every degree in the ladder unless P1 fails.
- **P3 (soundness):** pullback verification [d]G = Q and destination /
  native scalar parity hold on every run. A failure is a defect, not a
  negative.
- **P4 (memory):** the chain arm's peak RSS matches the native arm's
  within the G3 fit's ±0.25% band at the same fixture (the table is not
  smaller).

Decision: P1 and P2 both hold at every degree → close permanently (the
≤ 0.25% band). P1 fails (a yield excess grows with D) → the chain route
stays open and the next protocol prices construction cost against the
excess.

## Charged ledger (frozen)

Per cell, in the existing APS receipt fields plus a chain block:
`chain_degrees`, `chain_kernels` (certified), `velu_constructions`,
`transport_evaluations` (2 per hop), `aps_attempts` (capped as in L2B),
`relations_verified`, `solve_steps`, `verification_scalar_mults`,
`peak_rss_kib`, `outcome {recovered_scalar, verified_group_identity,
replay_status}`. Charged against the matched native baseline cell (same
fixture, same replicate, same attempt cap). Ledger rows follow the
EXP-AMO-SCALE charged-ledger format; every counter is emitted per cell.

## Record schemas (frozen)

- Run records follow the APS receipt schema read by `aps_receipt_replay`
  (schema, experiment_id, arm, fixture_id, seed_id, derived_seed,
  attempts_informative, attempts_noninvertible_B, attempts_invalid, …,
  outcome {recovered_scalar, verified_group_identity, replay_status}),
  extended with the chain block above.
- Seals: `run-summary.json` + `RECORDS.sha256` always plain; attempt
  records committed as `<name>.json.xz` (`xz -9 -k`, originals never
  rewritten) per amendment 2 §5 of the G3 protocol; replay via hydration;
  `probe/` loose.
- Every run leaves a `bench.record/v1` (`tools/benchrec.py`); the
  wall-clock `time -v` logs qualify (the h124/apchain precedent), prose
  marked "outside admitted performance results", `[pcc:unverified]`;
  validation only at `close`. The progress report is regenerated from the
  records.
- Checkpoint before every run: `CHECKPOINT_TRANSPORT=git`,
  `scripts/checkpoint.sh gate` (S3 has no credentials on this box —
  declared deviation carried from G3); the checkpoint ref is
  `refs/heads/checkpoints/crypto/opencode__aps-chain-<date>`.

## Test plan (frozen)

- Unit (cargo test, Rust only): Velu composition associativity and dual
  (`dual_isogeny_naive` round-trips against `velu_isogeny_2` /
  `velu_isogeny_odd` on the toy fixtures); `compose_isogenies` degree
  multiplicativity; kernel certification via `isogeny_walk verify`.
- Negative controls: a corrupted kernel (a point off the intermediate
  curve) must make transport fail loudly, not silently; a wrong scalar d
  must fail pullback verification; a degree ladder whose product is not
  coprime to r must record `noninvertible_transport`.
- Replay: `aps_receipt_replay <DIR>` per run directory, exit 0 with
  `RESULT: PASS` and seal `RECORDS.sha256: OK`; replay directories run
  sequentially (each 56-bit replay peaks about 27 GB; the 52-bit rung
  peaks lower, but sequential replay is the declared rule).
- Parity: destination scalar equals native scalar on every fixture where
  both arms ran.
- Every touched file is rustfmt-clean; `cargo test --release --lib` is
  green before commit; the PR body is linted with
  `python3 tools/pcc/pcc.py lint-prose --stdin`.

## Sources checked (KB + repo)

- research-kb revision `60cbb2d67f504d5689d28ad66770ed53` (last refresh
  2026-12-15T15:53:51Z, ready). Queries run 2026-12-19 for this protocol:
  isogeny-chain APS relocation (mechanism), transported factor base
  (negative form), APS relation yield destination curve (application),
  Deuring path decomposition (adjacent field). Source IDs read in full
  from the working tree: `source:6dc4aae8f15ea3520242d94af9fcf8e8` (A11),
  `source:1f0143c0861dc3a520739fdfb3eb4c44` (B4),
  `source:ef2e2041b1a7d14bb7bbf66989db4495` (Deuring), and the PKM chain
  problem record. What changed in the plan: the relocation framing
  (instance moves, collection native at the destination) is the only
  formulation A11's exact forecloses list does not cover; the ≤ 0.25% kill
  band is B4's measured wall band adopted for APS.
- EXP-AMO-SCALE-PROTOCOL.md + amendments 1–2 (frontier facts, fitted
  memory model, storage scheme, run layout).
- PRIOR_ART.md (chain-closure facts: ecdb `dlp_transfer` has no
  prime-field routes; COHOMOLOGY_COMPOSITION_GATE negative for smooth
  prime-to-r chains; EV-ECDLP-b3e847 weak-destination closed; ecdb chains
  secp256k1-only, length ≤ 2).
- Native tools confirmed on this branch: `src/isogeny/velu.rs` (802
  lines; `VeluIsogeny::evaluate`, `velu_isogeny_from_kernel`,
  `velu_isogeny_2`, `velu_isogeny_odd`, `dual_isogeny_naive`,
  `compose_isogenies`), `src/bin/isogeny_walk.rs` (class/walk/verify/
  traits/collect/plan routes, ICV1/EC1 records, kernel-certified IW1
  routes), `src/bin/chained_transfer_bench.rs`, `src/bin/endo_chain_bench.rs`,
  `src/bin/cryptopro_b_chain_sweep.rs`.

## Non-claims

- No PCC claim, leaderboard row or speed claim without the repository
  gates; every number here and in any run is `[pcc:unverified]`.
- No deployed-curve attack claim; no M31 evidence; the inventory
  signature is a seal, not custody.
- No PKM tower cell is reopened (owner stop 2026-12-01); the PKM Gröbner
  chain problem record is cited, not re-run; the PKM solver-axis toy
  diagnostics (PR #8520) are a separate line, not duplicated.
- A close (kill) closes only the exact tested scope: the toy fixtures and
  the declared degree ladder at the declared degrees (rule 6 — negative
  evidence closes only the exact tested scope).
- This protocol asserts no mechanism advantage; it measures one.
