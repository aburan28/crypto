# Protocol: the witness-carrying D-table route at its own optimal base size

Study ID: `crypto-ksum-dtable-20261209` (round: k-SUM oracle, branch
`research/ksum-oracle-round-20261209`, PR #7579).
Protocol version: v1 (frozen 2026-12-09, before any run).
Policy: `isogeny-labs/experiment-seeds/v1`. Track: generic decomposition
(L1/LEDGER vocabulary); the applicable generic-group bounds are documented
below and are not claimed against.

## 1. Question

The pinned goal (ACTIVE.md): a decomposition engine for a factor base of
B = r^beta points that answers a residual faster than generic k-SUM by
r^(1/5), every cost charged. L1 (fp_ic_lanes, 2026-11-30) priced six
mechanisms (N1-N6) for the single-fresh-residual query and found none below
the generic floor; LEDGER K9 reads the table-lookup bound as forcing the
m=4 table class to stop at e = 1/2 and 2/5 on a non-table query. But the
LEDGER's master model, applied to the **witness-carrying D-table route at
its own optimal base size** (not at the target's B = r^(1/5)), gives a
corner nobody has measured:

- Materialize D = S2_signed + S2_signed with one witness pair per entry
  (setup ~B^4/2 group additions; |D| ~ B^4/4 entries, 16 B each).
- A residual query is ONE hash lookup: hit -> witness -> one weight-4 row;
  miss -> refusal certified by the complete table (exactly K3's "the oracle
  must answer 'no' in polylog time too", at O(1)).
- Collection: A = B·r/|D| walk attempts (c_walk ~ 2-4 adds each).
- Total(B) = B^4/2 + c_walk·4r/B^3 + LA; optimum B^7 = 6·c_walk·r, i.e.
  B ∝ r^(1/7), total ∝ r^(4/7): **e = 4/7 ≈ 0.571, below the incumbent
  2/3 ≈ 0.667**, while 2/5 < 1/2 remains out of table reach (K9
  consistent). Memory stays feasible at the route's own B (|D| ~ B^4/4:
  ~76 MB at r = 2^44).

Derived predictions (labelled; measurement decides): cold-total adds ratio
D-table/base at their own optima ≈ 5-8× at r = 2^24-2^31, growing as
r^(2/21) (≈ 20-300× at 2^36-2^44, constants from c_walk); refusal rate
(measured hits/attempts) ≈ |D|/r; per-residual cost ratio ≈ 1/D (the
mechanism). PR #4924 recorded the dense B^4 materialization cost at the
TARGET's B (p^(4/5) cold) without witness recovery; L1's N2 analyzed the
Hellman/Fiat-Naor TM corners, not full materialization; this corner
(own-optimal B, witness-carrying, refusals certified) is unmeasured.

## 2. Arms (paired, one harness, counted adds as the metric)

- `dtable` (candidate): the route above. Signed S2 built from the factor
  base (one point per small x, canonical ±y folded by storing both signs
  with their witnesses); D = S2s + S2s materialized with one witness pair
  per distinct sum (keep-last, collisions counted); residuals on the
  Jacobian walk (ec_ic_graph sampler pattern, WALKS=2, BLOCK=1024,
  batched inversion); one hash probe per residual; hit -> weight-4 row
  s1(u_i + u_j) + s2(u_k + u_l) - b·d = a in Z_n; Echelon LA; d recovered;
  [d]G = Q verified in-process.
- `fullprobe` (baseline, the lab incumbent m=4 decomposition): signed S2
  with an x-index (setup ~B^2 adds); each residual probes all D ≈ 2B^2
  entries (x(R − a) lookup per entry, batch-inverted subtractions, counted
  as adds per the L1 convention); hit -> the same weight-4 row; same LA
  and verification.

Both arms run on identical curves/targets/factor bases; residual streams
are arm-specific but frozen per arm in the manifest (declared independent
per the seed policy; the target/d-sidecar seed is shared). Baseline
cross-check: the harness's fullprobe per-relation cost at beta = 1/5 is
compared against L1's recorded c_rel grid (same curve family, same unit) —
an accounting control, labelled cross-study.

## 3. Instances (frozen)

Curve family (L1's, for comparability): y² = x³ − 3x + 40 over the first
prime p > 2^k with p ≡ 3 (mod 4) and prime group order r. Sizes
k ∈ {24, 28, 32, 36} (in-batch both arms; base at beta=1/3 completes at
these sizes per L1's grid). k = 40: D-table arm in-batch; baseline cited
from L1's capped grid (labelled cross-study, cap recorded).

Base sizes: dtable at its own optimum B_dtab(k) = round((6·c_walk·r)^(1/7))
with c_walk = 3 (the frozen constant; the realized c_walk is recorded);
fullprobe at beta = 1/3 (its own optimum, B_base = round((3r/2)^(1/3)))
and at beta = 1/5 (the L1 grid point, for the accounting control).

## 4. Seeds (frozen before outcomes)

- Master seed: SHA-256 of UTF-8
  `isogeny-labs/crypto/ksum-dtable/2026-12-09/v1` (emitted by the harness
  `--manifest-only` into `seed-manifest.json`, committed before any run).
- Fixture seed per (size k, replicate s in 1..3): big-endian first 8 bytes
  of SHA-256(`ksum-dtable/fixture/v1` || 0x00 || master32 || p u64 BE || k
  u8 || s u8). Target sidecar: d_true = splitmix64(fixture) mod (r−1) + 1
  (the source-defined SplitMix64 of prime_graph_ic_ladder.rs); Q = [d]G.
- Residual streams: arm-specific, derived from the fixture seed with an
  arm-label domain (`ksum-dtable/residual/v1/dtable` and `.../fullprobe`),
  XOR-mixed into the walk seed; both frozen in the manifest. Shared
  target/d-sidecar seed; declared independent residual streams per the
  seed policy (algorithm-internal).
- No wall-clock/PID/entropy randomness. Replicates: 3 per cell.

## 5. Measurements, controls, falsification target

Per cell: counted adds by phase (S2 setup, D setup, collection walks,
probe checks, LA field mults recorded separately per §5a), hits, attempts,
measured refusal rate vs the model |D|/r, table entries + bytes, peak RSS,
wall (practicality note only), recovered d vs sidecar, [d]G = Q. Controls:
(a) every relation re-checked as a group identity by independent uncounted
point arithmetic (L1 convention); (b) refusal soundness: on a small frozen
control curve, the table's membership predicate is brute-force checked
against exhaustive S2+S2 enumeration (every stored entry verified, every
sampled miss verified not-in-D by exhaustive enumeration); (c) the
fullprobe accounting control vs L1's recorded c_rel grid (cross-study,
labelled); (d) uncounted work listed per §5a: hash lookups (dtable: 1 per
attempt; fullprobe: D per residual — priced at the 0/0.1/1 GAE band, the
dtable arm's advantage holds across the band since its unpriced work is
~A lookups vs the baseline's ~A·D).

**Falsification target:** the D-table route is a measured improvement iff
its cold total adds at its own optimum are below the fullprobe's cold total
adds at its own optimum (beta=1/3) at >= 3 of the 4 in-batch sizes, with
all verifications passing and the refusal rate within 25% of the model.
Per-residual cost ratio ≈ 1/D confirms the mechanism; a ratio far from
1/D or a cold-total loss at any size is recorded and investigated (the
c_walk assumption, uncounted hash costs, and the LA are the suspect terms).
A win is an ADVANCE-class result only if the fitted exponent drops (4/7 vs
2/3); a constant-factor win at flat fitted exponent is engineering. No
vs_rho claim (rho not run in this protocol; the ledger's 1.25√r nominal
reference may be quoted beside, labelled).

## 6. Stop conditions

Per-cell wall cap 30 min (recorded if hit); max attempts 5e7 per arm-run;
RSS recorded per cell; shared non-isolated host, one batch, loadavg
recorded per cell.

## 7. Artifacts and replay

`research/ksum_oracle_round_20261209/`: PROTOCOL.md (this file),
seed-manifest.json, artifacts/*.json (per-cell + summary), SUMMARY.md.
Harness: `examples/prime_ksum_dtable.rs` (`--manifest-only`, run modes).
Unit tests: `cargo test --release --lib cryptanalysis::` (new tests pin
the membership predicate brute-force check and both arms' e2e recovery).
Development evidence on a shared host: no EKS, no VALIDATION.json, no
leaderboard row; every number `[pcc:unverified]`.

## Sources checked (KB + lab record)

- research-kb revision `d47bbc4827ae4884b5df841f6110b2f2` (last_refresh
  2026-11-20; ready=true; hybrid_current=false — lexical). Queries:
  "sumset table materialized witness decomposition polylog query"
  (hit `source:519811d7a804b3693fbe84a5fb2458ea`
  crypto-autoresearcher:ledger/hypotheses/H-ICEX-6f3e4b.yaml — sumset
  membership couples query time and query-time space, the coupling this
  round prices differently by moving work into setup at the route's own
  optimum); "sublinear k-SUM membership negative birthday floor generic"
  (hits: Wagner generalized birthday, Dai DL->k-sum, k-tree — the generic
  bounds documented in §1); "index calculus prime field four-sum relation
  S2 pair spectrum" (hits: crypto:research/notes/ecc2k130/
  FOUR_SUM_MEMBERSHIP_RESULT_20260925.md — binary-field four-sum, not
  prime). No KB record measures the D-table at its own optimum; the gap
  is stated, not assumed closed.
- Lab record read in full: `research/fp_ic_p25_20261129/LEDGER.md`
  (master model §1, P1 §3, Route A §4, K3/K5/K9, §7 candidate C-list);
  `research/fp_ic_lanes_20261130/L1_fourSum/NOTES.md` (N1-N6 ledgers,
  generic floor theta(β) = 7/4 − 1/(4β), measured grid, open thread on a
  non-generic predicate); `research/prime_3sum_graph_ic_20261208/` and
  `research/prime_compact_table_20261209/` (this session's merged
  rounds — the probe-pass plateau that opened this round).
- PR #4924's cost record (dense Theta(B^4) materialization at the target's
  B, p^(4/5) cold, no witness recovery) — cited from the LEDGER's §2.2.2
  setup-budget line and the ACTIVE.md pinned-goal history.
## 8. Amendment v2 (2026-12-09, frozen before the 44-bit cells run): the ledger's frontier rung

The v1 matrix (SUMMARY.md, committed before this amendment) measured the
D-table route at 24-40 bit. The ledger's frontier rung (44 bit, the
boundary ledger's end_to_end_dlp rows) is added as a dtable-only extension:

- Curve: p = 17592186044399 = 2^44 - 17 (largest prime < 2^44 with
  p = 3 (mod 4) — the ledger anchor prime). The L1 family b=40 has
  composite order here (17592187030726, checked), so the deterministic
  ladder fallback `find_prime_order_curve(p, p-3, 1, 4096)` gives **b = 95,
  prime order n = 17592192476281 — the ledger anchor's order** (the
  boundary ledger's 44-bit record: "top_p 17592186044399 (n=17592192476281,
  a=-3)"), so the cross-study comparison against the ledger's recorded
  44-bit numbers is on the same group.
- Arm: dtable only, at the frozen rule B = round((18r)^(1/7)) = 118
  (|D| ~ B^4/4 ~ 4.9e7 entries ~ 780 MB; setup ~B^4/2 ~ 9.7e7 adds).
- Baseline: CROSS-STUDY, labelled — the ledger's recorded 44-bit graph-IC
  (2-sum pair-sum graph) numbers: wall 228-280 s, trials 3.26-3.87e9,
  pair build 3.02e8 → cold adds ≈ 3.6-4.2e9 (different host, different
  seeds, different pipeline; the in-batch fullprobe at beta=1/3 is
  memory-infeasible here: the S2 index at B ≈ 29,800 needs ~36 GB).
- Seeds: the v1 derivation unchanged; three fixtures (rep 1-3) appended to
  the manifest (amendment v2 records the append; v1 entries unchanged).
- Falsification: the 44-bit dtable cold adds vs the ledger's ≈3.6-4.2e9
  (cross-study): an improvement claim at the frontier requires the dtable
  cell below that range with all v1 verifications passing; a loss or a
  censored run is recorded as such. The exponent fit gains a sixth size
  (T2 discipline still owed: held-out beacon + independent replay).
