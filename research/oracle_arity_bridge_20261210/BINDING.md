# Binding record: the k-SUM D-table route as the growing-arity candidate for LEAD-ICE-generic-oracle-arity-cost-floor

**Lead:** `LEAD-ICE-generic-oracle-arity-cost-floor` (family ic-engine,
crypto-autoresearcher `knowledge/leads/ecdlp/ic-engine/`, atlas state via KB
snapshot `d47bbc48`: disposition `open_next_step`, last_reviewed 2026-11-04).
**Bound:** 2026-12-10, OpenCode session `ses_da8d6de4dffe` (task T-134 line
of work; PR #7635), under the owner's lead directive after PR #7624.
**Standing:** a binding record over already-frozen, committed round
evidence — no new experiment, no new claim tier. Every number below is
cited from a committed artifact (paths in §4); nothing is recomputed in
scratch.

## 1. Triage context (why this lead)

Surveyed for the triage: the lead atlas (via the KB — the crypto-
autoresearcher worktree on this host is a blobless sparse checkout whose
files are AES-256-SIV vault ciphertext with no key present: `vaultctl
status` → `worktree state=locked tracked=200041`, no `~/.cavault-key`, no
`$KEY`, no conductor secret), this repo's `research/*_leads_*` directories,
the 2026-12-10 prime-field assessment backlog
(`research/prime_field_new_leads_20261210/REPORT.md` — T-135 executes its
split-graph and GAG discriminators, T-138 the Kaarelson mirror, T-137 the
S_3 normalization), the lead heatmap's assignments
(`research/prime_ic_lead_heatmap_20261114/assign/`), and the recent session
logs for ownership.

The heatmap (2026-11-14) recorded this lead `closed_obstructed` for "Generic
(enumerative / MITM / free) decomposition oracles cannot reach rho at any
arity" — that obstruction stands and is **not** contested here: the bound
candidate makes **no sub-rho claim** (§2.8). The atlas YAML's open branches
("A FREE control, growing arity, actual oracle output/rank semantics and the
uniform model-to-algorithm bridge are separate branches which the model does
not establish and which remain pursued") are where the binding lands: the
lead's `next_action` asks to "bind one concrete free- or growing-arity
candidate to an executable oracle with exact output semantics, yield tails,
useful-rank stopping, setup, memory, m!-uniformity and complete charged
cost." The k-SUM D-table round (PR #7579, merged `a191648a50` lineage) and
its T2 held-out beacon (PR #7624, merged) are that candidate, measured on
53 verified cells. The bound idea-PR `IDEA-20261109-c6732a` (#3189) is
merged; no session owns this lead.

## 2. The binding, requirement by requirement

### 2.1 Candidate identity

The **D-table route**: D = S2_signed + S2_signed materialized with witness
storage — one witness (i, j, sign) per table entry; a residual query is a
membership decision against the complete table, so refusals are certified
in O(1) by the table's completeness (no re-enumeration). This is a
**growing-arity** oracle: the effective decomposition arity is absorbed into
the materialized table rather than into an enumerated k-tuple loop, and its
measured cost law is setup ≈ B⁴/2 (the B(B+1)/2 unsigned pair sums, doubled
and signed) plus sublinear walk attempts A — not the fixed-arity model's
B^k oracle cost.

### 2.2 Executable oracle

`examples/prime_ksum_dtable.rs` on main: both arms (dtable + fullprobe
baseline), the frozen protocol (`research/ksum_oracle_round_20261209/
PROTOCOL.md`, v1 + amendment v2 §8) and seed manifests (v1/v2 + beacon
`research/ksum_dtable_t2_beacon_20261210/seed-manifest.json`), `--beacon` /
`--only-k` / `--only-rep` / `--max-attempts` modes, and tests including the
brute-force membership control (2 passing at every commit).

### 2.3 Exact output semantics

Per cell the oracle emits: `attempts` (walk steps), `hits` (witnessed
decompositions found), `rank`/`need_cols` (basis completion state),
`sign_mismatches`, `verified_dg_eq_q` (`[d]G == Q` checked by scalar
multiplication), `d_agrees_sidecar` (recovered d equals the validation-only
sidecar d_true). Verification status: **53 cells** (42 v1/v2 + 9 beacon +
2 amendment) — every completed cell has `verified_dg_eq_q` true,
`d_agrees_sidecar` true, `sign_mismatches` 0; the 2 censored cells stand
with `verified` false and are labelled censored (never dropped).

### 2.4 Yield tails

Coverage (refusal) model: refusal rate ≈ 1 − |D|/r — measured 0.999996 at
44 bit with |D|/r ≈ 2.8e-6 (round SUMMARY §7), matching the model. Hit
counts per cell range 54–92 (36 bit), 98–189 (42 bit), 135–150 (44 bit).
The **walk-attempt tail** at 44 bit is heavy: across the six seeds total
(3 v2 + 3 beacon), four completed at 33.5–36.7M attempts, two at 62.1–64.9M
(1.24–1.30× the frozen 5e7 cap, which truncated them at rank 118/119 with
180/185 hits); the amendment re-runs at 1e8 verified both (beacon SUMMARY
§3). The tail is recorded, not fixed (frozen constants).

### 2.5 Useful-rank stopping

The collection loop stops on rank completion: `basis.rank() < need_cols`
with `need_cols = B + 1` (the frozen protocol). The beacon's censored cells
demonstrate the stopping rule is the right one: they held rank 118/119 with
plenty of hits — the walk had not exhausted relations, the attempt cap had.
A production harness should stop on rank completion (or size the cap ≥ 1.3×
the observed tail); the counted-cost accounting is unaffected (beacon
SUMMARY §3).

### 2.6 Setup and memory

Setup is seed-independent and deterministic: `s2_setup_adds` = B(B+1)/2
(exact at every size); `dtable_setup_adds` measured ratios to B⁴/2: 1.129
(24 bit, B=32... the smallest fitted B) down to 1.017 (44 bit, B=118), with
the 42-bit held-out cell at 1.0207 (B=97) on the same trend (beacon SUMMARY
§§1–2). Memory: RSS 133 MB (36 bit), 2.05 GB (42 bit), 4.1 GB (44 bit);
currency |D| = Θ(r^(4/7)) — ~780 MB at 44 bit, ~2^50-feasible on this host,
not 2^256 (round SUMMARY §7). The 44-bit in-batch fullprobe baseline is
memory-infeasible here (~36 GB S2 index at B ≈ 29,800) — hence the
cross-study frontier comparison, labelled.

### 2.7 m!-uniformity

The fixed-arity model's m! factor prices permutational redundancy in
enumerated k-tuples. This oracle does not enumerate ordered k-tuples: the
B(B+1)/2 unsigned pair sums are materialized once, signed, and deduplicated
by hash; a query reads the complete table. **No m! multiplier appears in
the measured cost law** (setup B⁴/2 + A, six-size fit 0.5692 ≈ 4/7 — the
fit's slope is the arity-cost exponent, not an m! term). This is stated as
a structural property of this oracle with the measured cost behind it; it
does **not** extend the fixed-arity model — the model-to-algorithm bridge
stays open (§3).

### 2.8 Complete charged cost (and what is not claimed)

Cold end-to-end accounting (setup + walks, all counted, every answer
verified): in-batch cold-add ratios against the fullprobe 2SUM baseline on
identical instances: **6.98× / 9.90× / 12.19× / 21.87× at 24/28/32/36 bit**;
six-size exponent fit **0.5692 vs predicted 4/7 = 0.5714** (within 0.4%;
T2 held-out beacon: the held-out size k=42 lands on the fitted line, the
2/3-exponent line excluded — PR #7624). Frontier rung: 44-bit D-table median
133.9M cold adds vs the ledger's recorded 44-bit graph-IC ≈ 3.6–4.2e9 →
**26.9×–31.4× fewer adds (cross-study, labelled**: different host, seeds,
pipeline). Classification: **advance** (the fitted exponent falls on
identical instances). **Not claimed:** sub-rho (no rho arm was run this
round — the baseline is the incumbent IC decomposition, fullprobe 2SUM),
2/5, T2 promotion, 256-bit. The lead's discriminator ("a verified candidate
with complete sub-rho cost would advance the open bridge") is therefore met
at the binding level — verified candidate, complete charged cost — with the
sub-rho comparison named as the open next measurement, not asserted.

## 3. What this binding does not close

- **FREE control** (the lead's other open branch): untouched.
- **Uniform model-to-algorithm bridge**: the fixed-arity model still does
  not cover this oracle class (its B^k oracle cost is not the D-table's
  setup-plus-sublinear-walk law). The binding is the first **measured point
  below the model's obstruction classes** (ENUM/MITM/MITM_CAPPED), not a
  model extension.
- **Sub-rho vs rho at these sizes**: the rho arm is unrun — named next step.
- **Complete-real-model infrastructure item** (the lead's `verification=
  null` after the 1,800 s build timeout): separate, untouched.
- **Atlas YAML update**: blocked on this host — the crypto-autoresearcher
  vault key is absent (`vaultctl status`: locked; no `~/.cavault-key`, no
  `$KEY`, no conductor secret). The lead's disposition update lands at the
  next atlas review by a key-holding session; **this record is the
  authoritative interim**, and the heatmap's `closed_obstructed` vs the
  YAML's `open_next_step` discrepancy is resolved as above (fixed-arity
  sub-rho closed; the growing-arity branch open and now bound).

## 4. Numbers cited (committed artifacts)

| quantity | value | source (committed) |
|---|---|---|
| in-batch cold-add ratios 24/28/32/36 bit | 6.98×/9.90×/12.19×/21.87× | `research/ksum_oracle_round_20261209/SUMMARY.md` §0 |
| six-size fit vs 4/7 | 0.5692 vs 0.5714 | same, §7 (fit at commit `e147c81d76`) |
| 44-bit frontier adds vs ledger | 133.9M vs 3.6–4.2e9 (26.9×–31.4×, cross-study) | same, §7 |
| refusal at 44 bit | 0.999996 ≈ 1 − \|D\|/r | same, §7; beacon SUMMARY §1 |
| setup ratios dtable/B⁴/2 | 1.129 → 1.017 (24→44 bit); 1.0207 at B=97 | beacon SUMMARY §§1–2 |
| RSS per size | 133 MB / 2.05 GB / 4.1 GB (36/42/44 bit) | beacon SUMMARY §1 |
| walk-attempt tail | 4/6 seeds 33.5–36.7M; 2/6 at 62.1–64.9M; censored rank 118/119 | beacon SUMMARY §3 |
| verification | 53 cells, 0 sign mismatches, d == sidecar, [d]G == Q | round + beacon artifacts |
| prior state of the lead | zero sub-rho ENUM/MITM cells (EV-SEMBIN-b6d042); ECC2K-130 FREE at m=3: 2^68.58 vs rho 2^60.81 | lead YAML via KB (chunk `49bb608d…`) |

## 5. Sources checked (KB)

kb_status: ready, revision `d47bbc48`, last_refresh 2026-11-20 (stale —
noted; the binding relies on this repo's committed artifacts, not KB
recency). Queries: "untriaged ECDLP leads next discriminating experiment
prime field"; "decomposition engine not yet pursued negative result open
lead"; "LEAD-ICE-generic-oracle-arity-cost-floor";
"LEAD-ICE-decomposition-probability-audit"; "disposition open_next_step
lead next discriminating step measured". Sources read:
`source:fb25034d0e7afe55e6ab8f7483fea9cb` (the bound lead, chunks
`49bb608d…` + `9b55debc…`); `source:8cc204b5e291256af4c7bb4156f1b07c`
(the sibling probability-audit lead — ruled out this round: its BATCH-79a580
needs the sibling repo's F-1/F-2 fixture infrastructure, lower leverage than
the binding); `source:001ce72910bb6f8d30c08150d89719f5` (atlas README hit).
The sibling probability-audit lead stays open and unbound — named as the
next lead candidate after this binding.