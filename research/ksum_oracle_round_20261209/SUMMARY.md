# Results: the witness-carrying D-table route at its own optimal base size

Study `crypto-ksum-dtable-20261209` · protocol v1 (`PROTOCOL.md`, frozen
pre-run) · seed manifest `seed-manifest.json` (master
`30391c1bf1eb81df4401770415c1012ed072a673742ccd63ca73ccb741edc33c`) ·
branch `research/ksum-oracle-round-20261209` · PR #7579 · round opened
after the v3 probe-pass plateau (PR #7578, merged).

**Every number here is development evidence on a shared, non-isolated host,
`[pcc:unverified]`.** Counted adds are the metric (wall is a practicality
note); no vs_rho claim; no leaderboard row; no VALIDATION.json.

## 0. Decision

**The D-table route delivers the predicted exponent.** Fitted over the five
measured sizes (24–40 bit, medians of 3 replicates, OLS on log2):

| arm | fitted d(log adds)/d(log r) | model |
|---|---|---|
| **dtable (own optimum B)** | **0.5740** (n=5) | 4/7 = 0.5714 |
| fullprobe beta=1/3 (its optimum) | 0.7062 (n=4) | 2/3 = 0.6667 (L1 measured 0.668 at 18–30 bit; the finite-size bias direction matches) |
| fullprobe beta=1/5 | 0.8430 (n=4) | sub-optimal beta (L1: 0.801) |

**In-batch cold-total ratio dtable vs fullprobe at beta=1/3** (identical
curves/targets/seeds; median of 3): **6.98× (24 bit), 9.90× (28), 12.19×
(32), 21.87× (36)** — growing with size as the exponent gap r^(2/21)
requires. 39/39 cells verified: `[d]G = Q` in-process, d == sidecar, 0
sign mismatches in both arms; the D-table membership predicate passed the
brute-force control (key set == exhaustive S2s+S2s, every stored witness
re-sums).

Classification (AGENTS.md §3): **advance** — the fitted exponent falls
(0.706 → 0.574) on identical instances; the method does something the
incumbent generic-decomposition pipeline cannot (refusals certified by the
complete table at O(1), moving the cost into setup at the route's own
optimal base size). It is NOT a 2/5 claim (4/7 > 2/5; K9's table-class
reading stands: below 1/2 needs a non-table query), NOT a T2 claim (5
sizes; T2 needs 6+), NOT a vs_rho claim (rho not run in this protocol).

## 1. Per-cell results (medians of 3; counts in group adds)

| k | B_dtable | dtable cold adds | B_fp3 | fullprobe β=1/3 cold adds | ratio | fullprobe β=1/5 | dtable refusal |
|---|---|---|---|---|---|---|---|
| 24 | 16 | 51,464 | 293 | 387,639 | 6.98× | 2,053,142 | 0.9985 |
| 28 | 24 | 247,884 | 738 | 2,454,219 | 9.90× | 17,053,225 | 0.9996 |
| 32 | 36 | 1,278,946 | 1861 | 15,593,319 | 12.19× | 197,238,930 | 0.9999 |
| 36 | 53 | 6,063,033 | 4689 | 142,944,165 | 21.87× | 2,196,083,274 | 1.0000 |
| 40 | 79 | 29,726,936 | — | cross-study (L1 capped grid, 32-relation cap) | — | — | 1.0000 |

(Per-replicate values in `artifacts/`; the 40-bit baseline is cited
cross-study per PROTOCOL §3, labelled.)

## 2. Model verification

- Cold adds vs the protocol's model B⁴/2 + A (A = walk attempts): measured/
  model = 1.085 (24 bit) → 1.018 (40 bit) — the small-k excess is the S2
  setup and walk overshoot; the model is confirmed at the frontier.
- Refusal rate 1 − |D|/r tracks the coverage model (|D| ∝ B⁴ = r^(4/7) ≪ r
  at the route's optimum: refusals → 1 as r grows, exactly the K3
  "answer no in polylog time" regime the table certifies).
- The frozen c_walk = 3 in B = round((18r)^(1/7)) is conservative: the
  realized walk cost is ~1 add per attempt, so the frozen B sits slightly
  above the true optimum (a refinement worth ~the (3)^(3/7) constant —
  named follow-up, not claimed).
- Accounting control vs the L1 grid (cross-study): fullprobe β=1/5 at 36
  bit measures 2.20e9 cold adds (B=147, probes 2.196e9); L1's recorded
  c_rel 9.58e6 × B=147 relations ≈ 1.41e9 — same order, L1's number is
  per-relation at a capped yield; the in-batch arms are the headline.

## 3. Honest limits

- **Memory is the route's currency**: |D| = Θ(r^(4/7)) entries (16 B each).
  Feasible to r ≈ 2^50 on this 45 GB host (|D| ≈ 2e9 ≈ 32 GB at the edge);
  NOT to r = 2^256 (|D| ≈ 2^145). The incumbent 2/3 pipeline has the same
  table limitation at 256 bits (D = B² = 2^170 at B = r^(1/3)); the lab's
  256-bit plan remains the algebraic track (F4/PKM). This route improves
  the generic-decomposition track within its memory-feasible range.
- The fitted exponent rests on 5 sizes (24–40 bit); T2 ("smaller exponent")
  needs 6+ sizes over 24+ bits with a held-out beacon — named follow-up.
- K9's table-lookup bound reading (S·T² ≳ r) is not formalized here: the
  D-table's S·T² = B⁴/2·polylog < r at the optimum, so either the bound's
  scope excludes table-setup-then-O(1)-query designs or the bound needs
  restating; the LEDGER notes the bound's arity is unstated in the relay.
  Recorded as an open obligation, not resolved.
- The 40-bit in-batch baseline is absent (L1's grid capped at 32
  relations); the ratio at 40 bit is therefore not claimed in-batch.

## 4. Next steps (named, per the success criterion)

1. **44-bit cell** (the ledger's frontier rung): B ≈ 105, |D| ≈ 3e7
   entries ≈ 480 MB — feasible here; baseline cross-study (the ledger's
   hash-arm 228–280 s wall / counted additions at 44 bit). Protocol
   amendment v2 (curve list + manifest v2) before running.
2. **c_walk refinement**: re-freeze B at the realized walk cost (~1 add),
   predicting a small constant gain ((3)^(3/7) ≈ 1.55× on the setup term).
3. **Six-size exponent fit + held-out beacon** (T2 discipline) and an
   independent replay on a second host.
4. **The bound question** (§3): formalize the table-lookup bound's scope
   for setup-then-query designs (Lean obligation candidate).
5. The 2/5 target itself remains open: 4/7 > 2/5; below 1/2 needs a
   non-table query (K9) — the L1 open thread ("a non-generic predicate
   whose false-positive rate on S2+S2 is below 1 at polylog cost") is the
   successor question.

## 5. Environment and run integrity

Host `wrx90` (AMD Ryzen Threadripper PRO 9975WX, 64 threads), shared,
non-isolated; loadavg 4–6 during the run (recorded per cell); rustc
1.100.1; run detached (nohup, immune to shell caps), per-cell artifacts,
EXIT 0; peak RSS 1.85 GB (dominated by the 36-bit fullprobe β=1/3 S2
index). One pre-run panic found by the e2e control (generator x=2 not a
residue at 24 bit — fixed to the first lifting x ≥ 2 before any cell ran);
two fullprobe-arm bugs (witness pairing, slope denominator) caught by the
e2e test before any measured cell.

## 6. Replay

```bash
cargo run --release --example prime_ksum_dtable -- --manifest-only
cargo run --release --example prime_ksum_dtable \
    --out research/ksum_oracle_round_20261209/artifacts
cargo test --release --example prime_ksum_dtable   # 2 passed
```

Source: `examples/prime_ksum_dtable.rs` (both arms, the D-table builder,
the brute-force membership control, the e2e tests). Curve family and orders
verified at runtime against L1's recorded primes (assert).

## Blocked debts (recorded, left open)

- `scripts/checkpoint.sh push`: no AWS credentials or upload token on this
  host; durable state carried by the pushed branch.
- `benchmarks/` copy + S3 raw data: same missing route; this study
  directory is the source of truth.
- PDF: no pandoc/matplotlib/rsvg in the base env; markdown + JSON
  artifacts committed instead.
## 7. Amendment v2 results: the ledger's 44-bit frontier rung (run 2026-12-09/10)

Protocol §8 (frozen before the cells run). Curve: p = 2^44−17 (the ledger
anchor prime), b = 95 by the deterministic ladder fallback (the L1 family
b=40 has composite order here — 17592187030726, checked), prime order
n = 17592192476281 — **the ledger anchor's order**, so the cross-study
comparison is on the same group. Dtable arm only at the frozen rule
B = round((18r)^(1/7)) = 118; the in-batch fullprobe at beta=1/3 is
memory-infeasible here (~36 GB S2 index at B ≈ 29,800).

| rep | B | cold adds | split (s2 + D-table + walks) | hits | refusal | verified | d==sidecar | sign mm | RSS |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 118 | 132,126,783 | 7,021 + 98,588,882 + 33,530,880 | 137 | 0.999996 | true | true | 0 | 4.1 GB |
| 2 | 118 | 135,257,151 | 7,021 + 98,588,882 + 36,661,248 | 150 | 0.999996 | true | true | 0 | 4.1 GB |
| 3 | 118 | 133,883,967 | 7,021 + 98,588,882 + 35,288,064 | 138 | 0.999996 | true | true | 0 | 4.1 GB |

- Model check: B⁴/2 + A = 9.69e7 + ~3.5e7 = 1.32e8 — matches the measured
  1.32–1.35e8; refusal 0.999996 matches 1 − |D|/r (|D|/r ≈ 2.8e-6).
- **Frontier comparison (CROSS-STUDY, labelled: different host, seeds and
  pipeline):** the ledger's recorded 44-bit graph-IC (2-sum pair-sum graph)
  ran 3.26–3.87e9 walk trials + 3.02e8 pair builds ≈ 3.6–4.2e9 cold adds
  (wall 228–280 s). The D-table median 1.339e8 is **26.9×–31.4× fewer
  adds** at the frontier rung — extending the in-batch 6–22× advance to the
  ledger's own frontier, with the same frozen verification discipline.
- **Six-size exponent fit (24–44 bit, medians of 3, OLS on log2): 0.5692**
  against the predicted 4/7 = 0.5714 (within 0.4%). The fit now spans six
  sizes; the T2 discipline (held-out beacon + independent replay on a
  second host) is still owed before any "smaller exponent" promotion —
  recorded as the open obligation, not claimed.
- The 44-bit cell ran detached (EXIT 0); the `--only-k` filter guarantees
  the v1 frozen artifacts were never overwritten.

Classification unchanged: **advance** (the frontier-rung ratio is
cross-study and labelled; the in-batch ratios of §0 stand as the
same-instance evidence). Memory currency unchanged: |D| = Θ(r^(4/7)) —
~780 MB at 44 bit, ~2^50-feasible on this host, not 2^256.
