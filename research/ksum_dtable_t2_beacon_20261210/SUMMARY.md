# T2 held-out beacon — results (beacon-v1 + amendment v2)

Run 2026-12-10 on wrx90 (AMD Ryzen Threadripper PRO 9975WX, 64 threads,
~45 GB shared RAM; load 1.7–2.6 per PROTOCOL.md §8). Protocol frozen
before the run (PROTOCOL.md, committed `b6df9b3b28`); amendment §9 frozen
before the re-run (committed `44dc365947`). Harness
`examples/prime_ksum_dtable.rs --beacon`; the v1/v2 code paths are
unchanged (the v1 manifest regenerates byte-identically, checked twice;
the test suite passes, including the brute-force membership control).

## 0. Classification

**Generalization check on the frozen six-size fit: PASS at the held-out
size and at k=36; k=44 exposed a heavy-tailed walk-attempt distribution
against the frozen cap (2 of 3 fresh seeds censored one rank column short;
the amendment re-runs verified them at 2x cap).** No new exponent claim,
no T2 promotion — the round's claim stays ADVANCE with the fit
0.5692 vs predicted 4/7 = 0.5714 (SUMMARY §7 of the round, commit
`e147c81d76`), now with the T2 held-out-beacon discipline step discharged
at the sizes this host can reach [pcc:unverified].

## 1. Results (counted cold adds; setup = s2 + D-table, walks = attempts)

| k | rep | B | cold adds | setup (s2 + d) | walks | rank | verified | d==sidecar | sign mm | RSS |
|---|---|---|---|---|---|---|---|---|---|---|
| 36 | 1 | 53 | 5,724,089 | 1431 + 4,095,522 | 1,627,136 | 54/54 | true | true | 0 | 133 MB |
| 36 | 2 | 53 | 5,929,913 | 1431 + 4,095,522 | 1,832,960 | 54/54 | true | true | 0 | 133 MB |
| 36 | 3 | 53 | 6,380,473 | 1431 + 4,095,522 | 2,283,520 | 54/54 | true | true | 0 | 133 MB |
| 42 | 1 | 97 | 74,037,971 | 4753 + 45,182,018 | 28,851,200 | 98/98 | true | true | 0 | 2054 MB |
| 42 | 2 | 97 | 59,557,587 | 4753 + 45,182,018 | 14,370,816 | 98/98 | true | true | 0 | 2054 MB |
| 42 | 3 | 97 | 62,411,475 | 4753 + 45,182,018 | 17,224,704 | 98/98 | true | true | 0 | 2054 MB |
| 44 | 1 | 118 | 148,595,903 (censored) | 7021 + 98,588,882 | 50,000,000 (cap) | 118/119 | false | false | 0 | 4102 MB |
| 44 | 2 | 118 | 148,595,903 (censored) | 7021 + 98,588,882 | 50,000,000 (cap) | 118/119 | false | false | 0 | 4102 MB |
| 44 | 3 | 118 | 133,525,567 | 7021 + 98,588,882 | 34,929,664 | 119/119 | true | true | 0 | 4102 MB |
| 44 | 1 (amended, cap 1e8) | 118 | 163,458,111 | 7021 + 98,588,882 | 64,862,208 | 119/119 | true | true | 0 | 4101 MB |
| 44 | 2 (amended, cap 1e8) | 118 | 160,745,535 | 7021 + 98,588,882 | 62,149,632 | 119/119 | true | true | 0 | 4102 MB |

All cells: `sign_mismatches` == 0; the recovered d equals the sidecar
d_true and `[d]G == Q` was checked by scalar multiplication in every
verified cell. The k=36/44 setup adds reproduce the v1/v2-recorded values
exactly (seed-independent, as the protocol states).

## 2. Criterion verdicts (PROTOCOL.md §4, frozen before the run)

- **A. Recovery and verification:** 7 of 9 original cells verified;
  k=44 rep1/rep2 censored at the frozen 5e7 cap (rank 118/119, one column
  short, with 180/185 hits). Amendment re-runs of the same seeds at cap
  1e8 verified completely (§1). Censored cells stand in the record.
- **B. Setup determinism:** PASS. k=36: s2 1431, d 4,095,522 — exact.
  k=44: s2 7021, d 98,588,882 — exact. k=42: s2 4753 = B(B+1)/2 — exact;
  d = 45,182,018, ratio 1.0207 × B⁴/2 — inside the frozen [1.00, 1.06]
  band (the fitted sizes' measured ratios run 1.129 down to 1.017 with B;
  1.0207 at B=97 sits on that trend).
- **C. Held-out size k=42:** PASS. OLS prediction 63,577,480; measured
  74,037,971 / 59,557,587 / 62,411,475 — all inside the frozen
  [0.7, 1.4] × band, ratios 1.165 / 0.937 / 0.982, median 0.98× the
  prediction. The 2/3-exponent line (109,152,286 = 1.72× the prediction)
  is outside the band: the held-out size discriminates 4/7 from 2/3, and
  the measurement falls on the 4/7 side [pcc:unverified].
- **D. In-fit sizes, fresh seeds:** k=36 PASS — all three inside
  [4,244,123, 7,881,943], median 5,929,913 ≈ 0.98× the v1 median
  6,063,033. k=44: rep3 inside [93,718,777, 174,049,157] at 133,525,567
  ≈ 0.997× the v2 median; rep1/rep2 censored at the cap with lower-bound
  cold adds 148,595,903 (inside the band but unverified) — the amendment
  completed them at 163,458,111 / 160,745,535 (≈ 1.20–1.22× the v2 median,
  also inside the band).

## 3. The attempt-cap tail (new observation, recorded not fixed)

The walk-attempt distribution at 44 bit is heavy-tailed across the six
seeds total (3 v2 + 3 beacon): four seeds completed at 33.5–36.7M attempts
(the v2 trio and beacon rep3), two at 62.1–64.9M (the amendment re-runs) —
1.24–1.30× the frozen 5e7 cap, which truncated them at rank 118/119 with
the basis one column short despite 180/185 hits. Practical implication:
at 44 bit the frozen cap censors about a third of fresh seeds; a production
harness should either raise the cap to ≥ 1.3× the observed tail or stop on
rank completion rather than on attempts. The exponent fit is unaffected
(setup is seed-independent; attempts are seed noise around the fitted
line, and the amended cold adds stay inside the k=44 band).

## 4. What remains open (named, not claimed)

- **Full T2 item 6** (held-out instance ≥ 8 bits above the largest fitted
  size, `ecbench bound fit` per-phase upper limits, size range b ≥ 32 to
  b ≥ 56): blocked on this host by memory — at k=52, B ≈ 260 gives
  |D| ≈ 1.1e9 entries ≈ 96 GB RSS (measured 84 B/entry) against ~45 GB
  shared. Recorded open (PROTOCOL.md §6); the beacon's k=42 is a held-out
  size but not the item-6 held-out size.
- **Independent replay on a second host:** blocked on AWS credentials —
  `aws sts get-caller-identity` → NoCredentials and no
  `~/.config/checkpoint/upload-token` on wrx90; the EKS Spot and ephemeral
  EC2 routes need the same credentials. Recorded open (PROTOCOL.md §6).
- Round SUMMARY §4 follow-ups (c_walk refinement, K9 bound-scope
  formalization, the successor non-generic-predicate question) stay open
  on the round directory.

## 5. Sources checked (KB)

No new KB queries (PROTOCOL.md §7): the beacon executes the frozen round
protocol, adds no new mechanism or novelty claim; the v1 round's receipt
stands in `research/ksum_oracle_round_20261209/PROTOCOL.md` §Sources.
kb_status at freeze: ready, revision `d47bbc48`, last_refresh 2026-11-20
(stale — the work relies on the repository's frozen artifacts, not KB
recency).