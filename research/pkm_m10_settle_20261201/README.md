# PKM Kummer chain at m = 10 (and m = 9 reading A): degree-closure certificates under the corrected bar

Standing: **every number here is [pcc:unverified]**. No pcc claim was filed. This is a scratch mirror, not committed.

Parents: `research/pkm_m8_settle_20261115/` (instruments I4, certificate method, sigma_lo construction) and
`research/pkm_cost_rules_20261115/` (corrected bar s < (m-1)/2).
`PRESET.txt` was frozen at 2026-12-01T02:07Z, before any run, and its hash is in `PRESET.sha256`.

## Route

- `aws sts get-caller-identity` → `InvalidClientTokenId`, so isolab-eks is blocked.
- The runs were local: a container with 4 vCPU and 15 GB RAM, no swap and about 4 GB of disk free. No co-tenant
  msolve was running.
- One heavy job at a time. Heavy wall time was about 4.2 h, within the 7 h budget.
- No S3 upload and no benchrec record: S3 is blocked by the same credentials.

## Instruments

- **I4**: the patched msolve 0.6.5 (`MSOLVE_TRUNC_DEG`), sha256 `aee01193…`.
  - Selftest with the variable unset on m=8 N=8 r0: the `.out` file is byte-identical to apt msolve and the
    round-degree trace is identical (`data/selftest.txt`).
- **Certificates**: `scripts/i4tool.py` with Singular 4.3.2. All are FULL: every generator and every kept S-pair
  reduces to 0, and no leading term is constant.
- **I5** (degree-capped F4) is not in the built binary, so it was not used.

## Results (arm B, p = 2013265921; draws r0 and r1 gave identical |G| and δ in every finished cell)

| N | c | \|G\| | dim F_p[x]≤c | δ_c | pairs checked | msolve wall / RSS | ⇒ |
|---|---|---|---|---|---|---|---|
| 10, 11 | — | — | — | — | — | parent | D = 7 exact (parent) |
| 12 | 6 | 128 | 230230 | 93980 | 794 (+21) | 1 s | L = 7 |
| 12 | 7 | — | — | — | — | r0: censored twice | no U, no L=8 |
| 13 | 6 / 7 | 168 / 1173 | 296010 / 1184040 | 125054 / **318752** | 1275 / 16144 | 24 s, 0.28 GB | **L = 8** |
| 14 | 6 / 7 | 169 / 863 | 376740 / 1560780 | 162299 / **452663** | 1275 / 9538 | 3 s | **L = 8** |
| 15 | 6 / 7 | 170 / 837 | 475020 / 2035800 | 208554 / **613470** | 1275 / 9457 | 3 s | **L = 8** |

The two censored m=10 N=12 c=7 runs (r0):

| attempt | flags | result |
|---|---|---|
| 1 | default | Killed at RLIMIT_AS 13e9 (SIGSEGV) at 71 min. It was in the 4th degree-7 round with 9594 pairs. |
| 2 | `-m 5000` | Killed at 60 min, RSS 10.6 GB, still in degree-7 rounds. |

- In attempt 1 the degree-7 pair counts doubled each round (2096 → 4795 → 9594).
- Both runs got further than the parent's attempt (OOM at 4795 pairs), but neither reached a degree-8 pair.
- Whatever makes N=12 hard does not occur at N=13..15, which close at degree 7 within seconds. The cause was not
  investigated.

## Readings under PRESET.txt (corrected bars: α*(10,1)=0.0941, α*(10,2)=0.0363)

| reading | rungs | σ | verdict |
|---|---|---|---|
| A (msolve D, exact rungs) | N=10,11 only | — | **INCONCLUSIVE** |
| B primary (N=10..15) | U(12) missing | — | **INCONCLUSIVE** |
| B-sub (rungs with the required bound; declared in PRESET s2 as a weaker reading) | 10, 11, 13, 14, 15 | σ_lo = **0.244** | **KILL** (also ≥ closure bar 0.1893) |

- B primary, conditionally: it reads KILL for any U(12) ≤ 12. U(12) = 8 gives σ_lo = 0.229 and U(12) = 7 gives
  σ_lo = 0.257.
- No upper bound on D_PC(12) has been established, so the condition is stated and not discharged.
- Parent cost model, not deciding: at σ = 0.244 with w=1, the implied exponent is e = 0.671.

**m = 9 reading A** was not attempted. It needs four exact msolve runs at degree 8 (N=13 and 14, r0 and r1). Each
is at least as large as m=8 N=12, which took 33–42 min at 7.4 GB in the parent. After m=10 that does not fit the
remaining budget, and a single run cannot change the verdict.

Under the corrected bar α*(9,1) = 0.0924, the parent's m=9 reading B (σ_lo = 0.229) is still KILL.

## Predictions (PRESET s5)

| prediction | outcome |
|---|---|
| P1: N=12 c=7 needs more than 8 GB | Held: it was not finished even at 13 GB. |
| P2: N ≥ 13 c=7 censored | **Failed**: all of them finished in ≤ 24 s. |
| P3: reading A INCONCLUSIVE | Held for both m. |
| P4: any resolved B reading is KILL | Held (B-sub). |

## Deviations

- The PRESET s4(2) ladder-stop rule ("stop at the first censor") was read as applying within step (2). N=12 belongs
  to step (1), so N=13..15 were run. Disclosed.
- No r1 attempt at N=12 c=7, because r0 never finished.

## Limits

- Toy N ≤ 15, one presentation and one prime.
- D_PC is a property of this presentation, not an algorithm-independent ECDLP bound.
- The OLS slope is not an asymptotic statement.
- B-sub selects rungs by whether a bound is available, which may correlate with hardness.

## Files

- `analysis.json` and `scripts/analyze_m10.py`.
- `data/results.jsonl`, `data/i4_progress.txt`, `data/*.res.json`, and the tails of the censored logs.
- Hashes: `data/{I4_bases,systems,binaries}.sha256`. The 172 MB of bases stay in scratch at `r8/m10/r2/i4/`.
- Plot: `D_PC_m10.{svg,png,pdf}`.

## Amendment 1 (2026-12-01, new host): m=10 N=12 c=7 on Runpod [pcc:unverified]

Everything in this section is **[pcc:unverified]**. It is an amendment that changes only the **host**. PRESET.txt
(sha 9ca56e21…) is unchanged: the kill rule, the bars, the readings and the rung sets are all as frozen. The memory
cap is the one instrument parameter that changes, and that is the point of the new host. Disclosed deviations
follow the table.

**Host.**
- The first pod was an RTX 3090 host with 125 GB and 32 vCPU at $0.50/h (pod `jb0lhk9oujk1xc`, 18:10–19:15Z).
  Every ≥64 GB CPU flavor (cpu3/cpu5 m/g/c) returned SUPPLY_CONSTRAINT in every data center. The container died in
  the 33651-pair degree-7 round after about 50 min. No result came back and its local data was lost. The cause is
  unknown: the retry shows the run needs about 26 GB, so memory is unlikely to be the cause.
- The retry pod was an A100-SXM4 host with an AMD EPYC 7742, 251 GB and 16 vCPU at $2.19/h (pod `aiycobxjhs92i2`,
  19:16–22:40Z). The GPUs were unused.
- Both pods are terminated. Total cost is about $8.0.
- The REST API (rest.runpod.io) returned 502 on every path, so the GraphQL API was used. Files came back over the
  pod's HTTP port through proxy.runpod.net.

**Inputs.**
- Both systems were regenerated on the pod with the unchanged generator (`gen_mixed.py`, `gen_all.py`, `pkmgen.py`,
  same seeds) through `scripts/runpod/gen_n12.py`.
- `sha256sum -c` passed against the recorded hashes: r0 `795202a4…`, r1 `fae0e70e…`.

**I4 build.**
- Upstream msolve at 5e72b9d9 with the 9-line trunc patch, `CFLAGS=-O2 -march=x86-64-v2`, built on Ubuntu 24.04.
- Binary sha256 `99e7496c…`, identical on both pods.
- Selftest (m=8 N=8 r0, variable unset) against apt msolve 0.6.5: SAME, `.out` sha `3477079e…`, which matches the
  local selftest.

| cell | caps | result | wall | peak RSS | max pair degree |
|---|---|---|---|---|---|
| N=12 r0, c=7 | AS 225e9, wall 10800 s, -t 16 | **GB = [1]** (exit 0) | 5892 s | 26.1 GB | 7 |
| N=12 r1, c=7 | AS 225e9, wall 6596 s, -t 16 | **GB = [1]** (exit 0) | 6232 s | 25.8 GB | 7 |

- Both `.out` files are the 1-element basis `[1]`, sha256 `3d52ed35…`.
- Both runs had the same round trace, with 32 degree-7 rounds up to 33651 selected pairs and a 282706 × 384866
  matrix.
- No pair of degree > 7 was ever selected.
- So 1 ∈ V_7, which gives **U(12) = 7** for both draws. Together with L = 7 (c=6, FULL certificate), this gives
  **D_PC(12) = 7 exact, both draws**.
- c = 8 was not needed and not run.
- Local censoring at 13 GB is explained by the roughly 26 GB peak.

**Deviations (disclosed).**
- Threads were `-t 16`, not T=3.
- The AS cap was 225e9, not 13e9. This is the new host's capacity.
- The r1 wall cap was 6596 s, trimmed by the spend budget. r1 finished within it.
- The `i4tool summary` step failed on the pod because numpy was missing. It is not needed for a `[1]` basis: the
  `.out` file and the log are the evidence.
- No S3 or benchrec record was made (unchanged from the parent).
- `[1]` from truncated F4 is itself the certificate, because 1 is in the ideal. It was not re-checked independently
  in Singular.

**Readings after the amendment** (L = U at N = 10, 11, 12; L = 8 at N = 13–15):

| reading | rungs | σ | verdict |
|---|---|---|---|
| A (msolve D, exact rungs) | 10, 11, 12, span 2 < 5 | — | **INCONCLUSIVE** (unchanged) |
| **B primary** (N = 10..15) | all bounds finite | σ_lo = **0.257** | **KILL** (≥ 0.0941; also ≥ closure bar 0.1893) |
| B-sub | becomes the primary set | 0.257 | no longer deciding |

- About reading A: the N=12 value comes from the I4 truncated run, not from an I1 full run. The full run selects
  pairs by lowest degree and so would follow the same rounds. Either way, three rungs spanning 2 do not meet
  ΔN ≥ 5.
- This discharges the conditional stated above: U(12) = 7 gives σ_lo = 4.5/17.5 = 0.257.
- Parent cost model, not deciding: e = 0.720 at w = 1.
- Files: `data/amend_runpod/` (logs, `.out`, res.json, mem.txt, hashes in `SHA256SUMS`) and `scripts/runpod/`
  (pod driver, regeneration wrapper, expected hashes).
