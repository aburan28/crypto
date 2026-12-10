# Results: first discriminating measurements of the three-way oracle comparison

Study: `crypto-three-way-oracle-protocol-20261210` (PROTOCOL.md v1 + v1.1
amendment). Runs: 2026-12-10, local host, no cloud/EKS (task constraint).
**Every number below is `[pcc:unverified]`** — produced on a local
non-isolated development host, no independent replay yet, no pcc claim
minted (no coordinate-input evaluator exists for these oracles).

Host manifest: AMD Ryzen Threadripper PRO 9975WX (32 cores, 64 logical),
Linux 7.0.0-48-generic x86_64, 91 GB RAM; loadavg before the dev matrix
6.59/5.01/9.42 (shared host). Counted operations are the metric; wall is
a practicality note only (AGENTS.md §6). Toolchain: rustc 1.100.1
(20ddd0171 2026-11-25), release profile, default features.

## 0. What ran, what is designed-not-run, what is blocked

| item | status | evidence |
|:--|:--|:--|
| Frozen fixture set + seed manifest | ran (builder) | `fixtures.json` sha256 `621b5258…ddd4a`, `seed-manifest.json` sha256 `51bbef2d…9ada` (full hashes in the freeze commit) |
| Arm 3 dev matrix (3 primes × {incumbent, prefetch}) + rho references | ran | `artifacts/dev_*.json` (12 cells + summary, sha256 in `dev_summary.json`) |
| Arm 3 holdout (4 fixtures) + rho references | ran | `artifacts/holdout_*.json` (12 cells + summary) |
| Arm 2 dev cells (6: p ∈ {503,1009,1511} × ledger seeds {1,2}) with `jv_bitops` emit | ran | `arm2_runs/sieve_*.json` + `arm2_runs/emit_*.json` |
| Arm 2 holdout cell (p = 1777, fresh spec seed) | ran | `arm2_runs/sieve_1777_holdout.json` + emit |
| Cross-arm bitop/v1 pricing | ran | `artifacts/cross_arm_pricing.json` sha256 `0d7afcf0…e8b1f` |
| Witness-span admissibility diag (B = 64 + grid {96,…,224}) | ran | `artifacts/diag_witness_span*.json` |
| Arm 1 `Φ_G` smoothness census | **designed-not-run** | interface + probe defined, PROTOCOL.md §3; blocker: valuation + smoothness test unimplemented (see §5) |
| Arm 3 at B = r^(1/5) (pinned-goal regime) | **designed-not-run** | 2-sum engine degenerate at B ≤ 4; needs the 5-sum instrument (PROTOCOL.md §3, §9) |
| Arm 2 2-isogeny square-class filter; Richelot walk | **blocked** | not built as a relation generator; #7619 toy-scale negative (PROTOCOL.md §9) |
| End-to-end one-group comparison | **blocked** | arms attack different groups (PROTOCOL.md §1, §9) |

## 1. Frozen fixtures (all hygiene checks passed at build time)

| p | role | curve (a, b) | r | t | G | mov ord_r(p) |
|--:|:--|:--|--:|--:|:--|--:|
| 503 | development | (500, 56) | 479 | 25 | (1, 121) | 239 |
| 1009 | development | (1006, 8) | 1069 | −59 | (1, 174) | 534 |
| 1511 | development | (1508, 65) | 1523 | −11 | (1, 606) | 1522 |
| 1777 | holdout size | (1774, 29) | 1741 | 37 | (1, 456) | 290 |

Targets (sidecar custody): dev d = 111 (p503), 510 (p1009), 1132 (p1511);
holdout d = 195, 921, 1158, 1620. Arm-3 cells recovered d and verified
`[d]G = Q` in-process on every cell that ran to completion
(`d_matches_sidecar: true` on all four).

## 2. Arm 3 — generic k-SUM / table (incumbent), E(F_p)

### 2.1 Structural blocks at p = 503 and p = 1009 (v1.1 amendment)

Both development primes failed "relation collection did not reach full
rank" after running to `max_trials = 10^7` (wall 1.93 s / 2.59 s). The
witness-span diag (`--phase diag`) explains it structurally:

| p | witness keys | span | max reachable rank | need | admissible |
|--:|--:|--:|--:|--:|:--|
| 503 | 239 | 45/64 | 46 | 65 | **no** |
| 1009 | 526 | 61/64 | 62 | 65 | **no** |
| 1511 | 715 | 64/64 | 65 | 65 | yes |
| 1777 | 809 | 64/64 | 65 | 65 | yes |

The obstruction is the keep-last witness span of the small-x pair table,
not the trial budget: the witness-key count is capped by the number of
liftable abscissae, and no B in the grid {96, 128, 160, 192, 224} raises
the span at p = 503/1009 (measured, `diag_witness_span_B*.json`). The
holdout targets at p = 503/1009 fail at the same block (fresh target,
same structural cause — the block is not target-specific). Failed cells
retained, never rerolled.

### 2.2 Cells that ran (charged ledger, bitop/v1, cold, all phases)

| cell | verified rel | total bitops | total GAE | S = GAE/√r | bitops/verified rel | d recovered |
|:--|--:|--:|--:|--:|--:|:--|
| dev p=1511 incumbent | 962 | 412,224,745 | 48,732 | 1,248.7 | 428,508 | 1132 ✓ |
| dev p=1511 prefetch (secondary) | 962 | 396,593,558 | 46,884 | 1,201.4 | 412,259 | 1132 ✓ |
| holdout p=1511 incumbent | 969 | 414,540,366 | 49,006 | 1,255.7 | 427,802 | 1158 ✓ |
| holdout p=1777 incumbent | 957 | 410,533,191 | 48,532 | 1,163.1 | 428,979 | 1620 ✓ |

Phase split at p = 1511 (incumbent): elimination 320.7 M (78%, declared
~2–4× bound slack), pair build 36.3 M, relations 22.9 M, factor base
4.8 M, verification 27.6 M. Trials 1024, hits 962, independent rows 65,
sign mismatches 0, restarts 2. The prefetch secondary is ~4% below the
incumbent on this metric (its ledger charges the per-hit sign
recomputation; the compact table's build is cheaper) — consistent with
the compact-table study's finding that the hashbrown pipeline remains
the frontier at scale, labelled secondary here.

### 2.3 Matched rho on E(F_p)

| p | rho.negation median iterations (3 seeds) | rho.prime_fast wall (s) | rho.prime_fast log |
|--:|--:|--:|--:|
| 503 dev | 38 | 2.46e−4 | 111 ✓ |
| 1009 dev | 25 | 1.17e−4 | 510 ✓ |
| 1511 dev | 60 | 9.94e−5 | 1132 ✓ |
| 1777 holdout | 55 | 1.17e−4 | 1620 ✓ |

All rho runs recovered the sidecar log. The r-adding table setup (16
entries × ~2·⌈log₂ r⌉+1 add-equivalents) is the declared unpriced
counter, priced at w GAE per entry-step across the band on every arm
(§5a); at these sizes it is ≤ ~1,600 GAE against rho's ~60 counted
iterations — recorded, and it does not change any ordering below.

**Reading:** the incumbent at toy scale is ~750–830× rho.negation on its
own group (S ≈ 1,163–1,256 vs rho S ≈ 1.5). That is the expected shape:
the prime-field IC crossover sits far above these sizes (the frontier
record is the 44-bit ceiling, `research/prime_compact_table_20261209/`),
and a Θ(B²) table build plus echelon elimination cannot pay for a
1,523-point group that rho walks in ~60 steps. The toy cells measure
oracle efficiency and the structural block, not the asymptotic regime.

## 3. Arm 2 — descent / elliptic quotient (weak-class cover), E(F_{p⁶})

All seven cells ran on the current commit with the `jv_bitops` emit
sidecar; every relation verified in the group before use
(`rels_failed_verify: 0`, `duplicates: 0` on every cell); the fresh
replay of cell (1009, seed 1) is bit-identical outside wall (declared
determinism check).

| cell | ℓ | relations (verified) | C_rel (F_p muls) | S/rho (pooled ρ_S = 1.3609) | bitop/v1 total | S (bitop GAE/√ℓ) | bitops/verified rel |
|:--|:--|--:|--:|--:|--:|--:|--:|
| p=503 seed 1 | 2^51.8 | 238 | 5.23e7 | 0.577 | 2.530e13 | 68.5 | 1.063e11 |
| p=503 seed 2 | 2^51.8 | 263 | 4.52e6 | 0.060 | 2.310e12 | 6.3 | 8.78e9 |
| p=1009 seed 1 | 2^57.9 | 484 | 4.38e6 | 0.017 | 6.603e12 | 1.8 | 1.364e10 |
| p=1009 seed 2 | 2^57.9 | 514 | 2.95e6 | 0.025 | 8.686e12 | 2.4 | 1.690e10 |
| p=1511 seed 1 | 2^61.4 | 770 | 2.29e6 | 0.0053 | 8.254e12 | 0.57 | 1.072e10 |
| p=1511 seed 2 | 2^61.4 | 752 | 2.86e6 | 0.0060 | 9.409e12 | 0.64 | 1.251e10 |
| p=1777 holdout | 2^62.8 | 875 | 2.67e6 | 0.0033 | 9.158e12 | 0.39 | 1.047e10 |

The two S units differ by a fixed conversion (bitop/v1 GAE vs the
ledger's F_p-mul GAE with c_add = 331; ≈ 80× at these sizes); both
readings order the cells the same way. **Arm 2 beats its matched rho on
the cover group at every fresh cell size** (S/rho = 0.0033–0.577 with
the pooled ledger reference; the pooled value's quality level: 72 walks
to ℓ = 2^45.8, ledger §6 — no fresh DP rho at these sizes, the table
does not fit). The best fresh cell is the holdout p = 1777
(S/rho = 0.0033). [pcc:unverified]

### 3.1 Ledger-reference reproduction (kill criterion check)

Four of six development cells reproduce the frozen ledger references
exactly: (503,1) 238 = 238, (503,2) 263 = 263, (1009,1) 484 = 484,
(1511,1) 770 = 770. Two differ: (1009,2) 514 vs 528 and (1511,2) 752
vs 757 (−2.7%, −0.7%). The ledger runs predate the current code:
`src/cryptanalysis/jv_sieve.rs` changed on 2026-11-26/27
(a23eeaa72b multi-pattern descent, +165 lines; d66b822308 hillclimb),
and the fresh JSONs carry the new descent fields the ledger JSONs lack
(`descent_hilbert*`, `descent_replayed`, `shared_bs`, `work_native`;
hilbert/shared-BS inactive in these runs). Recorded as code evolution,
not a harness regression; the fresh runs are the cells of record for
this study and the ledger references stand as historical context. The
cost-profile difference (descent phase ~3× cheaper fresh) is the same
code evolution; the fresh runs are internally consistent.

## 4. Cross-arm comparison (the first head-to-head)

**Charged cost per verified relation, bitop/v1, across the §5a band**
(both arms' ledgers are emitted from counters; the only unpriced
counters are arm 2's rng_words ≈ 1.4e5/cell and arm 3's declared
undercharges — priced at w ∈ {0, 0.1, 1} GAE they move totals by < 1%,
so every ordering below holds at all three band weights):

| size | arm 3 (incumbent) | arm 2 (cover/sieve) | ranking | matched-rho anchor |
|:--|--:|--:|:--|:--|
| p=503 dev | blocked (span 45/64) | 1.063e11 / rel (seed 1) | arm 3 blocked | arm 2: S/rho 0.577 |
| p=1009 dev | blocked (span 61/64) | 1.364e10 / rel (seed 1) | arm 3 blocked | arm 2: S/rho 0.017 |
| p=1511 dev | 4.285e5 / rel | 1.072e10 / rel (seed 1) | **arm 3 < arm 2 (25,000×)** | arm 3: S/rho ≈ 812; arm 2: S/rho 0.0053 |
| p=1777 holdout | 4.290e5 / rel | 1.047e10 / rel | **arm 3 < arm 2 (24,400×)** | arm 3: S/rho ≈ 772; arm 2: S/rho 0.0033 |

**The standing caveat, stated before the numbers are read:** the two
arms' relations answer different questions. Arm 2's relation is a
6-point decomposition of a residual in a 2^61-order group (each an F4
Nagao test, C_rel ≈ 2–6e6 F_p muls); arm 3's is a 3-point
(walk + pair) decomposition of a residual in a 2^11-order group, where
the table covers ~100% of the abscissae and nearly every trial hits.
The 25,000× relation-cost ratio is dominated by that problem-difficulty
difference, not by oracle quality. The matched rho anchors point in
opposite directions — arm 2 is 190–290× below rho on its group
(S/rho = 0.0033–0.0053), arm 3 is ~800× above rho on its group — and
that is the honest first-round result: **the head-to-head is well-defined
only per group, and no two arms share a group today** (PROTOCOL.md §1,
§9). The cross-group relation-cost ranking is reported as the protocol's
primary metric with the caveat standing; it does not support any
end-to-end claim.

**§7 falsification target outcome:** "at least one arm pair resolvable
at ≥ 2 of the 3 development sizes" — NOT met: arm 3 is admissible at
only 1 of 3 development sizes (the witness-span block at p = 503/1009).
Per the protocol, this round records **"no resolvable ordering across
the full development matrix at toy scale"**, with the p = 1511 dev and
p = 1777 holdout comparisons above as the first data points; the next
step is the scaling follow-up (larger primes where arm 3's span is full
and arm 2's harness still fits, and the B = r^(1/5) 5-sum regime), not
a rerun.

## 5. Arm 1 — structural smoothness (designed-not-run)

Interface and first runnable probe are defined in PROTOCOL.md §3 (the
`Φ_G` smoothness census on the two norm-verified fixtures: F113 toy,
exhaustive over 101 eligible points; `icv1-fp28-t10131-f8b12347`, 1,024
sampled pairs with the manifest census seed). Exact blocker: the
valuation map and the smoothness test are not implemented in this
repository; the verified base machinery (Miller-unit evaluation, both
fixtures, the norm identity on 10,201 + 1,024 pairs) is standalone Rust
at `/home/adamburan/runs/elliptic_unit_native_norm_20261209/` and must
be ported into a census tool (standalone rustc pattern). Extending the
census to the development primes additionally requires re-verifying the
norm identity on a degree-ℓ kernel over those primes first. No arm-1
number exists yet; the census's discriminating statistic (structured
smooth fraction ≥ 2× the random-integer baseline at both fixtures) is
declared in PROTOCOL.md §7 before the run.

## 6. Replay and controls

- Arm 3: engine counters replay identically across reruns (the
  ledger-fix rerun reproduced every count; only wall fields moved).
- Arm 2: fresh replay of cell (1009, seed 1) bit-identical outside
  wall (`/tmp` recheck; the committed artifacts are the run of record).
- Determinism sources: no wall-clock/PID/host/entropy randomness
  anywhere (seed-manifest.json); SplitMix64 + SHA-256 only; paired
  engine streams declared.
- No isolation tier claimed (shared host); counted operations do not
  depend on contention; wall figures are labeled practicality-only.
- Inadmissible moves avoided per PROTOCOL.md §7: no seed/B/unit changes
  per arm, no verification skipped, no rerolled cells, no stage ratio
  quoted as end-to-end, no cross-group comparison without the caveat.

## 7. What this round establishes and what it does not

Established (all `[pcc:unverified]`): the shared fixture set and
protocol are frozen and replayable; arm 2's cover route reproduces its
ledger shape at every fresh size and beats pooled rho on its group;
arm 3's incumbent is structurally blocked at p = 503/1009 by a measured
witness-span obstruction and is rho-dominated (expected) at p = 1511 on
its group; the first cross-arm relation-cost numbers exist with the
group caveat declared. Not established: any ordering that survives the
group mismatch; any claim about the pinned-goal regime B = r^(1/5); any
arm-1 signal; any end-to-end DLP cost comparison.
