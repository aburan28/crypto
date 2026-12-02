# Status of the seven ranked new leads, and one eighth (2026-12-02)

**Kind.** desk synthesis of five reconnaissance tasks; no new runs except the SGGM census and
the m4l7 control probe. Full notes: `notes/` in this directory. The ranked list they follow up
is `README.md` here.

## The table

| # | lead | state after reconnaissance | evidence | next action |
|--:|:--|:--|:--|:--|
| 1 | MutantXL closure, m = 4, ℓ ≥ 7 | **blocked before compute; control measured** | No m = 4, ℓ = 7 draw exists: B1 = (4,17,7) and B2 = (4,18,7) were registered and never generated; at m = 4, n = 19, ℓ = 7 the system has 66 unknowns, above the default 64-bit mask. A 200 GB host is ample (B1 31–45 GB plus checkpoint). The completed A1 control (m=4, n=15, ℓ=6, draw 42, D=4, restricted) refuted at **6.43 GB peak RSS / 468.5 s**, against 25.85 GB / 1,467 s dense (4.0× smaller; 468.5 s vs 1,467 s dense); a G1 cross-check reproduced the Linux counters bit-identically. `notes/m4_l7_closure.md` | Generate B1 draws sharded (4,096 draws × 70–150 s), commit the file and sha256, then measure the first two unsatisfiable draws at degree 4 |
| 2 | P_{φ,n}/Q_{φ,n} at n = 5 | **done** | P: 5 / 13 / 182 (P_6 4,125 not attempted); Q: 3 / 6 / 32 / 396; the Q_5 support is identical at two primes; at n = 5 Q has 32 terms vs 182 and weighted degree 20 vs 40. `research/semaev_full_counts_20261130/README.md` | Cost experiment: build the P_5 and Q_5 systems for one instance and compare solver degree/time; P_6 needs a sparse interpolation |
| 3 | SGGM δ-census bin | **done** | `src/bin/sggm_census.rs`: 7 unit tests pass; `--check` exit 0 with 116/116 overlapping ids matching to 1e-12; first census 122 rows (116 leaderboard + 6 session), 5 kills (all session), 72 permissive, 36 vacuous, 9 batch-secondary. PR #6570 | Only widen the session scan deliberately; the paper's EC statement still needs extracting before any ECDLP claim |
| 4 | T18 rank-indexed `f4_gf2` engine | **state corrected; not wired** | `f4_gf2` is present and exported (`src/cryptanalysis/mod.rs:191`), not missing from `mod.rs`; no `RankIndexed` variant exists; the ≥24 switch is split between `degree_ladder` and three kernel defaults; `f4_ab_confirm` cannot A/B engines; the "2× regression" is a 3-draw probe, not a frozen protocol. `notes/t18_engine_state.md` | Add the variant and dispatch (patch sketch in the note); a release A/B is blocked by no release build and 12 GiB free disk |
| 5 | Non-pair (2,2,2) / odd-ℓ (ℓ,ℓ,ℓ) kernels | **gate void; no decision run** | L06 H1 was void (instrument): 9/240 = 3.75 % ambiguous against a 2 % limit; the F2 re-freeze pilot-passed all G0–G10 but has no decision run. The (2,2,2) codomain *type* is measured (0/48 even theta-null; 803/1556 affine codomains are plane-quartic Jacobians; 606/800 curves have one at p = 17..47); the explicit isogeny is missing. `notes/l06_nonpair_scope.md` | p = 17 non-pair codomain curve (GO, days); p = 31 k = 4 then p = 29 k = 13 needs Tian 2021 (arXiv:2007.03172), not the 2023 Weil-restriction paper |
| 6 | T24 fall-space predictor | **partially scoreable; model not exact** | 148 draws are scoreable: constant D = 4 gives 124/148, the cell-constant ceiling is 136/148, the trivial `ℓ ≥ 7` rule gives 132/148. The L05 report with 30/148 and 58/148 is absent from every checkout. "148 + (4,6)" is at most 150 exact draws; the censored draws cannot discriminate. `notes/t24_predictor_state.md` | Freeze the lift convention, covered-set choice and threshold; score natively; bar > 132/148 and 2/2 at A1, else close T24 |
| 7 | T19/T22 equivariant F4 at d > 40 | **re-scoped; NO-GO as worded** | The `d > 40` guard is at `equivariant_f4.rs:482-484`, but `CyclicAction::new` caps at 64 variables (`5n+2l`), so every `d > 40` cell has ≥ 271 variables and lifting the field cap alone unlocks zero cells. `WideGf2x3` exists (`n ≤ 191`); the F_{2^130} mul at 25.7–26.2 ns passes the word-XOR bar 1.6–2.1×, but n = 131 at degree 3 is 928 GiB per block and 89 TB for the control. `notes/equivariant_cap_state.md` | Probe n = 31/37 in the existing 192-bit engine; port 3-word masks and measure n = 31/41 block-only; defer `Fe3` until an 11-word mask engine exists |
| 8 | 3-torsion symmetrization (new) | **construction exists only in a 2014 talk; cryptanalytically worse** | No extended/journal version of FHJRV exists; the ℓ = 3 case is in Vitse's DLP 2014 slides (E: y² = x³ + (x+a)², T = (0,a), an explicit φ, P_{φ,3} = 22 terms). Degree is 3^{n−1}, not 3^{n−2}; no automorphism acts inside a 3-torsion fibre. Native check: 22/22 support at two primes, three curve parameters. `notes/torsion3_scope.md` | A bounded native n = 3 cell closes the literature gap; no ECDLP claim |

## What changed in the ranking

- Leads 2 and 3 are closed (one positive representation result, one tool).
- Lead 1 is no longer memory-blocked: the blocking cost is **draw generation**, and the 64-bit
  mask must be lifted for the natural reuse. A 200 GB host alone does not unblock it.
- Lead 4 is cheaper than recorded (the module exists); lead 6 is cheaper than recorded for the
  148 draws but its model is not frozen; lead 5 remains a construction project, not a
  measurement.
- The eighth lead is a genuine literature gap but a negative for ECDLP cost: degree 3^{n−1}
  is worse than the classical 2^{n−2}, matching Vitse's own "no gain except possibly
  3-torsion in char. 3".

## Sources

The notes cite the repository paths, the thesaurus rows and the papers they use. The shell
transcripts and scratch outputs are in `/Volumes/SSD990/llm/tmp/opencode/` (not committed).
