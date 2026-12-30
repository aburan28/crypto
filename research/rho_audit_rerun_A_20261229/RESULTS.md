# Plan A rerun of audit row 32: results

Protocol frozen in `PROTOCOL.md` / `seeds.json`, hashes in `FROZEN.sha256`
(2026-12-29T05:27:02Z, source commit `155640d2f73bc8a1e2a8c953f82bf75f18580342`); no frozen file was
edited afterwards and there is no `ADDENDUM.md`. [pcc:unverified]
Analysis run exactly as frozen (`analyze.py` -> `summary.json`). [pcc:unverified]

## Verdict

**UNRESOLVED** (AUDIT.md's terms). [pcc:unverified]

The primary counted reading places the IC below the strengthened rho in all six cells, but the
verdict is not SURVIVES, because the rule's control clause fails and the ranking does not hold
across the inversion price: [pcc:unverified]

- all six cells are `cheaper` at the primary inversion price, so REVERSED is excluded;
  [pcc:unverified]
- SURVIVES additionally requires the wall-time control C3, and C3 **fails in all six cells**;
  [pcc:unverified]
- NOT DECIDED BY BATCHING is excluded, because `rhodpb` does beat `rho2xksp`. [pcc:unverified]

## Correctness gate

3,816 main-phase executions, 0 errors, 0 unverified solves (`ok == targets` everywhere); 53 smoke
executions, 0 errors; the `repro` phase passed every check. [pcc:unverified] The counted fields were
bit-identical across all three repeats of every one of the 1,272 key-configurations
(`counted_nondeterminism` empty), so the counted noise floor is exactly zero. [pcc:unverified]

Reproduction of the rematch instrument: the three named rematch rows (W24-0, T = 1024, seed 43)
reproduced their counted fields **exactly** - `rho2xksp:0.1` I 110,621 M 292,071 S 205,400 H 267,159
N 70,829; `rhodpup:0.0:0` I 184,381 M 368,763 S 208,331 H 30,965 N 294,648; `IC-B` I 133,865
M 281,591 S 256,955 H 184,402 N 0. [pcc:unverified] `rhodpup` equalled `rhodpu` on all six counted
fields and `ic5b std 1` / `ic5b flat 32` equalled `ic5`, at 2^24 and 2^28. [pcc:unverified] The
standalone-scratch-crate build route (PROTOCOL.md section 4) is therefore verified, not assumed, on
this binary (sha256 `fc7974c6b8cc9d9fd6cfa2ea41e62622ea20472b8dbb4272985355e2d685cc93`).
[pcc:unverified]

## Predictions, scored

| # | prediction (frozen) | outcome |
|---|---|---|
| C1 | best IC is **dearer** than the best of `rho2xksp`, `rhodpup`, `rhodpb` in every cell, 4 of 4, across the band | **false at the primary price** (best IC is cheaper, 4 of 4, at every h, cI = 10); **true at h = 0 for cI = 3** (1.07-1.19) [pcc:unverified] |
| C2 | `rhodpb` is cheaper than `rho2xksp` at 2^24-2^28 | **true at h = 0**: 0.83-0.92 in all six cells, 4 of 4; at h = 1 it holds only at 2^28 (0.91-0.98) and reverses at 2^24 (0.98-1.09) [pcc:unverified] |
| C3 | the rematch's wall reading IC-B / best rematch-rho reproduces its published 0.872-0.964 | **false in all six cells**: medians 1.147-1.801 against published 0.872-0.964; the cause is the host, not the rematch (see "Wall time") [pcc:unverified] |
| C4 | row 18 re-read across the band | done, below [pcc:unverified] |
| AUDIT projection | if `rhodpb` beats `rho2xksp`, IC / rho rises to about 1.1-1.25 | **true of the rematch's own IC arm** (post-hoc: IC-B / best rho 1.07-1.23 at h = 0.1), **false of the best IC** once the IC side is also allowed to batch its inversions [pcc:unverified] |

## Primary table: best IC / best rho, counted GAE per target

Best IC = cheapest of 8 IC keys; best rho = cheapest of `rho2xksp`, `rhodpup`, `rhodpb` (34 keys).
Median over the 4 instances; `<` = IC cheaper on 4 of 4, `>` = IC dearer on 4 of 4, `~` = split.
[pcc:unverified]

| cell | cI 3, h 0 | h 0.1 | h 1 | **cI 10, h 0** | **h 0.1** | **h 1** | cI 30, h 0 | h 0.1 | h 1 | band verdict (cI 3 / 10 / 30) |
|---|---|---|---|---|---|---|---|---|---|---|
| 2^24, T 1024 | 1.156 > | 1.037 > | 0.742 < | **0.903 <** | **0.817 <** | **0.644 <** | 1.020 > | 0.853 < | 0.632 < | unranked / cheaper / unranked |
| 2^24, T 4096 | 1.106 > | 1.018 > | 0.759 < | **0.937 <** | **0.846 <** | **0.661 <** | 1.025 > | 0.888 < | 0.628 < | unranked / cheaper / unranked |
| 2^24, T 16384 | 1.071 > | 1.010 > | 0.786 < | **0.968 <** | **0.883 <** | **0.700 <** | 1.033 > | 0.918 < | 0.653 < | unranked / cheaper / unranked |
| 2^28, T 1024 | 1.185 > | 1.037 > | 0.727 < | **0.886 <** | **0.808 <** | **0.671 <** | 1.028 > | 0.831 < | 0.661 < | unranked / cheaper / unranked |
| 2^28, T 4096 | 1.165 > | 1.031 > | 0.735 < | **0.894 <** | **0.806 <** | **0.660 <** | 0.998 ~ | 0.834 < | 0.649 < | unranked / cheaper / unranked |
| 2^28, T 16384 | 1.126 > | 1.015 > | 0.738 < | **0.912 <** | **0.820 <** | **0.649 <** | 1.002 > | 0.849 < | 0.637 < | unranked / cheaper / unranked |

95% bootstrap intervals at cI = 10, h = 0 are tight: [0.894, 0.916], [0.932, 0.946], [0.966, 0.970],
[0.883, 0.904], [0.893, 0.899], [0.907, 0.913]. [pcc:unverified] The best rho at h = 0 is `rhodpb` in
24 of 24 instance-cells; at h = 1 it is `rhodpb` in the three 2^28 cells and `rho2xksp` in 11 of the
12 2^24 instance-cells. [pcc:unverified]

**The inversion price decides the sign.** The cheaper-across-the-band reading exists only at
cI = 10; at cI = 3 and at cI = 30 every cell is unranked, because at h = 0 the IC is dearer there
(1.07-1.19 and 1.00-1.03). [pcc:unverified] Under AGENTS.md section 5a this alone would leave the
comparison unranked if the inversion price were treated as part of the band. [pcc:unverified]

## Post-hoc, descriptive only (no frozen rule uses it)

The rematch's own IC arm, IC-B, which does **not** batch its inversions, against the same rho panel
in counted GAE at cI = 10: [pcc:unverified]

| cell | IC-B / best unbatched rho, h 0 | IC-B / best rho incl. `rhodpb`, h 0 | h 0.1 | h 1 |
|---|---|---|---|---|
| 2^24, T 1024 | 1.195 | 1.323 | 1.130 | 0.748 |
| 2^24, T 4096 | 1.136 | 1.260 | 1.103 | 0.757 |
| 2^24, T 16384 | 1.092 | 1.191 | 1.069 | 0.785 |
| 2^28, T 1024 | 1.242 | 1.476 | 1.233 | 0.793 |
| 2^28, T 4096 | 1.216 | 1.435 | 1.200 | 0.778 |
| 2^28, T 16384 | 1.169 | 1.351 | 1.154 | 0.758 |

Read with the primary table, this is the mechanism: batching the rho walk moves IC-B / rho from
1.09-1.24 to 1.19-1.48 at h = 0, exactly the lever the audit expected; what keeps the row alive at
cI = 10 is that the IC side batches its inversions too (`ic5b ... flatf B bi pf`), which the rematch
did not use. [pcc:unverified] The row's survival is thus a property of a **different IC arm** from
the one row 32 was measured with. [pcc:unverified]

## Wall time: secondary and, on this host, unusable

The A/A twin `rho2xkspAA:0.1` is the byte-identical command to `rho2xksp:0.1`. Its wall ratio
deviated from 1 by a median of 0.256 and a maximum of 1.034 over the 24 instance-cells.
[pcc:unverified] A noise floor of that size swamps every effect in this study, so the C3 failure
(medians 1.147-1.801 against the published 0.872-0.964, per-instance 0.862-2.602) is evidence about
this shared 4-vCPU container (L0, another agent working concurrently), not about the rematch.
[pcc:unverified] No wall-time number here supports or refutes row 32. [pcc:unverified]
For completeness and with that caveat: best IC / best rho in wall time has cell medians 0.769-0.886.
[pcc:unverified]

## Row 18 re-read (C4)

Best IC / best rho, counted GAE, cI = 10, median over 4 instances, with the leaderboard's published
values for the same cells beside them: [pcc:unverified]

| cell | this run h 0 | published h 0 | this run h 0.1 | published h 0.1 | this run h 1 | published h 1 |
|---|---|---|---|---|---|---|
| 2^24, T 1024 | 0.903 | 1.146 | 0.817 | 1.054 | 0.644 | 0.748 |
| 2^24, T 4096 | 0.937 | 1.095 | 0.846 | 1.028 | 0.661 | 0.765 |
| 2^24, T 16384 | 0.968 | 1.063 | 0.883 | 1.020 | 0.700 | 0.799 |
| 2^28, T 1024 | 0.886 | 1.139 | 0.808 | 1.029 | 0.671 | 0.731 |
| 2^28, T 4096 | 0.894 | 1.136 | 0.806 | 1.035 | 0.660 | 0.731 |
| 2^28, T 16384 | 0.912 | 1.096 | 0.820 | 1.015 | 0.649 | 0.739 |

The two are not the same comparison: the published row's IC panel is the four `ic5` variants without
batched inversion and its rho panel has no batched walk, while this run's panel has both.
[pcc:unverified] Row 18 stays NOT-A-CLAIM: at cI = 3 and cI = 30 the cells are unranked here too.
[pcc:unverified]

## Distance remaining to rho

At the primary inversion price the IC is 3.2 to 11.4 percent cheaper than the strengthened rho at
h = 0, 11.7 to 19.4 percent cheaper at h = 0.1 and 30.0 to 35.6 percent cheaper at h = 1.
[pcc:unverified] At the band's worst corner for the IC, cI = 3 and h = 0, it is 7.1 to 18.5 percent
**dearer**, and that is the distance remaining. [pcc:unverified] Holding the IC arm fixed at the one
row 32 was measured with, the distance remaining at h = 0 is 19.1 to 47.6 percent. [pcc:unverified]

## Limitations

- One host, L0, unverified wall time; the counted fields are host-independent and carry the verdict.
  [pcc:unverified]
- Repeats are deterministic replays, not independent replication; the independent axis is the four
  instances per cell. [pcc:unverified]
- Source commit `3a53f555ba` named by the 2026-11-27 attempt is not reachable in this checkout, so
  HEAD's `examples/mt_fieldops.rs` was used; the reproduction check ties it to the rematch's counted
  fields exactly. [pcc:unverified]
- research-kb was unavailable (no `search_knowledge` tool in this session), so no knowledge-base
  source ids are recorded. [pcc:unverified]
- A batched **retention** walk still does not exist in this repository; it remains the untested lever
  the audit named. [pcc:unverified]

![Plan A](fig_planA.svg)
