---
title: "relcut: dropping one F_{p^2} inverse per base root in candidate peeling (CROSSMUL, primary R_relations)"
date: 2026-12-04
---

All numbers are producer measurements, [pcc:unverified]. No pcc claim is
registered, and nothing here is a validated row or a ranking against rho. The
frozen protocol is `../../PROTOCOL.md` (freeze commit 2fd9aee1d7); the
development record is `../../dev/README.md` and the red-team review
`../../dev/REDTEAM.md`.

## Question

In candidate peeling the ordinate test `y == ±b.y` is evaluated with an
F_{p^2} inverse per base root. The cut `CROSSMUL=1` rewrites it as the
cross-multiplied form `-a(x) == ±b.y·c(x)`, which drops that inverse and keeps
one multiply the baseline already pays. Can the counted cost of the relations
phase be cut by this rewrite without changing any output? Scope: 224 targets
over five strata — heldout-1009 (128) and the four ladder primes p = 383, 661,
1009, 1511 (24 each), fresh public targets with a drand nonce. [pcc:unverified]

## Method

- **Two arms, one binary per stratum.** Arm A is the qsplit ten-flag baseline
  (CROSSMUL unset). Arm B adds `CROSSMUL=1`. There is no arm C in this lane;
  the primary endpoint is R_relations = Sum relations(B) / Sum relations(A),
  arm A against arm B. [pcc:unverified]
- **Why the rewrite changes nothing [pcc:unverified].** Both arms evaluate one
  `f.mul`, which cancels in the comparison; arm B omits the `f.inv` entirely.
  A `den != 0` guard precedes both branches, so the cross-multiplied test is
  algebraically exact. The red-team review records this as holds-with-conditions
  (`../../dev/REDTEAM.md`).
- **Endpoints.** Paired by target; stratified paired bootstrap over the five
  strata, 20,000 resamples, seed 20261204. Decision rule: REDUCES if the 95%
  upper limit U < 1.0, INCREASES if the lower limit L > 1.0, else INCONCLUSIVE.
  Source: `../analysis.json`, schema `relcut.analysis/v1`, `"pcc": "unverified"`.

## Findings (measured, [pcc:unverified])

The custody and gate controls passed: `../controls.kv` records custody=pass and
gates=pass, and the sources-check validates the frozen lane against
`SOURCES.sha256` (`../sources.check`). [pcc:unverified]

![relcut CROSSMUL relations ratio by stratum: per-target dots and the stratum point with 95% CI, against the arm A = 1.000 baseline; the ratio falls as the prime grows. Source: analysis.json, results.tsv.gz. [pcc:unverified]](fig1_per_stratum.svg)

- **Primary R_relations = 0.98614 (95% 0.98597-0.98630): REDUCES**
  [pcc:unverified]. With the four dev targets dropped, R_relations_no_dev =
  0.98614 (unchanged), so the dev targets do not bias the endpoint.
- Arm B never raises the relations count: 0 of the 224 targets record more
  relations bitops under the cut. [pcc:unverified]
- R_front = 0.98771 (95% 0.98744-0.98808) and R_total = 0.99451
  (95% 0.99421-0.99479): the per-stratum ratio dilutes as the relations saving
  is spread over the front and total phases. [pcc:unverified]

![Pooled arm B / arm A ratio on the relations, front and total phases with 95% CI, and the e2e composition on heldout-1009 (front plus the uncredited descent). The relations saving dilutes through to the composed total. Source: analysis.json. [pcc:unverified]](fig2_pooled_e2e.svg)

Per stratum the cut REDUCES everywhere, and the reduction grows with the prime
(p383 to p1511), as the red-team predicted (F1): the inverse's share of the
relations bitops rises with bits(p). [pcc:unverified]

| stratum (n) | R_relations point | 95% CI | verdict |
|---|---|---|---|
| ladder-383 (24) | 0.9906 | 0.9899-0.9911 | REDUCES |
| ladder-661 (24) | 0.9872 | 0.9867-0.9877 | REDUCES |
| ladder-1009 (24) | 0.9860 | 0.9854-0.9866 | REDUCES |
| ladder-1511 (24) | 0.9848 | 0.9843-0.9852 | REDUCES |
| heldout-1009 (128) | 0.9864 | 0.9861-0.9866 | REDUCES |

![Per-prime relations bitops removed by the cut (1 - R, in percent) against the ladder prime, with 95% CI and the heldout-1009 reference line. The removed share rises from p383 to p1511. Source: analysis.json. [pcc:unverified]](fig3_reduction_vs_p.svg)

## Identity

Arm A reproduces the frozen qsplit relations byte-for-byte on all 128 held-out
targets (PC0 = ok); the 96 ladder targets have no qsplit baseline (PC0 = na).
Every target passed the IDENTITY, PHASES and RANK gates: `dexact.jsonl` and
`quotient.json` are byte-identical between arms, candidate and refusal counts
are equal, and every summary phase except `relations` is equal. [pcc:unverified]

## End to end (outside tables A-C)

Composed with the frozen l1c1 descent (`../e2e-l1c1/compose.per-target.json`,
not credited any saving), R_e2e_compose_heldout = 0.99148 on the 128 held-out
targets at a descent share of 0.3102, about -0.85% end to end. The descent phase
is unchanged between arms; only the front side carries the relations saving.
[pcc:unverified]

## Distance to rho (distance remaining, sec.5a)

Both sides are lower bounds, so each row is the distance remaining, not a
ranking (sec.5a). Arm B sits slightly closer to the rho model at every size,
under both the registered and the Karatsuba pricing. [pcc:unverified]

| stratum | A registered | B registered | A Karatsuba | B Karatsuba |
|---|---|---|---|---|
| ladder-383 | 0.201155 | 0.200835 | 0.315064 | 0.314563 |
| ladder-661 | 0.044463 | 0.044305 | 0.070373 | 0.070123 |
| ladder-1009 | 0.015141 | 0.015053 | 0.023964 | 0.023825 |
| ladder-1511 | 0.006508 | 0.006460 | 0.010391 | 0.010313 |
| heldout-1009 | 0.016095 | 0.016006 | 0.025474 | 0.025333 |

## Mechanism

The relations saving is one dropped F_{p^2} inverse per base root in candidate
peeling. Both arms share a single multiply that cancels in the comparison, so
the cut is exact given the `den != 0` guard that precedes both branches. The
removed share tracks bits(p) because the inverse cost grows with the prime while
the surrounding candidate bookkeeping does not. [pcc:unverified]

## Provenance and the resume

The run was launched from the frozen `run.sh`. A container reclaim during an
idle gap killed the first two attempts partway; `../resume.sh` is a scratch copy
of the frozen `run.sh` with four edits, kept for audit: it pins `LANE` to the
frozen lane, reuses the partial output dir, does not truncate the completed
`results.tsv`, and skips a target whose `run.json` already exists. It changes
orchestration only — every per-target command, flag and gate is the frozen one,
the sources-check still validates the frozen lane against `SOURCES.sha256`, and
all 224 targets passed the frozen identity and PC0 gates. [pcc:unverified]

## Negative findings and limits

- The e2e effect is a constant factor, about -0.85% at the compose share; it
  does not change the exponent class. [pcc:unverified]
- There is no S3 custody, no bench record and no validator report (AWS not
  available; recorded blocker). Because of the validation gate, no `benchmarks/`
  or leaderboard row is added. [pcc:unverified]
- research-kb could not be queried from this container, so there is no receipt
  (no `source_id`); the frozen lane was validated against `SOURCES.sha256`
  instead. [pcc:unverified]

## Sources

- `../analysis.json` (all estimates), `../results.tsv.gz` (per-target
  relations_A/B, front_A/B, PC0 and per-arm dexact/quotient/summary hashes;
  gzipped, over the 64 KiB in-Git data limit), `../README.md`, `../controls.kv`,
  `../sources.check`, `../resume.sh`, `../../PROTOCOL.md`, `../../dev/README.md`,
  `../../dev/REDTEAM.md`.
- `make_figures.py` regenerates every SVG and PNG from `../analysis.json` and
  `../results.tsv.gz`.
