# relcut frozen run

Frozen protocol `PROTOCOL.md` (freeze commit 2fd9aee1d7), lane `relcut`, cube-root item 3. Every number
here is [pcc:unverified]. The cut: `CROSSMUL=1` removes one F_{p^2} inverse per base root in candidate
peeling (the ordinate test y == ±b.y becomes −a(x) == ±b.y·c(x)). Arm A is the qsplit ten-flag baseline
(CROSSMUL unset); arm B is CROSSMUL=1.

## Result

Primary **R_relations = 0.98614**, ci95 [0.98597, 0.98630], **REDUCES**. With the four dev targets removed,
`R_relations_no_dev` = 0.98614 (unchanged), so the dev targets do not bias it. Arm B never increases
relations on any of the 224 targets.

| stratum | R_relations | ci95 |
|---|---:|---|
| heldout-1009 (128) | 0.9864 | [0.9861, 0.9866] |
| ladder-383 (24) | 0.9906 | [0.9899, 0.9911] |
| ladder-661 (24) | 0.9872 | [0.9867, 0.9877] |
| ladder-1009 (24) | 0.9860 | [0.9854, 0.9866] |
| ladder-1511 (24) | 0.9848 | [0.9843, 0.9852] |

All five strata REDUCE. The reduction grows with the prime (p383 0.9906 to p1511 0.9848), as the red-team
predicted (F1): the inverse's share of the relations bitops rises with bits(p).

## Identity

Arm A reproduces the frozen qsplit relations byte-for-byte on all 128 held-out targets (PC0 = ok), and the
96 ladder targets have no qsplit baseline (PC0 = na). Every target passed the IDENTITY, PHASES and RANK
gates: dexact.jsonl and quotient.json byte-identical between arms, candidate and refusal counts equal, and
every summary phase except `relations` equal. `controls.kv` records custody=pass, gates=pass.

## End to end and distance to rho

Composed with the frozen l1c1 descent (`../e2e-l1c1/compose.per-target.json`, not credited any saving):
**R_e2e = 0.99148** on the 128 held-out targets (descent share 0.3102), about −0.85% end to end. Distance
to rho (distance remaining; both sides lower bounds, not a ranking, §5a): arm B is slightly closer at every
size — heldout-1009 registered A 0.016095 / B 0.016006; ladder-1009 A 0.015141 / B 0.015053; ladder-1511
A 0.006508 / B 0.006460 (Karatsuba moves the same way).

## Provenance and the resume

The run was launched from the frozen `run.sh`. A container reclaim during an idle gap killed the first two
attempts partway; `resume.sh` here is a scratch copy of the frozen `run.sh` with four edits, kept for
audit: it pins `LANE` to the frozen lane, reuses the partial output dir, does not truncate the completed
`results.tsv`, and skips a target whose `run.json` already exists. It changes orchestration only — every
per-target command, flag and gate is the frozen one, the sources-check still validates the frozen lane
against `SOURCES.sha256`, and all 224 targets passed the frozen identity/PC0 gates. `diff run.sh resume.sh`
shows the four lines.

## Files

- `results.tsv.gz` — per-target counted relations/front bitops and CPU for arms A and B, PC0 and per-arm
  dexact/quotient/summary hashes (224 targets; gzipped, over the 64 KiB in-Git data limit).
- `analysis.json` — schema `relcut.analysis/v1`, bootstrap seed 20261204, per-stratum R_relations,
  e2e (outside tables A–C), distance to rho.
- `rows.tsv`, `controls.kv`, `sources.check`, `build.out`, `resume.sh`.
- `RAW.sha256.part0{0,1}` + `RAW.sha256.sha256` — the SHA-256 manifest of the 224 per-target custody
  records (`out/run/*.run.json`). The raw per-target working dirs were streamed and deleted to bound disk;
  no AWS/S3 for off-Git custody (recorded blocker).
- `report/` — REPORT.md, REPORT.pdf and figures.
