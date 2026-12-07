# qsplit run: result

Every number here is a producer result, [pcc:unverified]. No pcc claim is registered. Nothing here is a validated row or a ranking against rho.

- Frozen protocol: `../PROTOCOL.md`, freeze commit `{{FREEZE_COMMIT}}`. There is no amendment.
- `sources.check`: every file in `../SOURCES.sha256` checked OK.
- Run 1's input list, as the runner assembled it, hashes to the same value as the fqkara, quadtab and divlead runs' (`raw1.sha256.sha256`).
- Arm A: `fqkara_prepare`, hash-checked against `../../fqkara/runs/build.out`. Arm B: `qsplit_prepare` (`{{QSPLIT_BIN_SHA_SHORT}}`). Hashes are in `build.out`.
- Hardware: local non-isolated container, one qsplit process at a time. {{HOST_SHARING_NOTE}} No paid compute.

## Gates

| Gate | Result |
|---|---|
| IDENTITY: all 128 targets; every output byte-identical; summary equal outside phases, rank checks and wall | {{identity}} |
| RANK: all 128 targets; rank checks equal in full outside the `wall_ns` keys | {{rank}} |
| PC1: A equals run 1's summary, and the fqkara run's arm B relations/front/descent | {{pc1}} |
| PC0: the patched binary without `QSPLIT` and `DEGSKIP` equals A on targets 0–1, costs included | {{pc0}} |

## Endpoints, exactly as `analyze.py` printed them

128 targets, ratio of sums, paired cluster bootstrap, seed 20261211.

| Ratio (B / A) | Point | 95% |
|---|---:|---|
| **R_relations (primary)** | **{{R_relations}}** | {{R_relations.ci}} |
| R_front | {{R_front}} | {{R_front.ci}} |
| R_descent_prepare | {{R_descent_prepare}} | {{R_descent_prepare.ci}} |
| R_prepare_total | {{R_prepare_total}} | {{R_prepare_total.ci}} |
| R_linear_algebra | {{R_linear_algebra}} | {{R_linear_algebra.ci}} |
| E2E_with_l1c1_descent | {{E2E_with_l1c1_descent}} | {{E2E_with_l1c1_descent.ci}} |
| R_relations_vs_frozen_pipeline | {{R_relations_vs_frozen_pipeline}} | {{R_relations_vs_frozen_pipeline.ci}} |
| E2E_vs_original_baseline | {{E2E_vs_original_baseline}} | {{E2E_vs_original_baseline.ci}} |
| CPU_prepare_indicative | {{CPU_prepare_indicative}} | {{CPU_prepare_indicative.ci}} |

**Verdict (primary): {{verdict}}.** {{VERDICT_SENTENCE}} The preregistered prediction was R_relations about 0.940, R_front about 0.945 and R_descent_prepare about 1.000. The measured values are {{R_relations.3}}, {{R_front.3}} and {{R_descent_prepare.3}}. The verdict comes from the rule.

Mean counted bitops per target:
- relations: {{relA}} → {{relB}};
- front: {{frontA}} → {{frontB}}.

{{CPU_NOTE}}

## What it changes end to end (post hoc composition, not preregistered)

Each target's front is composed with run 1's counted L1+C1 descent (`../../e2e-l1c1/compose.per-target.json`, matched by index). The descent is not credited with any saving.

| | fqkara (arm A) | + qsplit (arm B) |
|---|---:|---:|
| End to end (mean bitops, lower bound) | {{e2eA}} | **{{e2eB}}** |
| Distance to rho at w = 0, registered | {{distRegA}} | **{{distRegB}}** |
| Distance to rho at w = 0, Karatsuba model | {{distKarA}} | **{{distKarB}}** |

Cost shares of the arm B end-to-end mean: relations {{shareRel}}, L1+C1 descent {{shareDesc}}, linear algebra {{shareLA}}. Both sides of the distance are lower bounds, and §5a forbids ranking while the null-count gaps stay open. This is the distance remaining.

## Deviations and gaps

1. {{DEVIATIONS}}
2. Raw outputs are LOCAL in ephemeral scratch. Their SHA-256 list (`out/` and `log/`, not the copied run-1 list) is `RAW.sha256.part{{PARTS}}`. `cat` them in order and the result hashes to `RAW.sha256.sha256`. AWS is not available to this lane, so there is no S3 custody and no `bench.record/v1`.
3. The CPU ratio is indicative only, because the host was shared.
4. This README is written by the orchestrator, not the runner.
