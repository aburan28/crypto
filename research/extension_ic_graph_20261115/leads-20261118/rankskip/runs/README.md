# rankskip run: result

Every number here is a producer result, [pcc:unverified]. No pcc claim is registered. Nothing here is a validated row, a solve claim or a ranking against rho.

- Frozen protocol: `../PROTOCOL.md`, freeze commit `4bef388754`. There is no amendment.
- `sources.check`: every file in `../SOURCES.sha256` checked OK.
- Arm A: the committed ladder run (`../../ladder/runs/`). The runner rebuilt the ladder raw list, which hashes to the committed digest (`rawA.sha256.sha256`, equal to `../../ladder/runs/RAW.sha256.sha256`). Every arm-A output used checked against it. Every public input checked against the ladder's `public_sha256`.
- Arm B: `rankskip_prepare` with the ladder flags plus `RANKSKIP=1`. Hashes are in `build.out`.
- Hardware: local non-isolated container, one arm-B process at a time. It shared the host with the fqkara run and dev profiling. No paid compute and no network use.

## Gates

| Gate | Result |
|---|---|
| PC0: the first two ladder rows without `RANKSKIP` equal arm A in full apart from wall fields | pass |
| IDENTITY: all 96 rows; `dexact.jsonl` and `quotient.json` byte-identical; summary equal outside phases, rank checks and wall | pass |
| RANK-SOUND: same checkpoint schedule on every row; every refused check failed in A; every other check equal to A | pass |
| Every arm-B row exits 0 | pass (96 of 96) |

There were 101 rank checks in all. Arm A failed 5 of them, all at p = 1511: 4 on t0018 and 1 on t0022. Arm B refused exactly those 5. Every other check ran Lanczos and gave A's result.

## Endpoints, exactly as `analyze.py` printed them

The analysis is a paired stratified bootstrap over the 96 rows, with seed 20261210.

| Endpoint | Point | 95% | vs 1/3 |
|---|---:|---|---|
| **R_linear_algebra@1511 (primary)** | **0.598** | 0.347–1.000003 | |
| R_linear_algebra at 383 / 661 / 1009 | 1.000028 / 1.000011 / 1.000005 | | |
| α linear algebra, arm A (the ladder) | 0.423 | 0.367–0.482 | ABOVE |
| **α linear algebra, arm B** | **0.369** | 0.365–0.374 | ABOVE |
| α linear algebra, arm B, width-normalized | 0.325 | 0.321–0.330 | BELOW |
| α linear algebra @top (1009 → 1511), A → B | 0.588 → 0.376 | B: 0.361–0.391 | ABOVE → ABOVE |
| Δα linear algebra (A − B) | 0.054 | 0.000–0.111 | |
| R_front@1511 | 0.933 | 0.829–1.000 | |
| R_total@1511 | 0.958 | 0.886–1.000 | |
| α front, arm B (@top) | 0.266 (0.306) | 0.257–0.275 (0.281–0.330) | BELOW (BELOW) |
| α total, arm B | 0.122 | 0.100–0.145 | BELOW |

**Verdict (primary, by the preregistered rule): INCONCLUSIVE.** The upper limit is 1.000003, which is not below 1.

The point estimate, 0.598, matches the prediction of about 0.60. The interval reaches 1 because the whole saving sits on 2 of the 24 p1511 targets. Resamples that leave both out have a ratio of 1, plus the scan cost. On those two targets, linear algebra fell to 0.078 and 0.252 of arm A's (3.74e12 → 2.92e11 and 1.07e12 → 2.70e11). The scan adds 3–28 parts per million where nothing is refused.

## Reading for the cube-root target

- **Spread of the exponent.** Refusing the failed checks removes almost all of the spread in the linear-algebra exponent. The interval narrows from 0.367–0.482 to 0.365–0.374, matching the ladder's post hoc single-check fit (0.369).
- **Bitops vs width-normalized.** In bitop/v1 it stays just above 1/3, because the mod-l product width grows over the ladder (bits(l) 49.5 → 61.4). Width-normalized, as in ladder amendment 1, it is 0.325, below 1/3. That width term is polylogarithmic in l.
- **Every phase is now at or below 1/3 on this ladder.** With this change, no phase grows faster than l^(1/3) up to that width term [pcc:unverified]. The secondary exponents carry this reading; the primary verdict is still INCONCLUSIVE.
- **Distance to rho.** At p1511, with rho priced at bits(p), the distance moves from 0.0068 to 0.0065 (registered) and from 0.0109 to 0.0104 (Karatsuba model). Both sides are lower bounds, the descent is the base descent, and §5a forbids ranking.

## Deviations and gaps

1. None from the protocol.
2. Raw outputs are LOCAL in ephemeral scratch. Their SHA-256 list (`out/` and `log/`, not the copied arm-A list) is `RAW.sha256.part00..01`. `cat` them in order and the result hashes to `RAW.sha256.sha256`. AWS is not available to this lane, so there is no S3 custody and no `bench.record/v1`.
3. Arm A was not re-run, by design (protocol §3). Its CPU times come from a different host load, so the CPU comparison is indicative only.
4. The owner's audit comment on #6697 (2026-12-03) noted weaknesses in how the ladder analysis admits rows. This runner admits rows more strictly. It requires exactly the 96 ladder (p, index) keys and checks each public input against its committed hash. It requires exit 0 and a checked rank-check record on both arms. Independent rank or verification receipts are still not produced.
5. This README is written by the orchestrator, not the runner.
