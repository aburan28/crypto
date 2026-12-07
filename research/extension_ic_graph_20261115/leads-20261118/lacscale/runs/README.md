# lacscale run: result

Every number here is a producer result, [pcc:unverified]. No pcc claim is registered. Nothing here is a validated row or a ranking against rho.

- Frozen protocol: `../PROTOCOL.md`, freeze commit 07369c6028, with no amendment. `sources.check`: every file in `../SOURCES.sha256` checked OK.
- Arm A is the committed rankskip run. Its raw list hashes to rankskip's committed digest (`rawA.sha256.sha256`), and every arm-A output used was checked against it.
- Arm B is `lacscale_prepare`: the rankskip build plus `build/patch_lacscale.py`, run with `LACSCALE=1` on top of the rankskip flags. Hashes are in `build.out`.
- Local non-isolated container, one process at a time under the shared heavy-process lock, no paid compute. The run took 21:45–22:35 UTC on 2026-12-03.
- Visual report: [report/REPORT.pdf](report/REPORT.pdf) (source `report/REPORT.md`; figures from `report/make_figures.py`).

## Gates

| Gate | Result |
|---|---|
| PC0: the patched binary without `LACSCALE` equals arm A in full (except wall fields) on the first two ladder rows | pass |
| IDENTITY, STEPS, PHASES and exit 0 on all 96 rows | pass |

STEPS means every rank-check result equals arm A's, except `counts` and wall fields: kernel, certificate, refusal, and every Lanczos step (d, α, β, projection).

## Endpoints (`analyze.py`, seed 20261212, 20,000 stratified paired resamples)

| Ratio (B / A) | Point | 95% |
|---|---:|---|
| **R_linear_algebra (primary, 96 rows)** | **0.9005** | 0.9004–0.9006 |
| R_linear_algebra @ p383 / 661 / 1009 / 1511 | 0.9127 / 0.9051 / 0.9015 / 0.8988 | |
| R_rank_products | 0.8910 | 0.8909–0.8911 |
| R_front | 0.9907 | 0.9903–0.9910 |
| R_total | 0.9957 | 0.9954–0.9961 |

**Verdict (primary): REDUCES.** The upper bound, 0.9006, is below 1 but not below 0.8. The preregistered prediction was about 0.90 at every size, with a products ratio of about 0.89; the measured values are 0.900 and 0.891. The verdict comes from the rule.

- **Exponent of linear algebra in l:** arm A 0.3692 (0.3646–0.3737), arm B 0.3673 (0.3627–0.3718). Δα is 0.0019 (0.0018–0.0020). Width-normalized, arm B is 0.3234 (0.3189–0.3279).
- The ratio falls with size [pcc:unverified]: the per-attempt O(n) setup (C·b, C², C⁻¹b) is amortized over n iterations. This is a constant-factor change, as predicted, not a new exponent.
- **Distance to the (lower-bound) rho model at p1511:** 0.00650 registered and 0.01038 Karatsuba (rankskip: 0.0065 / 0.0104). §5a forbids ranking; this is the distance remaining.
- **CPU ratio B/A** (indicative, shared host): 0.856, 0.874, 0.911 and 0.929 at p383–1511.

## Deviations and gaps

1. research-kb was unreachable (no MCP tool, fallback exits 127), so §1 of the protocol records the planned queries and a local search instead.
2. The rebuilt rankskip binary's hash differs from the committed run's, because the build embeds its scratch path. PC0's output equality anchors arm B to arm A.
3. Raw outputs are LOCAL in ephemeral scratch. They are listed by SHA-256 in `RAW.sha256.part00..01`, which concatenate to the file hashed in `RAW.sha256.sha256`. AWS is not available to this lane, so there is no S3 custody, no `bench.record/v1`, no S3 resume checkpoint (lane note `../RESUME.md`), no validator report, and no `benchmarks/` or leaderboard row (validation gate).
4. This ladder track measures the ladder configuration, which has no fqkara or qsplit. LACSCALE is independent of both: it touches only the sparse kernel.
