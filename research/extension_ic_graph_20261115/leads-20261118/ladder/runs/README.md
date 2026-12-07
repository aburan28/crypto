# ladder run: result

Every number here is a producer result, [pcc:unverified]. No pcc claim is registered. Nothing here is a validated row, a solve claim or a ranking against rho.

- Frozen protocol: `../PROTOCOL.md`, freeze commit `9d83d407df`.
- Amendment 1: `../amendment-1/`, commit `2f3b31fa13`. It reprices rho at each size's width and adds width-normalized exponents. It was committed while the run was at index 14 of 24, before any analysis ran or any per-size result was read.
- `sources.check`: every file in `../SOURCES.sha256` checked OK.
- Nonce: drand round 6694948, no fallback (`nonce.txt`).
- Hardware: local non-isolated container, one ladder process at a time. Other local runs shared the host, so CPU times are indicative only. No paid compute.
- Instrument: `ladder_prepare` (hashes in `build.out`) with the quadtab configuration. The binary hash differs from the smoke build's because the scratch path is embedded in the binary; the patched source hash is the same.

## Controls

| Control | Result |
|---|---|
| PC: at p = 1009, the ladder binary reproduces the quadtab run's arm B relations, front, descent and linear algebra on t0000 and t0001 | pass (`controls.kv`) |
| Rows | 96 of 96 run. Every target exited 0 and reached rank at every size; there were no failures. |

## Exponents in l, exactly as `analyze.py` and `analyze_a1.py` printed them

Each is the least-squares slope of ln(mean cost) on ln(mean l) over p = 383, 661, 1009, 1511, with a stratified bootstrap 95% interval. "Width-normalized" is amendment 1's sensitivity reading.

| Phase | α (bitop/v1) | 95% | vs 1/3 | vs 1/2 | width-normalized α | 95% |
|---|---:|---|---|---|---:|---|
| relations | 0.258 | 0.248–0.268 | BELOW | BELOW | 0.214 | 0.204–0.224 |
| **linear algebra (α\*)** | **0.423** | 0.367–0.481 | **ABOVE** | BELOW | 0.379 | 0.323–0.437 |
| factor base | 0.233 | 0.231–0.235 | BELOW | BELOW | 0.189 | 0.187–0.191 |
| descent (base, as prepare emits it) | 0.034 | −0.002–0.070 | BELOW | BELOW | −0.010 | −0.045–0.027 |
| front (all but descent) | 0.273 | 0.261–0.287 | BELOW | BELOW | 0.229 | 0.217–0.243 |
| total | 0.126 | 0.104–0.150 | BELOW | BELOW | 0.082 | 0.061–0.106 |

Top-pair local slopes (p1009 → p1511), in bitop/v1:

| Phase | Slope | 95% | vs 1/3 |
|---|---:|---|---|
| relations | 0.298 | 0.270–0.326 | BELOW |
| linear algebra | 0.588 | 0.367–0.816 | ABOVE |
| front | 0.334 | 0.294–0.385 | CONSISTENT |
| total | 0.230 | 0.153–0.308 | BELOW |

**Reading (endpoints as preregistered).** Relations, the factor base and the descent all grow more slowly than l^(1/3) on this ladder. Linear algebra is the only phase above it, with an interval clear of 1/3 and below 1/2. The prediction was relations about 0.29, linear algebra about 0.36 and front about 0.30. Measured relations (0.258) and front (0.273) came in lower; linear algebra (0.423) came in higher.

## Per size (amendment 1: rho priced at b = bits(p))

| p | bits(p) | mean l | mean total | relations share | linear algebra share | descent share | distance to rho, registered | distance to rho, Karatsuba model | mean CPU s |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 383 | 9 | 7.89e14 | 1.42e12 | 18% | 1% | 81% | 0.204 | 0.320 | 12.2 |
| 661 | 10 | 2.09e16 | 1.98e12 | 29% | 2% | 68% | 0.0455 | 0.0720 | 20.0 |
| 1009 | 10 | 2.64e17 | 2.43e12 | 44% | 4% | 52% | 0.0157 | 0.0248 | 33.9 |
| 1511 | 11 | 2.98e18 | 4.24e12 | 51% | 10% | 38% | 0.0068 | 0.0109 | 61.3 |

The frozen `analysis.json` prices rho at 10 bits at every size. Its distances are 0.168 at p383 and 0.0082 at p1511; amendment 1 says why those two are mispriced. Both sides are lower bounds, the descent here is the base descent rather than L1+C1, and §5a forbids ranking. This is the distance remaining.

## Why linear algebra is above 1/3 (post hoc, not preregistered)

Linear algebra is the sum of the rank checks run during collection. A check is randomized Lanczos mod l, with up to three attempts.

- At p = 383, 661 and 1009, every target needed exactly one check.
- At p = 1511, 22 of 24 needed one check, one needed 2 and one needed 5. Each failing check ran three full attempts that stopped early without a full-rank certificate, and cost about 8e11. Collection then continued, and a later check succeeded.
- Those failed checks are 40.2% of linear algebra at p1511, and 0% at the other sizes.
- Fitting only each target's final, successful check gives α = 0.369 (95% 0.365–0.374). bits(l) grows from 49.5 to 61.4 over the ladder, so the mod-l width adds about 0.05 to that slope. In operation counts, linear algebra is therefore about l^0.32 [pcc:unverified, post hoc].

So the excess over 1/3 comes from checks that fail and are retried at the largest size, not from the growth of a single check. A cheap test that predicts a failing check before the three Lanczos attempts is the next lever toward the cube root in this phase.

## What this says about the cube-root target

On p = 383–1511, every phase's single successful pass grows at or below about l^(1/3) in operation counts. The descent is a large constant that does not grow (see also `../../descent-scaling-dev/`). The measured excess is the retried rank checks. At these sizes the total grows as l^0.13 because the constant descent dominates. The distance to the (lower-bound) rho model falls from 0.20 at p383 to 0.0068 at p1511.

## Deviations and gaps

1. Amendment 1 (above) was committed during the run, before any analysis.
2. Raw outputs are LOCAL in ephemeral scratch. Their SHA-256 list is `RAW.sha256.part00..01`; `cat` them in order, and the result hashes to `RAW.sha256.sha256`. AWS is not available to this lane, so there is no S3 custody and no `bench.record/v1`.
3. The descent measured is the prepare driver's base descent, not the L1+C1 descent.
4. CPU times are indicative: the host was shared with the fqkara run and a dev agent.
5. This README is written by the orchestrator, not the runner.
