# Amendment 2 result: second-host wall replication on Runpod

All numbers are [pcc:unverified] producer results.

- **Governing text:** `../AMENDMENT_2.md`, committed and merged in #6311 before any data.
- **Host:** Runpod pod `1ofe5eeqe97paz`, `cpu5c-4-8`.
  - It is a slice of a shared AMD Ryzen Threadripper 7960X, with load average 3.2 at start and allowed CPUs 5-6,17,40. Runs were pinned to CPU 5.
  - It is **not isolated**, so every wall verdict is labelled INDICATIVE.
  - The pod was terminated after the results were fetched. The run took 1,035 CPU-s.
- **Result bundle:** SHA-256 `268bda13…cdf3a5a6`. It is LOCAL in the scratchpad; the committed files here are copied from it unchanged.

## Gates

| Gate | Result |
|---|---|
| Frozen binaries match run 1's `build.log` | pass (`bin.check`) |
| Shipped inputs match run 1's `RAW.sha256` | pass (3392 files, 0 mismatches) |
| WALL-DET: every wall det.json and untimed collect column equals run 1's | pass |
| Wall A/A (base vs base-aa, 128 targets) | 0.9997, 99% interval 0.991–1.009. Contains 1 and lies within [0.95, 1.05]: pass. |
| Counted block recomputed by the frozen analysis | identical to `../../runs/analysis.json` |

## Wall verdicts (INDICATIVE; thread CPU time of the arm window; all 128 targets)

| Ratio | This run (95%) | Run 1, 64 targets, shared local host (95%) |
|---|---|---|
| R_L1 | 0.389 (0.341–0.443) | 0.376 (0.319–0.446) |
| R_C1 | 0.781 (0.776–0.786) | 0.798 (0.783–0.812) |
| R_L1C1 | 0.307 (0.270–0.351) | 0.309 (0.260–0.369) |
| I | 1.012 (1.001–1.024) | 1.030 (1.000–1.060) |
| S_C1\|L1 | 0.791 (0.785–0.798) | 0.821 (0.804–0.837) |
| S_L1\|C1 | 0.393 (0.346–0.448) | 0.387 (0.326–0.462) |

Verdicts:

- L1: **MATERIAL-REDUCTION**
- C1: **MATERIAL-REDUCTION** (run 1: REDUCES)
- Interaction: **SUB-MULTIPLICATIVE; MULTIPLICATIVE-WITHIN-10%**
- Composition: **COMPOSES**

## Reading

The wall ratios replicate on a second host with a different microarchitecture (Zen 4 at up to 5.36 GHz), different co-tenant load, and twice the targets.

- L1 and C1 together take about 0.31 of base CPU time on both hosts.
- C1's wall gain is slightly larger here: 0.78 against 0.80. With 128 timed targets, its upper bound is below 0.8, so C1 moves from REDUCES to MATERIAL-REDUCTION.
- The wall A/A noise floor is tighter than run 1's: ±0.9% against ±2%.

This is still not an isolated-host measurement. Runpod CPU pods are quota slices of shared machines. An isolated confirmation needs a dedicated node.

## Files

- `analysis.json`, `controls.kv`, `targets.tsv`;
- `cpu.tsv`, `host.txt`, `bin.check`;
- `inputs.check.summary` (the full 142 KB check is LOCAL);
- `done.txt`, `COMMIT.sha256`.
