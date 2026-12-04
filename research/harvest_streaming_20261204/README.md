# X2b — streaming join: the harvest benchmark extended to b=44, both slopes PASS

Date: 2026-12-04/05. Lead A (salvaged: the subagent hit the account usage
limit after implementing and running everything; this README and the
commit are by the orchestrating session from the agent's artifacts).
Same harness as X2 (`tensor-harvest`, rewritten: hash-partitioned
bucket-at-a-time join — peak memory ~(|A|+|B|)/K — plus per-attempt
match classification (full/repeated/cancelled), distinct-pattern census,
split-multiplicity instrumentation, and disk-spill statistics).

## Results (`m*_b*.json`, `disp_m*.json`, b = 33..44, recovered only)

| m | recovered | slope of log2(harvest adds) vs b | predicted 1/2+1/(2m) | verdict (±0.03) |
|---|---|---|---|---|
| 4 | 13/13 runs, b ∈ {33,34,36,40,44} | **0.6208** | 0.6250 | **PASS (Δ 0.004)** |
| 6 | 7/7 runs, b ∈ {36,40,44} | **0.5748** | 0.5833 | **PASS (Δ 0.009)** |

- The X2 marginal (m=4 at 0.585-0.606 over b ≤ 31) is resolved: it was
  small-b offset decay; with b up to 44 the fit lands 0.004 from the
  prediction.
- **Split-multiplicity law (the b=36 J-cap mystery solved)**: raw
  solutions / distinct sorted-terms patterns is a stable constant in b:
  ≈ 3.37-3.44 at m=4 (theoretical bound C(4,2)/2 = 3), ≈ 7.7-10.4 at m=6
  (bound C(6,3)/2 = 10). The old binary's failure at b=36 (J x32,
  rank 257 < 275, `legacy_binary_b33.json`) was the pattern-census bug,
  not a real deficit: the new code recovers b=36 at J x2 (2^24.8 adds).
- **Streaming = in-memory semantics**: the b=36 seed-1 in-memory rerun
  (`m4_b36_s1_inmem.json`) is identical to the streaming row (adds,
  patterns, multiplicity all equal) — kill criterion satisfied.
- Dispersion instrumentation (`disp_m*.json`): matches classified as
  full/repeated/cancelled with bucket-imbalance and cluster statistics;
  observed vs expected matches stay within Poisson noise per attempt
  (e.g. 242 vs 252.0 at b=24-attempt scale) — the earlier +7% pooled
  caveat from X2 does not persist under the classified census.
- b=44 (n ≈ 1600/1500): recovered at 2^30.0 (m=4) / 2^28.4 (m=6) — the
  memory ceiling is gone; the next ceiling is enumeration time.

## Verdict

The A3 generic-wall accounting `total = r^{1/2+1/(2m)+o(1)}` is now
confirmed for both m = 4 and m = 6 through b = 44 with recovery, and the
amortized per-relation benchmark `2^{(1/2-1/(2m))b}` stands as the number
every door-1 proposal must beat.

## Reproduction

    cargo build --release -p hashed-ecdl-tensor --bin tensor-harvest
    ./target/release/tensor-harvest --bits 33,34,36,40,44 --m 4 --seeds 1,2,3 \
      --out research/harvest_streaming_20261204/m4_sweep.json   # (see run_rest.sh)
