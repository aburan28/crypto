# aps-scale-56bit-panel — entry for bench record `20261218T0137Z-aps-scale-56bit-panel`

Study: `research/prime_field_amadori_leads_20261214` (PR isogeny-labs/crypto#8537), Goal 3 scale extension of the
Amadori (APS) single-relation ECDLP technique.
Decision: memory-feasibility frontier — the 56-bit sealed panel (3 replicates, fixture A3-56) completed, K-B fired and
the **56-bit frontier is declared**; 60-bit (128.9 GB projection vs 42.95 GB experiments.slice cap) and 64-bit
(≈ 516 GB) hybrid/join are blocked pending a space-reduced table implementation. Every number is `[pcc:unverified]`;
no `PCC-*` id is minted; no solver, speed-up, sub-rho, leaderboard or NIST-size claim is made — the run is outside
admitted performance results.

- Figures (copies, byte-identical to the study sources): `RUN_VISUAL.svg` and `RUN_VISUAL.png` (150 dpi render of the
  same source, `make_run_visuals.py`), `RUN_REPORT.pdf` (run report + graph, rendered via the study's
  `render_report.py` glue; precedent `runs/run_20261214/`).
- Raw data: the sealed panel records under the study's `runs/scale-20261217/panel/rep{0,1,2}/` — 9 records committed
  as `<name>.json.xz` (~45.7 MB each, ≈ 5.05× compression), verified by each directory's `RECORDS.sha256` seal
  (5 entries); replay via `cargo run --release --bin aps_receipt_replay <dir>` (loose records replay in place;
  committed `.xz` form replays after `xz -d` hydration, probe precedent). `time -v` logs (`panel-rep{N}-rss-time-v.txt`)
  are committed beside the run dir and are the raw files named by the record.
- Commands recorded under the record: the three per-replicate invocations pinned from the durable-job log
  `g3-scale-20261217` (`timeout 21600 /usr/bin/time -v target/release/examples/aps_pair_root_join_check rh
  --out <dir> --fixture A3-56 --replicate <N>`, each exit 0 under the 6 h wall cap).
- Isolation: `exp compute` cgroup (CPUs 4-31,36-63; `experiments.slice` 42.95 GB cap binds before the 44 G compute
  cap), single-threaded per arm; not `isolated_bench.py` — wall figures are descriptive feasibility diagnostics only.
- Storage deviation (declared): no S3 credentials on this box, so records go through Git as `.xz` (amendment 2 §5)
  and the record's raw files carry `uploaded: false`; checkpoints via git transport.