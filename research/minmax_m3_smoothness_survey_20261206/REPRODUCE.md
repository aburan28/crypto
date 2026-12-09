# Cynthia-invariant smoothness probe — REPRODUCE note

**Captured:** 2026-12-07.
**Status:** [pcc:unverified].
**Lane:** PRs #7031, #7037, #7044, #7046, #7047, #7076, #7300.

This is the **REPRODUCE.md** sister to `PROPOSAL.md` and `REPORT.md`
in the same lane. It documents the rebuild commands, the expected
output shapes and reference hashes, and the host-class equivalence
check for the cynthia-invariant smoothness probe.

## 1. Directory layout and lane PRs

```
research/minmax_m3_smoothness_survey_20261206/
  PROPOSAL.md              §4 PROPOSAL (PR #7031)
  FOLLOWUP.md              next-step index (PR #7037)
  seed_manifest.toml       frozen seeds (this commit, per item 2)
  REPRODUCE.md             this file (per item 3)
  REPORT.md                §6 REPORT (PR #7300)
src/bin/
  cy_smooth.rs             §2 evaluator skeleton (PR #7044)
  cynthia_smooth_count.rs  catalog-wide bridge binary (PR #7076)
runs/
  lmfdb_cynthia_audit_<date>.json  §4 catalog audit output (post-merge)
```

The comparative note vs PR #6960 lives in
`research/novel_smoothness_k3_vs_section_20261206/` (PR #7046). The
backlog card lives in `backlog/XP-20261206-cy-smooth-evaluator/`
(PR #7047).

## 2. Catalog audit (PR #7076)

The catalog-wide bridge binary `cynthia_smooth_count` reads the
LMFDB-provenanced toy catalog and emits a per-row drift verdict.

### Rebuild

```sh
# Pull origin/main (the binary is in src/bin/).
git fetch origin main
git checkout main
# Build the binary (CI gates; locally blocked on aws-smithy 1.94.1
# vs 1.93.1 unless rustup is mapped to 1.100+, see PR #7044 ERROR).
cargo build --release --bin cynthia_smooth_count
# Run on the LMFDB toy catalog, deterministic by seed_manifest.toml.
cat research/cuberoot_fp_m6_20261206/runs/lmfdb_verified_toy_curves.json \
  | cargo run --release --bin cynthia_smooth_count \
  > runs/lmfdb_cynthia_audit_<date>.json
sha256sum runs/lmfdb_cynthia_audit_<date>.json
```

### Expected output shape

The output is one `kind = "row"` line per catalog row + one
`kind = "summary"` line. Schema is `cynthia-smooth-count/v1`. Each
row line carries:

```json
{
  "schema": "cynthia-smooth-count/v1",
  "kind": "row",
  "p": 13, "a": 0, "b": 2, "r": 19,
  "lmfdb_label": "1.13.f",
  "b0": 32,
  "tau_p": <number>,
  "cynthia_smooth_x_count": <number>,
  "triples_searched": <number>,
  "avg_triples_per_smooth_x": <number>,
  "median": <over all tau_p>,
  "drift_pct_vs_median": <number>,
  "verdict": "invariant" | "drift",
  "predicted_null": <bool>
}
```

The summary line carries `rows_audited, b0, c, median,
max_drift_pct, band_pct_floor, verdict, predicted_null,
provenance_index_path, snapshot_ended_utc, source_postgresql,
query_filter`. The provenance trio mirrors `LMFDB_NOTES.md` of
the catalog rider (snapshot ended
`2026-10-19T16:45:49.243703+00:00`).

### Reference hash check

The run output SHA-256 must equal the hash captured at merge time
under `runs/lmfdb_cynthia_audit_<date>.json.sha256`. If the hash
differs, run `git diff --stat` on the catalog JSON and the seed
manifest, then on the binary source. If all three are unchanged,
the run output mismatch indicates a host-class effect (CI vs
local) — record under §6 as an *unresolved host-class effect*.

## 3. §2 evaluator (PR #7044 PR; FOLLOWUP.md item 1)

The `cy_smooth.rs` skeleton is the §2 evaluator surface with a
stub predicate that returns `None` (matches calibration prediction).
A future session replaces the stub with the real Frobenius-eigen
check under item 1 of FOLLOWUP.md and rerun the §4 PROPOSAL's
headline scales (`y² = x³ − 3x + 40` over `p = 2^61 − 1`,
plus the held-out pair `(p_19, p_23)`).

### Pre-§2 evaluator run command

```sh
cargo build --release --bin cy_smooth
# §2 run on the toy p_17 = 2^17 - 1 family:
# <fixture-input>.json | cargo run --release --bin cy_smooth \
#   > runs/cy_smooth_p17_<date>.json
```

Until the §2 evaluator launches as a binary, the manifest above
documents the seeds so a future session can pick up without
re-deriving the feed.

## 4. §4 PROPOSAL's headline scales

Per `PROPOSAL.md` §4, the headline scales are:

- `y² = x³ − 3x + 40` over `p = 2^61 − 1` (the PROPOSAL's
  calibration).
- Toy family `y² = x³ + x + 7 mod 127, r = 109` (moved into the
  LMFDB catalog rider's calibration at PR #7076's scope).
- Held-out pair `(p_19, p_23)` per FOLLOWUP.md's
  `isogeny-labs/experiment-seeds/v1` policy.

The §6 REPORT lands honest-null expected: a falsification at
calibration (PR #6960 closed the section criterion at p >= 4093
to chance-or-lower; the cynthia-variant sits in a comparable
regime and is not algebraically entangled with it). A
falsification records the lane as closed without extension to
larger `B_0` or larger prime.

## 5. Host-class equivalence check

`tools/isolated_bench.py` (§10 isolation tier) records per-run
context switches, PSI, and load averages. For a §6 / §8
verifiable run, the harness's `binary_sha256` and the cargo
`rustc --version` are pinned *next to* any wall-time figure.
Cross-host equivalence: a successful run on `c7i.4xlarge`
(EKS) and on a quota-pinned Mac dev host is sufficient evidence
that the verdict is host-class invariant. A discrepancy
> ±5% in median `tau_p` counts is the unresolvable case per
§10's noise floor.

## 6. References

- `PROPOSAL.md` (PR #7031).
- `FOLLOWUP.md` (PR #7037).
- `seed_manifest.toml` (this commit, item 2).
- `REPORT.md` (PR #7300).
- `src/bin/cy_smooth.rs` (PR #7044).
- `src/bin/cynthia_smooth_count.rs` (PR #7076).
- `Cargo.toml` `[[bin]]` entries at lines cy_smooth.rs and
  cynthia_smooth_count.rs.
- `LMFDB_NOTES.md` (PR #7061 / #7063, opencode m=6 catalog rider).
- AGENTS.md §4 Scoped Research Without a PCC Claim;
  §8 reproducible benchmark protocol (the §2 evaluator alignment);
  §15 honest frame; "If a tool is missing, build it" (PR #7044,
  PR #7076); "Implementation language: no Python" (PR #7076);
  "Always commit finished work and open or update a PR".
- `isogeny-labs/experiment-seeds/v1` policy (the manifest shape).
- `tools/experiment-seeds.md` (policy reference and manifest
  schema).
