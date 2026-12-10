# Three-way oracle comparison — frozen protocol and first measurements

Study ID: `crypto-three-way-oracle-protocol-20261210`
Branch: `research/three-way-oracle-protocol-20261210`, PR #7638.
Date: 2026-12-10 (UTC). Local toy only — no cloud/EKS this round.

## What this directory is

The first charged head-to-head comparison protocol for the lab's three
structural routes to the missing prime-field decomposition oracle
(pinned goal: a decomposition engine answering a residual faster than
generic k-SUM by r^(1/5), every cost charged):

1. **Arm 1 — structural smoothness** (two-puncture UFD Miller-unit
   valuation `Φ_G`, generalized-Jacobian sections, Deuring lattices,
   Conjugation-NFS): designed-not-run this round; interface and first
   runnable probe defined in `PROTOCOL.md` §3.
2. **Arm 2 — descent / elliptic quotient** (weak-class cover relation
   generator; 2-isogeny square-class filter; Richelot walk): the cover
   generator runs today on the cover group; the other two instantiations
   are absent or recorded-negative.
3. **Arm 3 — generic k-SUM / table (incumbent)** (`ec_ic_graph` pair
   graphs): runs today on `E(F_p)`.

## Files

| file | status |
|:--|:--|
| `PROTOCOL.md` | frozen v1 (fixtures, arm interfaces, rho references, cost ledger, §5a band, A/A, falsification targets, kill criteria) |
| `seed-manifest.json` | frozen before any outcome; hash pinned in the freeze commit |
| `fixtures.json` | frozen fixture set (hash pinned in the freeze commit) |
| `artifacts/` | per-cell JSON receipts with SHA-256 (written by the runs) |
| `RESULTS.md` | what ran (receipts + hashes), what is designed-not-run, what is blocked |
| `COMPARISON_DESIGN.svg` / `REPORT.pdf` | the comparison design diagram + the report PDF |

Tooling (Rust only, no new Python entry points):
`src/bin/three_way_oracle_fixtures.rs` (fixture + manifest builder,
re-emits byte-identical files), `examples/three_way_oracle_arms.rs`
(arm-3 cells + matched rho references + bitop/v1 ledger).

## Standing of every number

Every number this study lands is `[pcc:unverified]`: produced on a local
non-isolated development host, no independent replay yet, no pcc claim
minted (no coordinate-input evaluator exists for these oracles, AGENTS.md
§2/§4). Numbers cited from other studies keep their own standing and are
labelled with their source path. The frozen references this study pairs
with (cover ledger sieve runs, compact-table study) are cited with their
paths and their own `[pcc:unverified]` standing.

## What is frozen vs designed-not-run vs blocked

`PROTOCOL.md` §9 carries the exact table: every item, its status, and
its precise blocker (missing instantiation, unbuilt oracle, harness
limit, or this round's scope constraint). In one line: arm 3 and the
arm-2 cover generator ran on the frozen set; arm 1 is defined and not
run; the pinned-goal regime `B = r^(1/5)` and any end-to-end one-group
comparison are blocked, with the reasons recorded.
