# Coordinate-input prime-field IC integration: functional result

Source SHA256: `6eb04df3975c4f58d6acf76cc1515a6996946945208b094569692a96072fff84` (`examples/primefield_ic_e2e.rs`). Independent verifier SHA256: `baa7a12ee647b19fec8549be203269f48ff07c463b923b8148a1ee1b5f68352c`. The frozen protocol is `PROTOCOL.md`; raw JSON and JSONL records are under `evidence/`. Run the verifier as `python3 verify.py <fixture.json> <evidence/transcript.jsonl> <evidence/result.json>` from any working directory.

| Fixture / arm | Queries | Admitted rows | Useful rows | LP rank | FB + target rank | Recovered scalar | Independent replay |
|---|---:|---:|---:|---:|---:|---:|---|
| toy p101 / first | 4 | 5 | 4 | 0 | 4 | 37 | pass |
| toy p101 / multi:4 | 4 | 9 | 8 | 1 | 7 | 37 | pass |
| toy p101 / all | 2 | 51 | 20 | 9 | 11 | 37 | pass |
| B677 / all | 11 | 680 | 668 | 162 | 506 | 987654321 | pass |

The B677 run emitted 4,286 x-only witnesses from 5,040,574 root entries scanned; 4,286 signed lifts passed group replay. The deduplicator removed 3,568 repeated rows, and the graph control skipped 38 rows with fewer than two FB entries. The retained 680 rows were all independently replayed, including the SplitMix64 public queries, affine point sums, modular elimination and `dG=Q`. The B677 fixture hash is `be6bcde8e6e9a293593a9929b37f12f83a10d09ae3e1f243b1ea10da9a3994e9`, support hash `1d305443874d5d20bb64daf30d594761ae347d8f45450a3c637a6e0187bfab15`, and transcript hash `fdc8f6f80dab3c1785255a6758a33a1777df05de0dc5e7b7248f3a30d931906a`.

The B677 local development run measured 6,745 ms cold, including 582 ms projection build. It is not a matched performance comparison. The recent native signed-couple graph control [record](../prime31_graph_ecdlp_20261123/evidence/collection-st-20261129/README.md) reports 20 ms four-thread and 46 ms one-thread cold on a shared host [pcc:unverified]; the machine, code path and measurement protocol differ. This integration establishes a replayable coordinate-input algorithm for research-size ordinary prime fields, not a subexponential prime-field ECDLP or a new source beyond the graph collector's explicit signed pairs.

## Why these leads were integrated

- Petit–Kosters–Messeng, *Algebraic approaches for the Elliptic Curve Discrete Logarithm Problem over prime fields* (2016), Algorithm 1 and §§3.1–3.2: Semaev decomposition followed by relation linear algebra, with the complete projection, relation and matrix costs charged. The implementation retains this full pipeline.
- [Kaarelson, *A Fast Algorithm for Elliptic-Curve Discrete Logarithms* v2](https://github.com/kaarelkaarelson/fast-ecdlp/blob/main/v2/paper.pdf), Theorems 1–2 and crossover discussion: the fixed-m bound relies on a p^{o(1)} decomposition engine; the ordinary dense pair table here is not that engine. No asymptotic speed claim follows.
- Joux–Vitse, *Cover and Decomposition Index Calculus on Elliptic Curves made practical* (2011), §§2–3: signed/large-prime relation accounting motivates the rank interface, while its cover construction assumes composite-degree extension fields and is not itself a generic ordinary-prime-field source.
- Repository components: `src/cryptanalysis/semaev_projection.rs` supplies all-compatible-root traversal; `research/semaev_fast_path_rank_20261125/` supplies the public B677 fixture and prior signed-rank pipeline; `research/ordinary_prime_matroid_transfer_20261129/REPORT.md` establishes row compatibility but gives a graph-stage-only upper bound on gain; `research/projective_balanced_f4_20261129/RESULTS.md` leaves t=3 relation collection solver-censored; the pair-lift and prime-order-tower lanes remain cost-gated. The Semaev 2004 primary ePrint endpoint returned HTTP 403 during this session; the exact polynomial behavior was checked against the repository projection implementation and the other primary sources.

Next measurement: a source-pinned, matched EKS Spot cold comparison against the latest native graph control, after the exact code/image and budget are admitted. No local diagnostic time is promoted to a performance claim.
