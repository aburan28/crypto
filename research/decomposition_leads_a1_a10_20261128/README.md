# A1–A10 decomposition-lead sweep

Status at 2026-11-29: two parallel continuation passes are complete. A3 now
has an accepted raw `m=5` input panel; A2, A4, A5 and A10 gained checked
infrastructure; A7's exact full-matrix run was wall-censored. Required solver
cells remain open. All new conclusions are `[pcc:unverified]`.

## Current ledger

| ID | Standing after reconciliation | Evidence and remaining obligation |
|:--|:--|:--|
| A1 | **closed within the specified Coppersmith class** | Inherits A8: the equal-bound fixed-target S5 coordinate reach is about 0.01412, versus 0.25 required by `X_1...X_4 ~= p`. This does not rule out a non-Coppersmith small-root algorithm. |
| A2 | **open; bounded certificate implemented** | `a2_certificate/` independently validates the corrected auxiliary-fibre graph on a p=127 fixture, including curves, order, kernel/coset, complete fibre, rational maps, poles/saturation, target lifts/signs/columns, relation and exact `.ms` bytes. Production `pkm-system-export/v1` still omits fields needed to certify sealed P2; an export-v2 producer change and the A2 degree ladder remain open. |
| A3 | **open; inputs accepted, solves blocked** | Cryptanalysis PR #2168 retains an accepted Kummer/isogeny `m=5,t=3..5` raw panel: 36 rows, 18/18 planted checks, 72 files and matching hashes, with no solver invocation. This supplies inputs, not degrees. Finished m=3 degrees remain 6,6,7; sealed m=4 P1/P2 and the new m=5 panel still need admitted high-memory msolve runs. |
| A4 | **open; amendment review-ready, cells blocked** | `a4_adapter/` now includes a prospective machine-checked external-builder amendment, positive binding control, nine mutation rejections and a deliberately blocked OCI plan with no invented digests. It is ready for review, not approved. The 16-GiB runtime and missing msolve/Singular still prevent every solver cell. |
| A5 | **open; repeated affine leaves repaired, no oracle** | `a5_hermite/` constructs the confluent degree-six Hermite determinant for affine short-Weierstrass curves in characteristic p>5. Independent review exhaustively passed all 924 affine multisets over an additional F7 curve. The 4,051 finite role templates preserve s'=2, but a pattern-aware VFDOPI index with q<1/4 is still missing; T=O and characteristics 2,3,5 remain outside scope. |
| A6 | **closed by its frozen decider** | The required m=3 t=3..5 solves finished with degrees 6,6,7. The bounded-at-6 premise failed; the 2026-11-21 rule says not to build the Graeffe oracle. |
| A7 | **open; exact d=4 wall-censored** | The c=5 closure certificate replay finished `verified=true` in 866.541 s at 3.0054 GiB. The admitted exact joint d=4 run built all 18,569 rows over 20,686 modes, reached exact elimination rank 1,500, then timed out at 3,600.337 s and 5.9114 GiB. It is `INCOMPLETE`: no final rank, separator or degree, and d=5 was not run. |
| A8 | **closed for one-polynomial `(p,S5)^t` Coppersmith lattices** | Fixed-target S5 has the full `[0,8]^4` Newton box. Volume 4096 gives total equal reach 0.056475 versus product exponent 1, or per-coordinate reach 0.014119 versus 0.25: a 17.71x shortfall. Joint multi-ideal lattices remain outside this particular proof. |
| A9 | **closed as an exponent route** | For the S3 chain, BKK is `2^(m-1)L^(m-1)` and Bezout is `4^(m-1)L^(m-1)` for m=3..6. The ratio is independent of p; BKK equals the fibre count and cannot reduce the actual decomposition count. |
| A10 | **blocked; verifier infrastructure ready** | `a10_verifier/` adds canonical finite-field IR/result schemas, exact source-byte binding, model/quadratization/rank-one MinRank checks, group-law replay, proof-bound UNSAT admission and mutation controls. No benchmark ran because A3/A4 still lack a classified degree law. |

## Reproduced desk values

The deterministic checker prints:

| m | S3-chain BKK | total-degree Bezout | ratio |
|--:|:--|:--|--:|
| 3 | `4 L^2` | `16 L^2` | 4 |
| 4 | `8 L^3` | `64 L^3` | 8 |
| 5 | `16 L^4` | `256 L^4` | 16 |
| 6 | `32 L^5` | `1024 L^5` | 32 |

For A8, this session also regenerated S5 directly with python-flint 0.8.0:
6561 terms, coordinate degrees `[8,8,8,8]`, total degree 32, and
`ConvexHull.volume = 4095.9999999999973`. The earlier identity controls replayed
as S4 `20/20`, S5 `20/20`, and random-target negative S5 `20/20`. These are
self-checks, not independent PCC verification.

## Sources checked

- Semaev, *Summation polynomials and the discrete logarithm problem on elliptic
  curves* (IACR ePrint 2004/031).
- Petit, Kosters, Messeng, *Algebraic Approaches for the Elliptic Curve Discrete
  Logarithm Problem over Prime Fields* (PKC 2016).
- Jochemsz and May, *A strategy for finding roots of multivariate polynomials
  with new applications in attacking RSA variants*.
- `research/smallroot_optimal_reach_20261026/README.md` and
  `research/smallroot_followups_20261026/README.md`.
- `research/math_st_open_problems_20261119/a2_semaev_small_roots/REPORT.md`.
- `research/prime_field_ic_closure_20261112/bkk_a9_msolve_20261118/README.md`.
- `research/sat_smt_prime_ic_design_20261030/DESIGN.md` and workspace
  `docs/ic-thesaurus/engines-measurement.md` (A10 context only; no new run).
- workspace `docs/notes/pdp-measurement-20261122/VERDICT.md`.
- workspace `docs/notes/pursue-exotic-leads-20261126/{lead1-bgip.md,lead3-degree.md,lead7-thm20-statements.md}`.
- workspace `docs/notes/subexp-algo-20261121/{E_STAR_ITRNM_RESULTS.md,E_STAR_COPSM_RESULTS.md}` and their sealed JSON desk artifacts.
- this continuation's `A2_WORKSTREAM.md`, `A3_WORKSTREAM.md`,
  `A4_WORKSTREAM.md`, `A5_WORKSTREAM.md`, `A5_REVIEW.md`,
  `A5_HERMITE_REVIEW.md`, `A7_WORKSTREAM.md`, and `A10_WORKSTREAM.md`.
- cryptanalysis PR #2150 (merged solver-free exporter) and PR #2158 (retained
  invalid complete-panel custody attempts), followed by PR #2168 (accepted
  attempt-3 input panel).
- owner-private research-control records `H-D4-S5-COEFFSPAN-20261118` and
  `EXP-ISO-2ISOG`.

The research-kb MCP and local executable were unavailable in this runtime.
That is a search gap, not an absence-of-prior-art claim.

## Execution blocker and exact resume condition

No AWS/Isolab variables, authorized job image route, checkpoint token, or
Isolab MCP tool are exposed. The runtime has a 16-GiB memory cgroup and no
swap, msolve, or Singular. User-space Rust was installed and sufficed for the
A3 exporter and A7 probe builds, but it does not supply high-memory admission.
GitHub is authenticated; the source hashes, commands, resource envelope and
implementation audits are in `HIGHMEM_JOBS.md` and the per-lead workstreams.

A3/A4 can resume when either:

1. an authorized >=64-GiB runner receives the digest-pinned command image,
   identity, deadline, cost ceiling and checkpoint admission; or
2. a reviewed workflow on `main` can publish the exact frozen workload.

In addition, A4 needs review of its prospective amendment and real OCI/dependency
digests. A2 needs export-v2 certificate fields before sealed P2 is certified.
A7's closure input is now verified, but exact d=4 needs a newly authorized
longer/faster full-rank protocol; the one-hour run remains `INCOMPLETE` and is
not retried here. Until then, every unstarted or resource-killed solver cell
remains open/incomplete rather than failed.
