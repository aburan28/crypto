# A1–A10 decomposition-lead sweep

Status at 2026-11-29: all open leads received a parallel continuation. The
desk/implementation work is complete for this pass; required high-memory cells
remain blocked by runner capacity and identity. All new conclusions are
`[pcc:unverified]`.

## Current ledger

| ID | Standing after reconciliation | Evidence and remaining obligation |
|:--|:--|:--|
| A1 | **closed within the specified Coppersmith class** | Inherits A8: the equal-bound fixed-target S5 coordinate reach is about 0.01412, versus 0.25 required by `X_1...X_4 ~= p`. This does not rule out a non-Coppersmith small-root algorithm. |
| A2 | **open; typed model corrected** | `A2_WORKSTREAM.md` shows that PKM's isogeny acts on an unrelated auxiliary curve to define field abscissae; it does not transport the target subgroup. A2 may inherit A4's schedule and kill semantics, not A4's measured degrees. Next: attach a complete map/factor-base certificate, finish sealed P2, then run its own ladder. |
| A3 | **open; high-memory blocked** | `A3_WORKSTREAM.md` separates the raw msolve ladder from the quotient-ring experiment. Solver-free export support merged in cryptanalysis PR #2150, but both complete m=5 custody attempts in PR #2158 are `INVALID` protocol attempts; no accepted panel or new degree resulted. Finished m=3 degrees remain 6,6,7, and sealed m=4 P1/P2 remain the first high-memory cells. |
| A4 | **open; adapter ready, cells blocked** | `A4_WORKSTREAM.md` and `a4_adapter/` freeze the full source chain, parse control, six cells, 58-GiB/10-hour envelope and decision rule. Local validation passed; admission refused the 16-GiB runtime and missing msolve/Singular before any cell. A reviewed external-builder amendment is still required. |
| A5 | **open; no oracle** | `A5_WORKSTREAM.md` reduces the distinct-leaf problem to varying-form decomposable orthogonal-pair indexing. Independent review in `A5_REVIEW.md` found that repeated leaves still need a real Hermite-jet construction and that only m=5 can be sub-rho here, requiring positive query exponent q<1/4. No experiment is admissible. |
| A6 | **closed by its frozen decider** | The required m=3 t=3..5 solves finished with degrees 6,6,7. The bounded-at-6 premise failed; the 2026-11-21 rule says not to build the Graeffe oracle. |
| A7 | **open; certificate replay incomplete** | `A7_WORKSTREAM.md` corrects a silent subset fallback: exact joint d=4 needs `CHARDESIGN_EXACT_LIMIT=20686`. The source-frozen probe built locally, but the mandatory live c=5 certificate replay hit its 1,200-second wall cap at 3.0048 GiB RSS. It is `INCOMPLETE`, so d=4 was not admitted. |
| A8 | **closed for one-polynomial `(p,S5)^t` Coppersmith lattices** | Fixed-target S5 has the full `[0,8]^4` Newton box. Volume 4096 gives total equal reach 0.056475 versus product exponent 1, or per-coordinate reach 0.014119 versus 0.25: a 17.71x shortfall. Joint multi-ideal lattices remain outside this particular proof. |
| A9 | **closed as an exponent route** | For the S3 chain, BKK is `2^(m-1)L^(m-1)` and Bezout is `4^(m-1)L^(m-1)` for m=3..6. The ratio is independent of p; BKK equals the fibre count and cannot reduce the actual decomposition count. |
| A10 | **blocked by the owner's prerequisite** | `A10_WORKSTREAM.md` now fixes exact CDCL(T)/Fp, MutantXL and rank-one MinRank formulations, an outcome-dependent release tree, and a source-identical post-law comparison. No benchmark ran because A3/A4 still lack a classified degree law. |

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
  `A7_WORKSTREAM.md`, and `A10_WORKSTREAM.md`.
- cryptanalysis PR #2150 (merged solver-free exporter) and PR #2158 (retained
  invalid complete-panel custody attempts).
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

A3/A4/A7 can resume when either:

1. an authorized >=64-GiB runner receives the digest-pinned command image,
   identity, deadline, cost ceiling and checkpoint admission; or
2. a reviewed workflow on `main` can publish the exact frozen workload.

In addition, A4 needs a reviewed amendment admitting its validated external
builder, A3 m=5 needs a new reviewed custody protocol, and A7 must first finish
the closure-certificate replay. Until then, every unstarted or resource-killed
high-memory cell remains open/incomplete rather than failed.
