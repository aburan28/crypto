# A1–A10 decomposition-lead sweep

Status at 2026-11-28: desk pass complete; high-memory pass blocked by runner
identity. All new conclusions are `[pcc:unverified]`.

## Current ledger

| ID | Standing after reconciliation | Evidence and remaining obligation |
|:--|:--|:--|
| A1 | **closed within the specified Coppersmith class** | Inherits A8: the equal-bound fixed-target S5 coordinate reach is about 0.01412, versus 0.25 required by `X_1...X_4 ~= p`. This does not rule out a non-Coppersmith small-root algorithm. |
| A2 | **partial / open** | Typed transfer obligations are in `A2_TRANSFER_ASSESSMENT.json`. A complete toy 2-isogeny control preserved logs but no operation advantage. The scaling decision remains A4's degree ladder. |
| A3 | **open; high-memory blocked** | Finished m=3 degrees are 6,6,7. Existing m=4 t=4 Kummer/isogeny cells reached only D>=7 before about 13 GiB kills. No finished m=4/m=5 slope exists. |
| A4 | **open; high-memory blocked** | Finished fulldiv m=4 degrees are 8 at N=8,16; N=32 is D>=8 and unfinished. Finished blockdiv4 m=5 is 16 at N=8; N=16 is D>=16 and unfinished. N=64/N=32 remain unrun. |
| A5 | **partial / open** | `A5_ORACLE_ATTEMPT.md` specifies the oracle and shows why split-sum, chain-DP, and product-tree candidates miss the window. No construction exists, so no experiment ran. |
| A6 | **closed by its frozen decider** | The required m=3 t=3..5 solves finished with degrees 6,6,7. The bounded-at-6 premise failed; the 2026-11-21 rule says not to build the Graeffe oracle. |
| A7 | **open; high-memory blocked** | c=4 discriminating cell has joint design degree 3. At c=5, d<=3 fails; exact joint d=4 and ball d=5 were OOM/incomplete. A certified c=5 degree is still missing. |
| A8 | **closed for one-polynomial `(p,S5)^t` Coppersmith lattices** | Fixed-target S5 has the full `[0,8]^4` Newton box. Volume 4096 gives total equal reach 0.056475 versus product exponent 1, or per-coordinate reach 0.014119 versus 0.25: a 17.71x shortfall. Joint multi-ideal lattices remain outside this particular proof. |
| A9 | **closed as an exponent route** | For the S3 chain, BKK is `2^(m-1)L^(m-1)` and Bezout is `4^(m-1)L^(m-1)` for m=3..6. The ratio is independent of p; BKK equals the fibre count and cannot reduce the actual decomposition count. |
| A10 | **blocked by the owner's prerequisite** | A3/A4 have not supplied a finished degree law, so no new solver run was launched. Existing evidence does not rescue the exponent: the prime-field 20-bit cvc5 formulations timed out while exact lookup finished in 146 probes; the proposed LQ-CDCL removes the modular carry only by becoming a Coppersmith lattice; and the binary CryptoMiniSat arm is 629x slower per target than inherited F4 (all unverified and differently scoped). |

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
- owner-private research-control records `H-D4-S5-COEFFSPAN-20261118` and
  `EXP-ISO-2ISOG`.

The research-kb MCP and local executable were unavailable in this runtime.
That is a search gap, not an absence-of-prior-art claim.

## Execution blocker and exact resume condition

`aws sts get-caller-identity` could not run because `aws` is not installed, no
AWS/Isolab variables are present, and no Isolab MCP tool is exposed. The
checkpoint token is also absent, and this runtime has no Rust/Cargo toolchain.
GitHub is authenticated, but the reviewed experiment workflow publishes only
from `main`; a feature-branch dispatch would not execute these custom commands.
The source hashes, commands, resource envelope, and implementation audit are in
`HIGHMEM_JOBS.md`.

A3/A4/A7 can resume when either:

1. this runtime receives the authorized EKS/CodeBuild identity and command-job
   image route; or
2. the frozen source/spec commit lands on `main` and the reviewed workflow can
   publish the exact workload.

In addition, A4 needs a validated lead-sweep plug-in/spec (or a reviewed
protocol amendment admitting the frozen external builder) before submission.
Until then, every high-memory cell remains open rather than failed.
