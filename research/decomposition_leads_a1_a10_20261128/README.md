# A1–A10 decomposition-lead sweep

Status at 2026-12-02: two parallel continuation passes plus the `E2LOCMS45` and
2026-12-01 overlooked-leads reconciliation are complete `[pcc:unverified]`. A3
and A4 now incorporate the 64 GB `e2locms45-runpod-20261128` RunPod degrees
(`d_F(4,5) = 8`), native `hky3` sparse-closure lower-bound certificates
(`d_F(4,5) >= 8` in `0.104 GiB` and `d_F(5,3) >= 8` in `0.060 GiB`), and the
10-variable `fulldiv` interpolated `S_tilde_6` closure of `m=5, t=4` at
`D_sat = 16` in `697 MB` RSS `[pcc:unverified]`. A2, A4, A5 and A10 retain
their checked infrastructure, while A7's exact full-matrix run remains
wall-censored `[pcc:unverified]`. All new conclusions are `[pcc:unverified]`.

## Current ledger

| ID | Standing after reconciliation | Evidence and remaining obligation |
|:--|:--|:--|
| A1 | **closed within the specified Coppersmith class** | Inherits A8: the equal-bound fixed-target S5 coordinate reach is about 0.01412, versus 0.25 required by `X_1...X_4 ~= p`. This does not rule out a non-Coppersmith small-root algorithm. |
| A2 | **open; bounded certificate implemented** | `a2_certificate/` independently validates the corrected auxiliary-fibre graph on a p=127 fixture, including curves, order, kernel/coset, complete fibre, rational maps, poles/saturation, target lifts/signs/columns, relation and exact `.ms` bytes. Production `pkm-system-export/v1` still omits fields needed to certify sealed P2; an export-v2 producer change and the A2 degree ladder remain open. |
| A3 | **reconciled: `d_F(4,5) = 8` (`m=4` plateau broken); `m=5` raw panel accepted** | Cryptanalysis PR #2168 retains an accepted Kummer/isogeny `m=5,t=3..5` raw panel (36 rows, 18/18 planted checks, 72 files) `[pcc:unverified]`. Finished `m=3` degrees remain `6,6,7`, while on 64 GB RunPod (`e2locms45-runpod-20261128`) `P1` Kummer and `P2` isogeny finished at `D_unsat(4,4) = 7` (`167,176` cols / `18.15 GiB`; `210,728` cols / `41.85 GiB`) and symmetric `S1` finished at `D_unsat(4,5) = 8` (`99,392` cols / `21.98 GiB`), establishing `d_F(4,5) = 8` on the sealed unsatisfiable targets `[pcc:unverified]`. Locally, native Rust `hky3` bitmap sparse closure (`-t 2`) independently certified `1 notin V_{F,7}` on Kummer `(4,5,N=20)` (`35,812/356,960` rank, `0.104 GiB` RSS, `255.9 s`, `d_F(4,5) >= 8`) and on Kummer `(5,3,N=15)` (`27,838/106,970` rank, `0.060 GiB` RSS, `d_F(5,3) >= 8`), and 8-var `sym_pair` `radix4_wp_full` (`385.6–451.7 MiB`) / 16-var `radix2_wp_block4` (`281.7–418.1 MiB`) reproduced pure `m=4, t=4` (`sat` and `miss`) in `< 452 MiB` RAM `[pcc:unverified]`. |
| A4 | **reconciled through `(4,4)` and `m=5, t=4` (`D_sat = 16` in `697 MB`); `a4_adapter/` review-ready** | `a4_adapter/` includes a prospective machine-checked external-builder amendment, positive binding control, nine mutation rejections and a blocked OCI plan `[pcc:unverified]`. Witness-checked satisfiable `fulldiv` gives `D_sat(3,3..4) = 5`, `D_sat(3,5..6) = 6`, and `D_sat(4,3..4) = 8`, while `blockdiv4` gives `D_sat(5,3) = 16` (`60,592 x 61,711`) `[pcc:unverified]`. Interpolating specialized `S_tilde_6(e_1,..,e_5; x_{R,0})` (`20,349` symmetric monomials in `4.9–6.0 s`) enabled 10-variable quotient-free `fulldiv` to close `m=5, t=4` at `D_sat(5,4) = 16` (`D_sat(5,3) = D_sat(5,4) = 16`) in `45.426–58.4 s` and `697 MB` RSS, including all `8/8` curve witnesses on frozen `(69, 216)` `[pcc:unverified]`. Separately, oriented RR norm `core.cpp` drops `(5,3)` to `D_sat(5,3) = 7` (`2,816 x 2,992`) and `(7,3)` to `D_sat(7,3) = 6` (`1,837 x 1,930`), and 4-var RR `(1,2,2,2)` / `QF_Elim_Public_hB` solves $p=65537$ `m=5, t=4` GB in `0.173 s` / `8.31 MB` while obeying exact $D_{\text{F4}}(5, B) = 2B - 6 = \Theta(2^t)$ across $B = 6..14$, while local `msolve -t 2` replays keep `fulldiv (4,5,N=32)` (`2.46 GiB` RSS, `D_sat >= 8`) and `blockdiv4 (5,4,N=16)` (`2.96 GiB` RSS, `D_sat >= 16`) low-RAM `[pcc:unverified]`. |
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
A7's closure input is now verified `[pcc:unverified]`, but exact d=4 needs a newly authorized
longer/faster full-rank protocol; the one-hour run remains `INCOMPLETE` and is
not retried here. Until then, every unstarted or resource-killed solver cell
remains open/incomplete rather than failed.
