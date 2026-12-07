# Cold implicit-label integration gate for projective PDP

Frozen 2026-12-03 before modifying the oracle or measuring a new target. This is a source-level dependency and cost gate for the existing q-only balanced `m=4` Kummer projective route, not a solver benchmark or an asymptotic runtime claim. [pcc:unverified]

## Basis and question

The existing implicit Kummer decoder (`research/pdp_implicit_kummer_20261129/RESULTS.md`) gives expected-polylogarithmic root setup and per-leaf column names under its randomized assumptions. The frozen p12289 tower-height result (`research/pdp_t4_highcap_20261129/RESULTS.md`, PR #6718) has three exact `t=3` controls and six `t=4` process timeouts; no `t=4` rank panel ran. Petit–Kosters–Messeng, PKC 2016 §§3.2–3.3 (https://people.maths.ox.ac.uk/petit/files/16PKC_primeECDLP.pdf), does not establish a growing-family Groebner bound. The repository KB wrapper is unavailable in this runtime; no novelty claim is made. [pcc:unverified]

Audit the source call path for `prime-kummer:t=T,g=1` with `pkm-semaev:m=4,mode=projective,tree=balanced,pair_lift=1,engine=f4,descent=1,grid_crossover=0,guess=0,lifts=0,trace=0`, starting from a cold process and ending with a signed relation row. Distinguish proof-critical operations from toy-reference checks and optional trace/grid branches. [pcc:unverified]

## Frozen decision rule

Record, with source locations and exact data structures: (1) every carrier or on-curve base enumeration with work or memory proportional to `n=2^t`; (2) every interface requiring explicit point indices or a pre-counted active-column width; (3) the extraction membership, ordering, square-root, sign and row-label work; (4) what a fully charged cold runner must exclude or replace. Give an explicit lower bound for the current path and a specific interface change for each surviving dependency. [pcc:unverified]

Proceed to implementation and a public-toy parity/cost run only if a scoped change can remove **all** `Ω(n)` cold per-attempt work on this route while retaining exact signed rows and a way to certify required rank. If any dependency remains or the `t=4` F4 censoring prevents a relation-rank test, publish the failed gate and preserve the goal as open; do not count label parity as a relation result. This is an implementation-admission rule, not a claim that no alternative algorithm exists. [pcc:unverified]
