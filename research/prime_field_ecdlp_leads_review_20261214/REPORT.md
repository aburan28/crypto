# Prime-field ECDLP: assessment of the open leads, and what has not been attempted

**Date:** 2026-12-14. **Scope:** curves over prime fields of the kind used by
P-256 and secp256k1. Three read-only reviews fed this document: the prime-field
record of the `crypto` repository; the lead record of the sibling repositories
and the laboratory's newest lanes; and the 2025-2026 literature. On top of
those, this session generated candidate techniques and checked each against
the record. Public challenge curves and publications only. Nothing here was
independently verified, and no measurement is reported. [pcc:unverified]

## 1. Bottom line

1. No prime-field index calculus in the record is faster than Pollard rho. [pcc:unverified]
   The best arm costs about 428 times rho at 31 bits, and the laboratory's
   model puts the gap at about `5 r^(1/6)`, with no crossing at any size
   (`research/fp_ic_p25_20261129/LEDGER.md`, section 5).
2. Every technique class I could devise from first principles falls into one
   of three blocked routes (section 3). I found no new technique that escapes
   them, and I am not presenting one.
3. What the record does not contain is mostly not new ideas. It is runs of
   ideas that are already written down: at least ten items are registered,
   specified or frozen, and have never been executed (section 5).
4. Two things about the evidence itself matter as much as any lead: no claim
   in the repository carries a signed verdict (0 of 4,612 claim files, per
   the session log of 2026-12-14), and the largest whole solve on a prime-field
   curve is 48 bits.

## 2. Where the prime-field work stands

| Area | Status | Evidence |
|:--|:--|:--|
| Generic decomposition (root finding, pair tables, meet-in-the-middle) | negative: fitted exponent 0.69 to 0.77 against rho's 0.52 | `research/fp_ic_p25_20261129/LEDGER.md` |
| Solvers on interval bases (`S_4`, `S_5`) | negative: degree rises 6, 7, 7, at least 8 | `research/notes/index-calculus/PRIME_FIELD_IC_CLOSURE_20261112.md` |
| Tower factor bases (Kummer, Dickson, isogeny) | below rho at every toy size; the last run was censored twice | same note, section 4 |
| Lattice small roots | closed: reach 1/6, 1/24, 1/80 against 1/2, 1/4, 1/5 needed | `research/prime_leads_chase_20261113/L2-lattice/REPORT.md` |
| Factor-base families | interval done; multiplicative cosets and Farey closed; hashed base not implemented | `RESEARCH_PRIME_FIELD_BREAKTHROUGH_PROGRAM.md` section 4.6 |
| Cover and isogeny transfers | closed | closure note A10, A11 |
| Lifting and xedni | closed for fixed rank | closure note section 5 |
| Weil-descent routes | closed | closure note A1 to A3 |
| SAT and SMT solvers | never measured on prime fields | `research/notes/ecdlp-general/RESEARCH_PRIME_FIELD_LEADS_20261031.md` section 5 |
| Endomorphisms (`j = 0`, `j = 1728`) | constant factor only | `research/prime_field_ic_lab_20261205/GL_OBSTRUCTION.md` |
| Amortised precomputation | refuted twice | `research/fp_ic_p25_20261129/goal_engine/RESULTS.md` |

The pinned goals are all open: the decomposition engine (two rounds and four
follow-ups, all negative), the `p^(2/5)` index calculus, and the tranche 3 desk
leads, for which I found no execution record.

The newest lanes do not change this. The exotic-smoothness rounds solve
targets up to 44 bits and state themselves that no bound below the square root
is claimed. The cube-root campaign's barrier argument is machine-checked
conditional on one open lemma. The split-graph study ends with the verdict
that two-sum extraction has no special advantage over a generic one.

## 3. Why a new technique is hard to find

A method has to obtain its relations from one of three places.

- **Points with known logarithms** (multiples of the base point, or points [pcc:unverified]
  `aG + bQ`). Any relation among them solves the problem directly, but
  finding one is a birthday search, so it costs at least rho.
- **Points with unknown logarithms and a constrained x-coordinate** (a small
  interval). This is the algebraic track. Its whole cost is the cost of
  decomposing a target into such points, and that is the one open problem.
- **A different group with an easier problem** (covers, pairings, isogenies,
  lifting). The record closes each of these for standard curves.

The record's hardness corpus agrees: the naive small-x base is closed by a [pcc:unverified]
lower bound that is conditional on a conjecture checked to about 25 bits, and
the tower constructions are conditional on solving one system faster than
rho, which their authors state is open.

## 4. Techniques generated in this session, and what the record says

Each of these was devised here and then checked. None is proposed as a lead.

| Technique | Verdict | Why |
|:--|:--|:--|
| Build the factor base from points `aG + bQ` with small `a`, `b`; any relation gives `k` by division | reduces to rho | a relation is a collision among about `r` such points |
| Find a curve with simpler equations in the isogeny class of a standard curve | impossible | a curve with extra automorphisms (`j = 0` or `1728`) has complex multiplication; a standard curve's class does not contain one. This is my argument, not checked against a source |
| Use the small trace of P-256 (about `2^32`) for a lifting attack | closed | lifting needs trace exactly 1; the record says every lifting variant is blocked |
| Work in the quadratic extension to gain a Frobenius structure | no help | the extra points form a separate component that does not contain the target |
| Find the discrete log as the zero of an elliptic divisibility sequence | registered | proposals `IDEA-20260906-c13065` and `IDEA-20260823-850562` |
| Re-derive the lattice reach with an automated selector | closed | the reach was measured and derived, and every variant gives the same threshold |
| A learned choice of which variable to guess | tried once, negative | a learned policy needed 16,097 conflicts against 3,092 for the default on a binary system (`LEAD-EXO-ml-learned-models`) |
| A cheaper polynomial-system solver that uses part of the matrix at each degree | noted, not run | literature note `KN-LIT-deca10` and proposal `IDEA-20261029-e4edce`; no run on elliptic-curve systems found |
| Tensor contraction or model counting as the decomposition oracle | not attempted | the tensor code has been used only for the 2026 algorithm's encoding; no measurement as a solver was found |
| Automated reach of the small-root method for `S_4` and `S_5` | closed | as above |

## 5. What has not been attempted

Ordered by how ready each one is.

| Item | Status in the record | What a run would settle |
|:--|:--|:--|
| 1. SAT and SMT on prime-field decomposition systems | never measured; the one recorded attempt returned "unknown" from z3 after 60 seconds | whether a general-purpose solver is competitive where the laboratory's own solvers are not |
| 2. The laboratory's prime-field systems in `msolve` | required by the repository's rules; `msolve` was installed here on 2026-12-14 | whether the laboratory's solver degrees agree with an external solver |
| 3. The next tower cell (`m = 3`, `N = 21`), which was blocked on a 32 GB host | specified, not run | the tower's solving degree one size further; the host had about 40 GB free today |
| 4. Six Amadori-style leads with frozen protocols | frozen on 2026-12-14, nothing run | six desk predictions at toy sizes |
| 5. A SAT solver with a dedicated theory for the digit presentation, and a replay of its unsatisfiability proofs | open, next step written | a proof-carrying measurement of the solving degree |
| 6. A "claw" rewrite meant to halve the cost per relation at `m = 4` and `5` | analysed as hypothesis `H-DS-001`; no result record | a constant factor on the algebraic track |
| 7. Tensor contraction as the decomposition oracle, measured against the laboratory's solver | no attempt | whether exact counting beats Gröbner bases on small systems |
| 8. A learned guessing policy, with the proposed learnability control | one negative attempt; the control was proposed and not run | whether the negative result was the method or the training setup |
| 9. Homotopy or numerical algebraic geometry over the prime field | no attempt | whether deformation methods solve these systems at toy sizes |
| 10. A scaling run of the best arm beyond 48 bits | the laboratory's own second claim tier requires six sizes over 24 bits | whether the fitted exponents hold at larger sizes |

Items 1, 2 and 3 can start now with tools on this machine.

## 6. What I think is missing

- **Execution of what is written down.** The lead atlas holds 142 leads and [pcc:unverified]
  none is marked superseded; most closures rest on measurements at toy size.
- **Independent checks.** No claim carries a signed verdict, and the newest
  lanes list independent replay as an open thread.
- **Sizes.** Whole solves stop at 48 bits and the leaderboard rows at 24 bits,
  so every exponent in the record is a fit over small sizes.
- **External engines.** The rules require comparison with the fastest
  external solvers; until today that comparison could not be run here.

## 7. Gaps in this assessment

- **Knowledge base.** Revision `d47bbc4827ae4884b5df841f6110b2f2`, refreshed
  2026-11-20; the sibling repository is encrypted on this machine, so anything
  added there in the last three weeks is missing.
- **Literature.** Most 2025-2026 papers were read as abstracts. Two 2026
  identifiers that looked relevant turned out to be quantum-circuit papers.
- **Task list.** `docs/ACTIVE.md` in the checkout read by one reviewer was last
  committed on 2026-12-05 and may be behind newer worktrees.
- **Not read.** The hardness corpus node by node, and every `H-PFDR-*` record.
- **Section 4.** The isogeny-class argument is my own reasoning.

## 8. Sources checked

**Repository** (`crypto` at `f81b6ef60f` and the full local checkout)

- `RESEARCH_PRIME_FAST_ECDLP.md`, `RESEARCH_PRIME_FIELD_BREAKTHROUGH_PROGRAM.md`,
  `RESEARCH_IC_LEADS_AND_CONNECTIONS_20261010.md`,
  `Research_Goals_20261122_Prime_Field_Ic_Tranche3.md`
- `research/notes/index-calculus/PRIME_FIELD_IC_CLOSURE_20261112.md`,
  `research/notes/index-calculus/RESEARCH_PKM_TOWER_ORACLE.md`
- `research/notes/ecdlp-general/RESEARCH_ECDLP_STATE_OF_THE_ART.md`,
  `RESEARCH_PRIME_FIELD_BARRIER_MAP_20261104.md`,
  `RESEARCH_PRIME_FIELD_LEADS_20261031.md`
- `research/fp_ic_p25_20261129/` (report, ledger, engine results)
- `research/prime_ic_program_20261029/`, `research/prime_leads_chase_20261113/`,
  `research/prime_field_ic_lab_20261205/`, `research/prime_field_leads_20261207/`
- `research/exotic_fp_smoothness_*`, `research/anassociative_killing_geometry_20261212`,
  `research/prime_field_amadori_leads_20261214`, `research/prime31_aps_fixedcost_20261214`
- `docs/ic/LEADERBOARD.md`, `docs/ic/SUCCESS_CRITERIA.md`,
  `docs/ecdlp-hardness-corpus/`, `docs/hashed-ecdl.md`, `docs/ACTIVE.md`,
  session logs from 2026-12-05 to 2026-12-14
- `ml-cryptanalysis` and `cryptanalysis-rl` checkouts under `/home/adamburan/work`

**Knowledge base**, repository `crypto-autoresearcher`. Source IDs are
abbreviated to eight hex digits.

- `LEAD-ICP-pkm-tower-algebraic-oracle` (`0ac2e527`),
  `LEAD-ICP-generic-table-decomposition` (`f79857b3`),
  `LEAD-ICE-generic-oracle-arity-cost-floor` (`fb25034d`),
  `LEAD-ICE-charged-toy-ic-exponent-vs-rho` (`e177e090`),
  `LEAD-EXO-hashed-factor-base-tensor-ecdl` (`07e5d98a`),
  `LEAD-EXO-ml-learned-models` (`2cffedd7`),
  `LEAD-ICP-split-graph-secant-presentation` (`abae5c25`),
  `LEAD-ICE-gag-contraction-planner` (`957bdffd`),
  `LEAD-ICP-coppersmith-smallroot-semaev`
- `H-DS-001` (`fee4b796`), `H-HZM-001` (`98b481ca`),
  `IDEA-20260906-c13065`, `IDEA-20260823-850562`,
  `IDEA-20261029-e4edce`, literature notes `KN-LIT-deca10`, `KN-LIT-034`

**External**, with reading depth

- Corrigan-Gibbons, Henzinger, Wu, ePrint 2026/384 (abstract)
- Di Muzio and Semaev, ePrint 2026/3007 (abstract)
- Jaques, Ran, Samardjiska, Seitner, ePrint 2026/408 (abstract)
- Mahalanobis, arXiv 2607.09814 (abstract)
- Ryan, ePrint 2024/1577 (abstract)
- Giménez et al., arXiv 2512.14888 (abstract)
- Dudek, Phan, Vardi, AAAI 2020 (model counting)
- Galbraith and Gaudry, 2016 survey (full text)
