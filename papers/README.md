# Papers

Every manuscript generated from this repository's results lives here, one
directory per paper.

**Triage, 2026-11-22** (action plan R4): [`TRIAGE-20261122.md`](TRIAGE-20261122.md)
proposes submit / revise / archive for every draft below, with at most three
to submit within six months. The decisions are proposed; the Principal
Cryptographer decides.

| directory | title | status |
|---|---|---|
| [pencil-sparse/](pencil-sparse/) | Can a sparse third sample expose a linear number of rows? | analytic draft · external review pending |
| [prime-field-summation-barrier/](prime-field-summation-barrier/) | Prime-Field Summation-Polynomial Index Calculus: An Entropy--Degree Audit and a Conditional-Class Barrier | imported research draft under audit in PR #5222; all new claims unverified; unrestricted-circuit lower bound explicitly open; not submitted |
| [nist-exact-pair-audit-20261030/](nist-exact-pair-audit-20261030/) | Exact Label-Allocation Audit of Frobenius Splitting Scores | anonymous verified addendum; exact tail 5869345/20037600; no newly sampled curve; public generator base-change interpretation; historical cause and weakness remain open; not submitted |
| [nist-broader-census-20261030/](nist-broader-census-20261030/) | Scope Dependence of Strict Splitting Counts: An Exact Check of 69 Recorded Seed Positions | anonymous verified addendum; all 82 branches retained; splitting alone fails throughout 100--5000 on the broader cohort; original narrow result preserved; historical selection and weakness remain open; not submitted |
| [nist-expanded-cutoff-20261030/](nist-expanded-cutoff-20261030/) | Cutoff Sensitivity of Strict Splitting Counts: An Exact Extension to 5000 on the Fixed Curve Cohort | anonymous exact-reanalysis report; full 100--5000 sweep independently verified; only 32 of 4901 integer cutoffs separate; random-curve baseline and historical/weakness conclusions remain open; not submitted |
| [nist-strict-splitting-20261029/](nist-strict-splitting-20261029/) | Strict Splitting Counts in Reconstructed Elliptic-Curve Candidate Streams: An Exact Reproduction and Its Limits | anonymous ePrint-style replication draft; previously reported empirical separator reproduced on 21 choices; historical use and weakness unproved; not submitted |
| [norm-rootfinding/](norm-rootfinding/) | Exact Norm-Based Search for Constrained Roots over Finite Fields: Predicates, Circuit Representations, and Bounded Evidence | research draft, anonymized, not submitted or cleared; exact component proofs, native coordinate profile and UNKNOWN hard search; no qualified speedup |
| [`ecdlp-six-month-portfolio/`](ecdlp-six-month-portfolio/) | A Six-Month ECDLP Research Programme: Implementations, Experiments, Structural Leads, and Evidence | research draft, anonymized, not submitted; 19-repository retrospective with pinned evidence and explicit coverage limits |
| [`structural-completeness/`](structural-completeness/) | Structural Completeness of Prime-Field Elliptic Curves Against Isogeny-Graph Cryptanalysis | research draft, anonymized, not submitted; Markdown twin in `research/notes/cm-isogeny/PAPER_STRUCTURAL_COMPLETENESS.md` |
| [`lll-degeneracy-note/`](lll-degeneracy-note/) | LLL Failures on the Boneh–Venkatesan Lattice Were Floating-Point Artifacts: A Corrected Note | corrected 2026-10-16 and 2026-10-17 (earlier curve-specificity claim and P-521 mechanism withdrawn); anonymized, not submitted |
| [`eigen-seta/`](eigen-seta/) | Eigen-Séta: an isogeny KEM whose trapdoor is a hidden-degree endomorphism | revision 2 (2026-10-17): assessment added, unqualified NIST-category conjecture withdrawn (two claim tiers); research draft, anonymized, not peer reviewed, not submitted; maintained code in sibling repo `eigenx`, historical code in `eigen_seta/` |
| [`eigen-seta-whitepaper/`](eigen-seta-whitepaper/) | Eigen-Séta: performance and security white paper | research document, anonymized, not peer reviewed; measured timings of every operation at L1–Q5 on one host, security levels in both NIST readings, attacks, risks and open questions; companion to `eigen-seta/` |
| [`rootfinding-decomposition/`](rootfinding-decomposition/) | Point Decomposition by Root Finding: Replacing Gröbner-Basis Solvers in Elliptic-Curve Index Calculus, with Measurements on Prime and Binary Curves up to NIST P-521 | research draft, anonymized, not submitted, not cleared; engineering-class stage result, no security claim; Markdown twin in `RESEARCH_SEMAEV_ROOTFIND_VS_GROEBNER.md`; Prop. 1 machine-checked in `rootfinding-decomposition/lean/` |
| [`conductor-gap-rho/`](conductor-gap-rho/) | Pollard Rho Across a Large Prime Conductor Gap: A Large-Sample Measurement and a Formal Invariance | research draft, anonymized, not submitted; null result on a measured question (24 audited ecbench sessions, 87,000 solves) plus a Lean theorem; study in `research/conductor_gap_rho_large_sample_20261018/` |
| [`ecdlp-index-calculus-program/`](ecdlp-index-calculus-program/) | Index Calculus for the Elliptic-Curve Discrete Logarithm, Measured: a fourteen-week programme record (July–October 2026) | research draft, anonymized, not submitted; synthesis of committed evidence, no new measurement; proposes a split into five papers (README) |
| [`ic-negative-results/`](ic-negative-results/) | Negative Results for Elliptic-Curve Index Calculus: Six Statements, the Proofs or Evidence Behind Them, and What They Do Not Say | research draft (2026-10-18), anonymized, not submitted; consolidation of existing negatives, no new speedup claim; S6 reported as not established; Lean modules in `lean/` written but not yet kernel-checked (proof gate pending) |
| [`isogeny-class-rho/`](isogeny-class-rho/) | The Elliptic-Curve Discrete Logarithm Does Not Know Which Curve It Is On: Pollard Rho Across Whole Isogeny Classes of Prime, Binary and Koblitz Curves | research draft, anonymized, not submitted, not cleared; null result with passing positive controls (rho against rho, 77,900 verified solves on four classes), no speedup claim; target IACR ePrint, authors owed (README) |
| [`ecdlp-ic-improvement-ledger/`](ecdlp-ic-improvement-ledger/) | Ratcheting Elliptic-Curve Index Calculus Toward Pollard Rho: A Ledger of Verified Improvements, the Distance That Remains, and the Claims That Did Not Survive (July–October 2026) | research draft, anonymized, not submitted; synthesis of committed evidence through 2026-10-23, no new measurement; every improvement against its own incumbent with its distance to matched rho; 0 of 28 IC leaderboard rows validated at writing |
| [`ecdlp-index-calculus-treatise/`](ecdlp-index-calculus-treatise/) | Index Calculus for the Elliptic-Curve Discrete Logarithm: Theory, Algorithms, and a Measured Frontier | research draft, anonymized, not submitted; 87-page synthesis through 2026-10-29 (theory: summation cover, fall degrees with certified bounds, obstructions; algorithms; frontier; open problems); the submittable core is its fall-degree chapter |
| [`ecdlp-boundaries-20261018/`](ecdlp-boundaries-20261018/) | Scoped Boundaries for Elliptic-Curve Index Calculus: Counterexamples, Conservation, and Oracle Models | source-bound research draft, anonymized, not independently reviewed, not submitted or published; six-result scope audit and two-target Lean inventory, no new trials |

Markdown drafts that are not yet typeset stay with their notes and are listed
here so they are not lost: `research/ecdlp_autolab/PAPER_DRAFT.md` (An Empirical
Resistance Map for Prime-Field ECDLP) and `research/iso1_weak_classes_20261007/REPORT.tex`
(a report, not a paper). Move one here when it becomes a manuscript.

Conventions shared by every paper here and by the sibling repositories
(`aburan28/cryptanalysis`, `aburan28/crypto`, `aburan28/crypto-autoresearcher`,
`aburan28/ml-cryptanalysis`), as set out in the "Papers" section of `AGENTS.md`:

- one directory per paper, holding the root `.tex` (or the `.md` of a draft not
  yet typeset), its sections and bibliography, a `README.md` (status banner,
  what it says, what it does not say, how to build, reproduction pointers, the
  checklist owed before submission), an `abstract.txt` and the built PDF;
- the build is `paper.mk` in this directory: a paper's `Makefile` sets `TEX`,
  `SECTIONS`, `BIB` and, for figures or other files the build reads, `ASSETS`,
  and includes it (`make`, `make check`, `make arxiv`,
  `make eprint`, `make deanonymize`, `make clean`);
- every number cites a committed artefact in this repository or a sibling
  (`crypto:`, `cryptanalysis:` or `crypto-autoresearcher:` prefix); a stage
  diagnostic is never reported as a speedup; every end-to-end row has verified
  answers; every change is classed as advance, engineering, relabelling or
  accounting;
- `make check` must pass (references and citations resolved, no LaTeX errors,
  no overfull boxes) before a PDF is recommitted, and the PDF is rebuilt
  whenever a cited number, conclusion or figure changes;
- sources are anonymized (`\author{Anonymous}`); `make deanonymize` restores
  the authors from an untracked `AUTHORS` file copied from `AUTHORS.example`.

Add a new paper as a new subdirectory and a row in the table above.

