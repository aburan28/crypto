# ECDLP on binary Koblitz curves (K-163, ECC2K-130): what has been examined, and the leads that remain

**Date:** 2026-12-14. **Scope:** a review of the isogeny-labs record and of the
public literature for the discrete logarithm on binary Koblitz curves of prime
extension degree, followed by candidate leads. Public challenge curves and
publications only. This document reports no measurement and makes no security
claim about any deployed curve. Every number below is quoted from the record
or the paper cited beside it; nothing here was recomputed or independently
verified. [pcc:unverified]

## 1. Bottom line

1. No published or internal method beats Pollard rho on these two curves. [pcc:unverified]
   Generic rho costs about `2^60.9` iterations on ECC2K-130 (Bailey et al.,
   ePrint 2009/541) and about `2^77` group operations on a 163-bit Koblitz curve
   (Wiener and Zuccherato, abstract). The best internal index-calculus recipe
   costs 4 to 11 times the matched rho on the Koblitz curves the leaderboard
   prices, at 41 to 61 bits (`docs/ic/LEADERBOARD.md`). Neither ECC2K-130 nor
   K-163 has ever been priced end to end.
2. Every route that uses the structure of these curves has been examined and
   does not give a cheaper problem (section 3).
3. What remains is small: one index-calculus measurement the lab has named as
   its own most favourable test, three items that would change constants rather
   than exponents, and the generic computation itself. The leads are in
   section 5.
4. ECC2K-130 is the one target with a realistic path to an actual solution, by
   generic rho. By the repository's own throughput figure it is about ten
   GPU-years on one card (section 5, lead L1).

## 2. The two curves

Values are from the repository's curve files (`docs/curves/traits.json`,
`research/transfer_audit_20261011/certificates/`). The curve catalogue was
unreachable during this review (every query returned "database unavailable"),
so these were not confirmed against it.

| Fact | K-163 (`sect163k1`) | ECC2K-130 |
|:--|:--|:--|
| Curve | `y^2 + xy = x^3 + x^2 + 1` over `GF(2^163)` | `y^2 + xy = x^3 + 1` over `GF(2^131)` |
| Group order | `11692013098647223345629483507196896696658237148126` (proved) | `2722258935367507707729280517973639940516` (proved) |
| Cofactor | 2 | 4 |
| Endomorphism ring | maximal, discriminant `-7`, class number 1 (proved) | same (proved) |
| Embedding degree | about `1.8e43` (probable) | about `2.2e35` (probable) |
| Proper subfield | none, 163 is prime | none, 131 is prime |

Two records disagree and should be settled before these are cited further:

- The K-163 subgroup is listed as 163 bits in `traits.json` and as about 162
  bits elsewhere; the primality of that subgroup order is `probable` in the
  traits file.
- `research/k163_easier_group_map_20261129/README.md` calls the isogeny class
  "killed", while its audit certificate
  (`certificates/k-163/isogeny_class_invariants.json`) says `not_evaluable`.

The K-163 parameters appear to match the Certicom ECC2K-163 challenge curve.
I did not confirm that identity against the Certicom document.

## 3. What has been examined

### 3.1 Index calculus on binary curves

| Mechanism | Status | Evidence |
|:--|:--|:--|
| Pair tables, meet-in-the-middle, compact-orbit four-sum | closed: generic algorithms, bounded by `S*T^2 >= r/(2n)` | `RESEARCH_IC_LEADS_ASSESSMENT_20261018.md` section 0 |
| Frobenius-invariant factor bases | closed by proof: saves a factor `n` and no more; no usable invariant subspace at degree 131 or 163 | `RESEARCH_KOBLITZ_INDEX_CALCULUS.md` |
| Couveignes-Lercier bases | closed by proof: needs a composite extension degree | same, "Open problems" |
| Free relations | closed by measurement: rank 49 of 599 at `n = 61`, 6 of 599 at `n = 83` | `RESEARCH_FREE_RELATIONS_CENSUS_20261012.md` |
| SAT and WDSat decomposition | negative: stops at 39 unknowns where F4 finishes | `research/notes/ecc2k130/RESEARCH_ECC2K130_WDSAT.md` |
| Plain XL solving-degree ladder | instrument artefact | `research/notes/ecc2k130/RESEARCH_ECC2K130_DESCENT_DEGREE.md` section 6 |
| Precomputed rho as the comparison | closed by measurement: precomputed rho wins every matched arm, 3.74 to 395 times | `research/20261016-n83-precomputed-rho-control/README.md` |
| Quasi-subfield-polynomial bases | does not apply: composite fields only | Huang et al., JMC 2020 |
| On the exact ECC2K-130 curve | zero useful relations found; no logarithm solved | `research/notes/ecc2k130/STATUS_20261117.md` |

Published index-calculus costs also stay above rho at these sizes. Semaev's [pcc:unverified]
2015 bound, `2^(c*sqrt(n ln n))` with `c` about 1.69, beats rho only for `n`
above 310 and assumes a first fall degree of at most 4 (ePrint 2015/310).
Diem's decomposition is subexponential only after the extension degree is
factored. Galbraith and Gebregiyorgis state in their abstract that rho is
still much faster over prime extension fields of reasonable size.

The lab's hardness record (`crypto/docs/ecdlp-hardness-corpus`) adds that every [pcc:unverified]
claim of a subexponential index calculus for binary curves rests on an
assumption its own small cases contradict, and that a Frobenius speedup for
index calculus is a major open problem that may not be assumed.

### 3.2 Structural routes

| Route | Result | Evidence |
|:--|:--|:--|
| Weil descent to a subfield | not applicable: no proper subfield | `research/transfer_audit_20261011/` |
| Weil descent to `GF(2)` | kills the target subgroup | same |
| Pairing transfer (MOV, Frey-Rueck) | 243.9 bits (K-163) and 186.2 bits (ECC2K-130) harder than rho | same |
| Genus-3 cover | map verified; 5.1 bits harder than rho (formula) | same |
| Cover over `GF(2)` | would need genus at least 130 | `research/notes/ecc2k130/RESEARCH_ECC2K130_HYPERELLIPTIC.md` |
| Base change to an extension field | no extension degree helps | `research/notes/ecc2k130/RESEARCH_ECC2K130_EXTENSION.md` |
| Endomorphisms beyond Frobenius | none: class number 1 | `research/notes/ecc2k130/RESEARCH_ECC2K130_IC_LITERATURE.md` |
| Koblitz volcano descent | at 37 and 41 bits no curve beat the original with Frobenius | lead `LEAD-STR-koblitz-volcano-descendants` |
| Degree-45,641 isogeny on K-163 | preserves logarithms; establishes no cost advantage by its own README | `crypto-lean`, `K163ConductorGap.lean` |

Menezes and Teske (CORR 2004-25) reach the same conclusion from the literature
side: the GHS descent is ineffective for binary fields of prime degree between
160 and 600.

### 3.3 Proposals to avoid repeating

Each of these was proposed and closed in the record. The path is in section 3.1
or 3.2 unless given.

- Retained-precomputation online wins, closed by the precomputed-rho control.
- The first-fall-degree ladder as evidence; it re-derives a known corollary and
  the lab measured first fall degree 2 to 3 against solving degree 4 to 6
  (`docs/ic/CERTICOM131_IC_PROGRAM.md` section 4.1).
- Further four-, five- and six-sum extraction designs, closed by the generic
  bound (`RESEARCH_IC_LEADS_AND_CONNECTIONS_20261010.md` section 9).
- Factor-base shape search at `m = 2`, closed as an instrument artefact.
- A cheaper curve reached by isogeny, volcano or Kani transport for Koblitz
  curves, closed by the class number.
- Symmetry breaking in SAT, closed by measurement.
- Parallel target extraction at `n = 83`: no wall-time gain.

## 4. What the record itself leaves open

- "The one place an exponent story could still live is a chain-free
  formulation at `m >= 5` on binary curves ... No known formulation fits"
  (`RESEARCH_IC_LEADS_ASSESSMENT_20261018.md` section 2).
- "The open falsifier that would change the picture is the closure at
  `m >= 5`, `D = 4` constant (untested; `m = 4, ell = 5, 6` is the next
  registered cell)" (`docs/ic/CERTICOM131_IC_PROGRAM.md` section 4.3). The
  `(4, 6)` cell later refuted at degree 4 on 2 of 2 draws; the higher-arity
  cells have not run (`research/dreg_high_arity_20261101/README.md`).
- The Hamming-ball factor base is the undecided variant of the lab's open lead
  on nonlinear Frobenius-stable bases (proposal
  `IDEA-20260926-b6cc43`, lead `LEAD-ICB-nonlinear-frob-stable-bases`).
- Cheaper step primitives for rho, including point halving, are marked
  `open_unexamined` (lead `LEAD-RHO-cheaper-step-primitives`).
- Double large primes on the Frobenius-folded pair table: observations
  unqualified (`docs/ic/IC_TECHNIQUE_INTEGRATION_20261012.md` section 1).
- "The 262 curves on the 263-floor are never written down" for ECC2K-130
  (`research/notes/ecc2k130/RESEARCH_ISOGENY_CLASS_SEARCH.md` section 7).
- A full rho and index-calculus benchmark on ECC2K-130
  (`problems/certicom-131-full-rho-ic-benchmark.md`).
- A carrier curve for the ECC2K-130 subgroup: no construction and no proof of
  non-existence (`RESEARCH_ECC2K130_CURVE_CONSTRUCTION.md` section 8).

## 5. Candidate leads

Table order follows the ranking by importance; the working order in section 6 also weighs cost. "Kill" is the result that closes the lead.

| Lead | What it would establish | Honest prior |
|:--|:--|:--|
| L1. ECC2K-130 by generic rho | an actual solution of a public challenge | feasible at a cost of about ten GPU-years on one card, by the repository's own figure |
| L2. Closure degree at `m = 4, ell = 5` and at `m = 5` | whether binary index calculus can reach rho at 131 bits under the lab's cost model | low: the measured trend is against it |
| L3. Point halving in the rho reference | the correct reference cost for every Koblitz index-calculus comparison | likely a small constant; it makes rho cheaper, not index calculus |
| L4. Double large primes on the pair table | a constant-factor gain in the index-calculus baseline | plausible as engineering; no change to the exponent |
| L5. Hamming-ball factor base | whether a non-subspace Frobenius-stable base has more decompositions than a random base | low: the prime-field analogue measured null |
| L6. Chain-free formulation at `m >= 5` | a formulation with fewer unknowns than the chained system | low: no known formulation; the lab calls it a search |
| L7. Carrier curve for ECC2K-130 | a construction or a proof that none exists | low: rests on an unproven heuristic |

### L1. ECC2K-130 as a rho computation

- **Mechanism.** Pollard rho on Frobenius and negation orbits. Bailey et al.
  estimate `2^60.9` iterations. The repository measured about `6.9e9`
  iterations per second on its RTX PRO 6000 (`RESEARCH_ECC2K130_IC_FEASIBILITY.md`
  section 3), which gives about `3e8` seconds, or ten years, on one card.
- **Status.** The challenge is unsolved in the Certicom list of 2009, which
  calls the 131-bit exercises "soon within reach". The repository has an open
  record for the full benchmark and a related problem
  (`ecc2k130-frobenius-gpu-critical-path`) under investigation.
- **Next step.** A cold, isolated benchmark of the existing GPU rho on the
  public ECC2K-130 parameters, with distinguished-point storage and resumable
  checkpoints, and a costed campaign plan from that measurement.
- **Stop condition.** The measured throughput on an isolated GPU implies more
  than the available GPU-time budget.
- **Scope.** This is a record computation, not a new algorithm.

### L2. Closure degree at the first usable arities

- **Mechanism.** Under the lab's cost model for 131-bit binary curves
  (`CERTICOM131_IC_PROGRAM.md` section 2), `m <= 3` is closed by the linear
  algebra at any solving degree, and `m = 4` to `6` need a solving degree of
  at most 1 to 5.
- **What is measured.** The best instrument refutes at degree 4 up to
  `m = 3, ell = 6` and `m = 4, ell = 4`, and rises past 4 at `m = 3, ell = 7`.
  Random-`b` curves give the same degree as the Koblitz curve in 52 of 52
  paired draws.
- **Cheapest falsifier.** Run the registered cells `m = 4, ell = 5` and
  `m = 5, ell = 4` with the closure instrument on random binary curves, with
  the Koblitz system as the paired control, at least four draws per cell.
- **Kill.** A degree of 5 or more at `m = 4, ell = 5`, or 6 or more at
  `m = 5`, held over two sizes. That closes the model at every arity up to 6.
- **If it holds.** It reopens the cost model. It is not a solve: the model's
  constants are assumptions, and any later index-calculus gain must still be
  measured at `m = 83` before it is related to ECC2K-130 (`AGENTS.md` section 8a).

### L3. Point halving in the rho reference

- **Mechanism.** Point halving gives a cheaper step for rho on binary curves
  (arXiv 1201.2124, indexed in the lab's sources as `KN-LIT-359dcc`). A search
  of `src/cryptanalysis` finds no halving step in the rho code.
- **Why it matters.** Rho is the reference for every index-calculus ratio on
  these curves. A cheaper reference widens the index-calculus gap, so leaving
  it out overstates index calculus.
- **Cheapest falsifier.** Measure the cost per step of the Koblitz rho
  reference with and without halving at `n = 83`, in the counted unit.
- **Kill.** A gain under about 5 percent, which would not move any recorded
  ratio materially.

### L4. Double large primes on the Frobenius-folded pair table

- **Mechanism.** Relations that contain one off-base point are kept and
  combined later, which raises the relation yield per probe.
- **Status.** Observations are recorded but unqualified.
- **Cheapest falsifier.** A frozen-protocol comparison of yield and total cost
  against the current pair table at `n = 53` and at the `m = 83` gate.
- **Kill.** No lowering of total cost after the extra bookkeeping is charged.
- **Scope.** This is the generic-decomposition track. It cannot cross the
  generic bound and does not ratchet the algebraic track.

### L5. Hamming-ball factor base

- **Mechanism.** A Hamming ball in a normal basis is fixed by Frobenius and
  exists at `n = 131` without shift variables.
- **Cheapest falsifier.** Count decompositions over the Hamming ball against a
  random base of the same size with the repository's exact counting tool,
  `chained_s3_solution_count_fast`, at `n = 17` to `41`.
- **Kill.** A ratio to the expected count whose interval contains 1. That is
  what the prime-field analogue found for every structured base tested
  (`CERTICOM131_IC_PROGRAM.md` section 5).

### L6 and L7. Desk items

Both are searches for a construction. B has no candidate formulation; the
unchained descent is placed at degree `m^2 - m + 1` by Kousidis and Wiemers,
which is worse than the chained system. D has no construction in genus 130 to
300. Neither is worth compute until someone writes down a candidate.

## 6. Recommended order (by cost and value)

1. **L1**, because it is the only item that can end in a solution, and its
   first step is one benchmark.
2. **L3**, because it is cheap and corrects the reference that all other
   comparisons use.
3. **L2**, because it decides the index-calculus question at the lab's own
   stated gate.
4. **L4**, then **L5**.

## 7. Gaps in this review

- **Curve catalogue.** Unreachable for the whole review; curve facts come from
  repository files.
- **Sibling repository.** The local `crypto-autoresearcher` checkout is
  encrypted, so its lead atlas was read only through the knowledge base at
  revision `d47bbc4827ae4884b5df841f6110b2f2`, refreshed 2026-11-20. Anything
  committed there in the following three weeks is missing.
- **Literature.** ePrint and HAL full texts returned errors to the reviewer;
  the Faugere-Perret-Petit-Renault, Galbraith-Gebregiyorgis, Galbraith-Gaudry-
  Huot-Renault and Wiener-Zuccherato papers were read at abstract level only.
  GLV and GLS on binary fields were not checked against a primary source.
- **Items that could not be found.** The brief for the literature review named
  four items from memory that the reviewer could not find under those names: a
  "Hess bound" on summation-polynomial degree, a paper by Lapointe and Menezes,
  a paper by Park, Lee and Park, and a benchmark paper by Trimoska, Kostic and
  Celi. What exists for the last is the repository
  `mtrimoska/ec-index-calculus-benchmarks`, with instances only up to
  `(n, l) = (19, 6)`. These names should not be cited.
- **Not read.** `research/notes/ecc2k130/RESEARCH_KOBLITZ_INDEX_CALCULUS.md`
  (174 KB) and `problems/koblitz-modular-carrier-transfer.md` beyond their
  index rows.

## 8. Sources checked

**Repository** (`/home/adamburan/work/crypto` unless stated):

- `RESEARCH_KOBLITZ_INDEX_CALCULUS.md`, `RESEARCH_ECC2K130_IC_FEASIBILITY.md`,
  `RESEARCH_IC_LEADS_ASSESSMENT_20261018.md`,
  `RESEARCH_IC_LEADS_AND_CONNECTIONS_20261010.md`,
  `RESEARCH_FREE_RELATIONS_CENSUS_20261012.md`
- `research/notes/ecc2k130/`: `STATUS_20261117.md`,
  `RESEARCH_ECC2K130_{DECOMPOSITION,HYPERELLIPTIC,IC_LITERATURE,ROUTES,
  DESCENT_DEGREE,CROSSBRED,WDSAT,EXTENSION,CURVE_CONSTRUCTION}.md`,
  `RESEARCH_ISOGENY_{CLASS,DEGREE}_SEARCH.md`,
  `RESEARCH_KOBLITZ_SCALING_TARGET.md`, `ECC2K130_HYPERELLIPTIC_CORRECTION.json`
- `research/notes/index-calculus/RESEARCH_IC_BOUNDARY_LEDGER.md`,
  `research/notes/ecdlp-general/RESEARCH_ECDLP_STATE_OF_THE_ART.md`
- `research/transfer_audit_20261011/` (results and certificates for K-163 and
  ECC2K-130), `research/k163_easier_group_map_20261129/`,
  `research/cg_bridge_channels_20261204/REPORT.md`,
  `research/20261016-n83-precomputed-rho-control/README.md`,
  `research/dreg_high_arity_20261101/README.md`
- `docs/ic/CERTICOM131_IC_PROGRAM.md`, `docs/ic/LEADERBOARD.md`,
  `docs/ic/leaderboard.json`, `docs/ic/IC_TECHNIQUE_INTEGRATION_20261012.md`
- `docs/ecdlp-hardness-corpus/` (attack graph, weaknesses, lemmas)
- `docs/curves/{traits,registry,jacobian-transfers,covers}.json`,
  `docs/curves/ic/README.md`, `docs/curves/ic/curve-links/README.md`,
  `docs/endomorphism-rules.md`
- `problems/`: `koblitz-sixsum-pair-cell-scaling.md`,
  `certicom-131-full-rho-ic-benchmark.md`,
  `n83-balanced-ic-regularity.md`,
  `ghs-higher-magic-descent-not-executable.md`
- `crypto-lean`: `CryptoLean/Curve/K163*.lean` headers,
  `research/k163_retained_witness_20261129/README.md`

**Knowledge base**, revision `d47bbc4827ae4884b5df841f6110b2f2` (2026-11-20),
repository `crypto-autoresearcher` unless stated. Source IDs are abbreviated
to their first eight hex digits.

- Leads: `LEAD-ICB-prime-degree-algebraic-decomposition` (`577754aa`),
  `LEAD-ICB-nonlinear-frob-stable-bases` (`febee558`),
  `LEAD-ICB-generic-table-oracle` (`d9d49d4f`),
  `LEAD-ICB-quasi-subfield-polynomials` (`6bb3c648`),
  `LEAD-ICB-ecc2k130-jacobian-carrier` (`d0a8e6b5`),
  `LEAD-STR-koblitz-volcano-descendants` (`6c3d255c`),
  `LEAD-RHO-cheaper-step-primitives` (`95855512`),
  `LEAD-ICE-descent-closure-degree-at-scale` (`ce06e820`)
- Proposals: `IDEA-20260926-b6cc43` (`51fbc7d9`, the Hamming ball)
- Literature notes: `KN-LIT-359dcc` (`5631243e`, point halving)

**External**, with the reading depth the reviewer reported:

- Bailey et al., "Breaking ECC2K-130", ePrint 2009/541 (full text)
- Semaev, ePrint 2004/031 and ePrint 2015/310 (full text)
- Diem, Algorithmic Number Theory 7(6), 2013 (full text)
- Trimoska, Ionica, Dequen, AFRICACRYPT 2020 and CP 2020 (full-text excerpts)
- Huang, Kosters, Petit, Yeo, Yun, JMC 2020 (full text)
- Galbraith, Granger, Merz, Petit, SAC 2020 preproceedings (full text)
- Menezes, Teske, CORR 2004-25 (full text)
- Certicom, "The ECC Challenge", document of 2009 (full text)
- Wiener, Zuccherato, SAC 1998; Wenger, Wolfger, SAC 2014;
  Galbraith, Gebregiyorgis, INDOCRYPT 2014; Faugere et al., EUROCRYPT 2012 and
  J. Cryptology 2014; Garn, Kan, IEEE TQE 2025 (abstracts)
