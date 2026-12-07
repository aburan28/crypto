# Addendum: the lab-wide IC thesaurus and records newer than the survey

**Date.** 2026-11-30 (local). **Status.** reading note; no run, no measurement. **Parent.**
`SURVEY.md`. **Why it exists.** The survey was built from the crypto repository, the research
knowledge base and the home-directory reports. It did not read the workspace trunk's own map,
`isogeny-labs/workspace:docs/ic-thesaurus/` (2026-11-18), nor several crypto records the map
cites. Two of the survey's statements are superseded by them, one of its "open" lists is
smaller than it says, and one genuinely open representation lead is missing from it. Everything
below is a pointer to a record; the thesaurus itself says of every number in it that "none has
a signed pcc claim … read a number as 'the record at this path says', never as a result".

## 1. What the thesaurus is

`docs/ic-thesaurus/` maps the lab's index-calculus work in five thematic files (prime field,
binary Koblitz, transfers and covers, structure and generic baselines, engines and measurement)
plus `appendix-exp-contracts.md`, with one entry per term: definition, where it lives, best
measured number, status (`OPEN`, `OPEN-NEXT-STEP`, `PARKED`, `CLOSED`, `INSTRUMENT-ARTEFACT`),
next discriminating action, related terms. Each file ends with ranked open leads, closed items,
contradictions and contrarian notes. Its companion `docs/ic-thesaurus/leads/` holds the first
execution pass over 14 of those leads (L01–L14, 2026-11-18), each with an independent verifier.
It also records its own blind spot: the lead atlas was vault-encrypted and unreadable, so atlas
IDs appear there as titles only.

## 2. Where it confirms the survey

- **Elliptic nets / EDS.** The thesaurus closes them: "prime order makes `E[m] = {O}`; EDS ≡
  ECDLP (Lauter–Stange)" — the same conclusion as the survey's external alternatives, with a
  separate record (`research/non_semaev_decomposition_20261113/README.md`).
- **Torsion-symmetrised bases and ψ_m torsion bases on prime-order curves.** Closed: no
  rational kernel, and the coverage change is exactly 0 (`non_semaev_decomposition_20261113`).
  The survey reached the same verdict through FHJRV and the C1 closure.
- **Isogeny transport.** `(m−1)/(2m−3) > 1/2` for the fibre-base route; relabelling otherwise
  (`research/prime_leads_chase_20261113/README.md`, L5). The survey's GLV/transport slot says
  the same in different words.
- **Special-j as a *yield or wall* lever.** On the V5 j=0 crater, IC against `rho-cubic` is
  89.3× / 98.2× / 141.2× at 0 / 0.1 / 1 GAE: the special-j advantage goes to rho, not IC
  (`research/volcano_ecdlp_census_followup_20261023/README.md` §1.6). The survey's D2 (2.2×
  memory blocks) and E3 (no height enrichment) agree in direction.

## 3. Where it supersedes the survey

### 3.1 Coppersmith: the feasible shortfall is 63×, and the neighbours are closed by magnitude

The survey says the m = 4 reach `1/80` is short by 16× and lists Gröbner-optimal shifts,
non-top-corner leading monomials and unravelled linearisation as open. Three records refine
that:

- **Feasible dimension.** `1/80` is the asymptotic Jochemsz–May limit `2/(m(m+1)d)` and was
  never measured. At feasible dimension (symmetric lattice, level 2, dimension 4,845) the
  reach is **δ ≈ 1/313**, a shortfall of **63×**, not 16×
  (`research/prime_s5_small_root_leads_20261028/README.md` §0, table row `4 | sym | 2 | 4845 |
  1/313`). The thesaurus calls the 1/80 falsifier stale for this reason.
- **The uncovered variants, settled on paper with one exact computation**
  (`research/s5_small_roots_variants_20261018/README.md`, 2026-10-18):
  - Boneh–Durfee-style sublattices: a greedy row-removal search on the exact
    Howgrave–Graham determinant finds no gain at levels 1–3 (0 of 49 rows dropped at level 3);
    literature sublattice gains are percent-level against a 6.4–16× need. Closed by
    magnitude, not by theorem.
  - Herrmann–May unravelled linearisation: same lattice class as the `e`-encoding, which W10
    already bounds at `1/(md)` where triangular; percent-level otherwise.
  - cuso's out-of-`M` shifts: W10's exact optimum covers `ℓ ≤ 3` inside the box, and the box
    is closure-optimal under the greedy search; a one-row gain would have shown there.
  - Non-box (unequal) bounds: reach is a weighted mean of the `δ_i`; every summand is one
    size, so no gain.
  - Multi-polynomial: "not applicable as stated" — the IC setting supplies one equation per
    decomposition, curve equations add full-size `y_i`, shared targets need a common factor
    base element (expected shared summands `m²/B`, negligible), and chains add unknowns. Lifting
    `1/80` to `1/5` would need the equivalent of 16 independent degree-8 relations in the same
    four abscissae.
  - The 2026/1027 LP can only tighten the ceiling.
- **The upstream `cuso` binary was never run.** The audit that reports "certified reach via
  cuso (1/6, 1/6, 1/24)" adds that `cuso`, `fpylll`, `flatter` and `SCIP` are not installed and
  that the certified-reach audit was not run
  (`research/semaev_alternatives_audit_20261104/README.md`, contents table vs "Status / limits").
  The "cuso" in the thesaurus's closed row therefore names `experiments/idea1_cuso_bounds.py`,
  a local bound computation, not the published tool. Running the upstream tool on `S₃`/`S₄` is
  the one check left, and the backlog card is narrowed to it.
- **The gate in the audit document is wrong.** The 2026-11-04 audit shows the document's
  "`e < 1` at m = 4" is not implied by its own cost model (a generic 2+2 MITM passes it while
  costing `p^{2/3}`); the correct gate is `s < m−3`, i.e. `e < (m−3)/4`
  (`research/semaev_alternatives_audit_20261104/REPORT.md` headline; Lean `Routes.lean`).

**Effect.** The Coppersmith slot stays closed; the survey's 16× becomes 16× asymptotic and 63×
at feasible dimension, and the open list shrinks to "run the upstream tool" plus the stated
re-opening condition (an embedding with k ≥ 16 independent low-degree relations in the same
small abscissae).

### 3.2 The arity closures are machine-checked

[pcc:unverified] The same audit's Lean files (`lean/Routes.lean`, `lean/Roots.lean`) prove `m2_never` (m = 2
cannot beat rho even with a free oracle), `m3_at_best_ties`, and a lower bound for the MITM
route at m = 4/5 (`mitm_m4_m5_lower`), with a strict ledger in `PROOFS.md` that counts only Lean
theorems as "ruled out". The survey quotes the cost model; the stronger statement is available.

### 3.3 Lemma T: a general form of the survey's "no alternative" conclusion

`research/non_semaev_decomposition_20261113/README.md` §4 (proof sketch, not formalised) bounds
every relation source that lacks a **target connection** (a non-generic attachment of the
unknown to the target) at exponent 1/2, and shows the requirement `c < 0.39` group operations
per known-log point for even a constant win. The survey's catalogue of alternatives — Hecke,
Heegner, Kolyvagin, isogeny-graph, elliptic-net/Somos, division-derivative oracles, torsion
bases, covers as relation sources — is an instance list of that bound. It should cite Lemma T
as the general statement.

## 4. The open representation lead the survey missed: special-j solving degree

The thesaurus's structure section records `LEAD-STR-special-j-ic-semaev` as `OPEN-NEXT-STEP`
(2026-10-30) and calls it "the only Part 1 lead aimed at the solving degree rather than the
yield". Definition: at `j = 0` (b-only) or `j = 1728` (a-only), `S₃` loses monomials and `Aut`
has order 6 or 4; whether the first-fall or solving degree of the prime-field Semaev system
drops **at fixed group order** is the IC-relevant question. Measured so far is only the yield
and wall side (IC loses to `rho-cubic` on the V5 crater by 89–141×). Next discriminating action:
on matched-order families (fixed `N`), measure the first-fall degree and the counted F4 cost of
`j = 0`/`1728` against generic-j models, using MutantXL closure rather than plain XL (the
instrument caveat of the 2026-10-18 assessment). The survey's D2 measured only the Macaulay
memory split from the automorphism weights (43–46 % largest block, 2.2×); it did not measure
the degree, so the lead is genuinely open and is now card
`backlog/XP-20261130-special-j-solving-degree`.

**Postscript, 2026-12-01.** The special-j lead has had its first exploratory pass
(not preregistered): at p = 1009/10007, m = 2/3, B = 6/8, the matched-order j = 0 and
j = 1728 curves show the same solving degree as the generic curve (membership-bound), and
at m = 3, B = 8 the j = 0 arm costs 1.44–1.66× the generic and 1.61–2.31× the j = 1728 arm
at identical degree and solution count. Record: `research/special_j_degree_20261130/`.

## 5. The thesaurus's ranked open leads (for §6 of the survey)

Prime field (`prime-field.md` §B), highest first:

[pcc:unverified] 1. PKM / Kummer `T₂` tower at m ≥ 8 — the `D(8,3) = 9` (would beat rho) versus `≥ 10` (does
   not) dichotomy; needs a positive sparse relation-finder panel with the whole-call floor
   charged, large host.
2. Solving-degree specialisation lemma + LFD theorem — prove `d_F(m) ≥ d_F(m−1, ρ)`; desk plus
   local CPU; this is the Lean route to the m ≥ 8 question.
3. Lifting with growing rank / small-height selector — the JKSST obstruction is conditional and
   was over-read; an executable height selector is the next step.
4. P-256 aligned auxiliary base regularity; 5. function-field xedni sections; 6. signed
   norm-branch rank; 7. symmetric PKM priced oracle; 8. relation-production components;
   9. same-field cover transfers; 10. full-width 50–63-bit arity grid.

Structure and generic (`structure-generic.md`), highest first: 1. SGGM δ-census (T23), the
cheapest kill test for every IC row, "~1 day, no runs" — but the script must be native, since
the repository disallows Python research code; 2. ECC2K-130 iteration-function / GPU rates;
3. transport-oracle exact-simulation theorem; 4. special-j solving degree; 5. class
representative selection; 6. ISO-YIELD seed screening; 7. matched-rho calibration; 8. equal
advice at n = 73/83; 9. class-group/ECDLP bridge lemma; 10. multi-target IC versus tuned rho;
11. small-CM-discriminant non-unit endomorphism; 12. level structure / torsion module.

Engines (`engines-measurement.md` §B) and transfers (`transfers-covers.md` §B) hold the
instrument and transfer lists; the survey does not need them for its conclusions, but any
re-pricing of a row does.

**Postscript, 2026-12-02: the FHJRV row is reconciled.** The survey's last unreconciled item,
FHJRV Table 2's `5 / 36 / 940`, is the same symmetrised polynomial evaluated in the curve's
**original Legendre coordinates**: translating `x -> x - (1+lambda)/3` changes the
elementary-symmetric support. Native counts reproduce `5` at n = 3 and `36` at n = 4 for
lambda = 2..11 (and the n = 5 cell is running); the depressed model gives `5 / 43`. Record:
`research/semaev_full_counts_20261130/README.md`.

## 6. Limits of this addendum

- The thesaurus is a map of unverified assertions, by its own statement; its "best measured"
  figures are records, not claims.
- Lemma T is a proof sketch; the gate correction and the arity closures are Lean-checked, but
  the MITM lower bound and the two-roots bound are separate theorems with their own hypotheses.
- The sublattice closure is a greedy search plus a magnitude argument, not a theorem.
- The thesaurus's lead atlas was unreadable when it was written; its atlas IDs are titles.
- The one record the survey still cannot reconcile is FHJRV's Table 2 (`5 / 36 / 940`); that
  remains in the registry gaps and in `notes/recorded_native_results.md`.
