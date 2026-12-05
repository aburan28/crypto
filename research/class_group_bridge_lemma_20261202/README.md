# Class-group / CM bridge: simulation lemma (H-CLGP-63f471)

Lead #9 of `workspace:docs/ic-thesaurus/structure-generic.md` ("Open leads",
row 9): `LEAD-STR-class-group-ecdlp-bridge`. Date 2026-12-02. Every number
and statement here is **[pcc:unverified]**: one session's desk proof, a
small toy check, and one independent verifier review
(`review_20261203/REVIEW.md`, 2026-12-03; a model review, not a lab checker).
The review's fixes F1–F12 are applied to `THEORY.md` and to this README.

## Question

Can a curve-aware Cl(O) action oracle on the isogeny class of E be simulated
inside the isogeny-augmented generic group model of
`crypto:RESEARCH_ISOGENY_FIBERS_ECDLP.md` Thm 15.1, with explicit query
overhead? The same question covers CM class-point oracles and Hecke
correspondence oracles. If simulation fails, what exactly leaks?

## Method

* Desk proof, written in `THEORY.md`. It defines the oracles precisely
  (label oracles, point transports, Hecke on points, pointed vectorization,
  self-pairings), lists the hypotheses, gives proofs, and ends with a
  self-critique.
* A toy numerical check of the one arithmetic fact the proof rests on
  (Lemma B): a class-group transport around a crater cycle acts on G as the
  known scalar e(α) = α mod (r, π−1). The script is `check_transport.py`
  (pure Python), with seeds frozen in `SEEDS.json` before the run. The input
  hashes are in `INPUT_HASHES.txt` and the raw output in
  `raw_transport.jsonl` (sha256 `0be62242…88f1`).
* A Lean feasibility check in the style of lean-instance-gate, done at the
  desk (THEORY.md §9).
* Independent verifier review (`review_20261203/`), with an exact native
  Rust toy check of Lemma C (`review_20261203/check/`, output
  `check_output.jsonl`, sha256 `5140d801…b684`, rerun byte-identical).

## Results

**Theory.** The statements below are in THEORY.md.

| item | statement | overhead / bound |
|:--|:--|:--|
| Lemma S | The label oracles (Cl(O) action, vectorization, CM roots of H_O, Hecke neighbours, End/λ tables) are free. The point oracles (φ_𝔞 transport, its inverse, Hecke on points, sampling) are linear maps in Shoup's simulation. | Pr[success] ≤ (C(M+2,2) + 1)/r = ((M+2)(M+1)/2 + 1)/r. M counts point-level handles, including every negation and per-handle unit twist. Label queries are unlimited and uncharged. |
| Cor. S1 | Thm 15.1 model, isogenies of any degree. | 1 isogeny query per transport, ℓ+1 per Hecke-on-points call, 0 per label query. |
| Cor. S2 | Restricted-degree call counts; not needed for the lower bound. | Reduced-ideal model (unconditional, r > √(\|D\|/3)): O(log\|D\|) isogenies of degree O(√\|D\|), about 2^128 at 256 bits, so **not** small degree, plus ≤ 2⌈log₂ r⌉ group operations. Under GRH: O(log\|D\|) isogenies of degree ≤ (log\|D\|)^{2+δ}; the smoothing step is unpriced (classically subexponential). |
| Lemma C | Restatement of ACELV (ePrint 2024/1172) / GPV (ePrint 2023/1726), not new. The pointed action (Γ₁(r) level, Cl_𝔯(O) = I_O(𝔯)/P_{O,1}(𝔯), 𝔯 = (r, π−1)) is free and transitive on X_1(O), with \|X_1(O)\| = h(O)(r−1)/\|O^*\| (divide by 4 at j = 1728, by 6 at j = 0, the secp256k1 crater). Pointed vectorization is **equivalent to ECDLP** up to a unit. Exact toy check: 9/9 instances. | DLP ≤ 1 PVEC call + 1 principal-generator extraction (polynomial, unpriced) + ≤ \|O^*\| ≤ 6 comparisons. PVEC ≤ 1 DLP + 1 VEC + 1 TR. |
| Lemma D | P ↦ E/⟨P⟩ on G depends only on [P = O]. Homomorphisms G → Cl(O) are trivial when r ∤ h(O). Coordinate-dependent maps are not covered. | — |
| Lemma E | A self-pairing in a generic target group is still simulable, with degree-2 polynomials. By the CRYPTO 2023 criterion (ePrint 2023/549, abstract), an isogeny-compatible self-pairing of order m needs m ∣ Δ_O; since r ∤ Δ_O when e ≥ 2 (Fact 1: t²−4q ≡ (q−1)² mod r), none of order r exists on G. A concrete non-compatible one leaks only by MOV, priced by e. Genus characters (CRYPTO 2020) are free label oracles. | — |

Exact obstruction: the secret lives only in the kernel
K = ker(Cl_𝔯(O) → Cl(O)) ≅ F_r^*/e(O^*) = Aut(G)/Aut(E). What is proved
about leakage is three statements, not an "iff":
1. An oracle with no point input, or one that takes points but acts as fixed
   known homomorphisms (H5), leaks nothing (Lemma S).
2. Pointed vectorization at Γ₁(r) level is equivalent to the DLP up to a
   unit (Lemma C).
3. Point-dependent maps outside H5 can leak partial information (Lemma D(c))
   and are not classified. Lemma D(a) is a point-taking map that leaks
   nothing.

Γ₀-level data (the curve together with its unique order-r subgroup) leaks
nothing.

**Toy check of Lemma B.** Each replicate walks the 3-isogeny crater cycle
along 𝔩 = (3, π−1), closes it with an F_p-isomorphism, and reads λ by BSGS
on G. Columns: P is the predicted set {±e(α)}, with 𝔩^k = (α). W is the
wrong-model control {±e(ᾱ)} (the conjugate ideal). "null" is the chance
that a uniform scalar lands in P. "A/A basis" repeats the cycle from c·g.
"A/A mid" repeats it starting at E_{k/2}.

| rep | p | r | k | Vélu hom. ok | λ | P | W | λ∈P | λ∈W | null | A/A basis | A/A mid |
|:--|--:|--:|--:|:--|--:|:--|:--|:--|:--|--:|:--|:--|
| R0 | 9239 | 223 | 14 | yes | 27 | 27, 196 | 85, 138 | yes | no | 0.0090 | ok | ok |
| R1 | 11447 | 241 | 14 | yes | 135 | 106, 135 | 94, 147 | yes | no | 0.0083 | ok | ok |
| R2 | 19571 | 659 | 14 | yes | 203 | 203, 456 | 10, 649 | yes | no | 0.0030 | ok | ok |
| R3 | 25643 | 293 | 12 | yes | 107 | 107, 186 | 17, 276 | yes | no | 0.0068 | ok | ok |
| R4 | 21347 | 449 | 14 | yes | 3 | 3, 446 | 76, 373 | yes | no | 0.0045 | ok | ok |
| R5 | 5387 | 443 | 11 | yes | 62 | 62, 381 | 8, 435 | yes | no | 0.0045 | ok | ok |
| R6 | 10211 | 307 | 13 | yes | 5 | 5, 302 | 47, 260 | yes | no | 0.0065 | ok | ok |
| R7 | 16787 | 2833 | 14 | yes | 116 | 116, 2717 | 1253, 1580 | yes | no | 0.0007 | ok | ok |

* 8/8 replicates land in P and 0/8 in W. The joint null probability is
  1.4·10⁻¹⁹.
* Positive control for the isogeny code: every Vélu map passed the on-curve
  and homomorphism checks on random pairs.
* Discriminating control: the W column. The conjugate-ideal prediction is
  never hit.
* Replay: R3 rerun reproduced its line bit-for-bit (`replay_R3.jsonl`).
* Skipped curves (cycle longer than the pre-fixed cap of 14) are logged per
  replicate in the raw file.
* Wall time: 6 s locally.

## Verdict: NARROWED (closed_obstructed in the generic model only; reviewed 2026-12-03)

The independent review (`review_20261203/REVIEW.md`) found no fatal error:
Lemmas S, C, D and E hold with local fixes, now applied. The earlier label
"KILLED" was wrong because the lead's definition includes mechanisms a
generic-model lemma cannot reach (listed below).

The lead asked for a reduction between Cl(O)-vectorization (or CM
self-pairings) and ECDLP in the same class. The answer has three parts.

* Unpointed vectorization and every class-group, CM-point or Hecke oracle
  carries no information about x. Each one simulates with overhead 1
  (S1) or polylog (S2).
* Pointed vectorization is the ECDLP itself (Lemma C).
* Isogeny-compatible self-pairings of order r do not exist on G when
  e ≥ 2; any other bilinear map is MOV (Lemma E).

No bridge exists at this layer. Still open, with candidate lead homes (found
by grep; atlas statuses not checked):
* Representation-level uses of CM (coordinates, factor bases, summation
  polynomials; §15.4 rows 4–6) and point-dependent oracles outside H5:
  `LEAD-STR-special-j-ic-semaev`, `LEAD-STR-small-cm-disc-nonunit-endo`,
  `LEAD-STR-class-representative-ic-selection`.
* Characteristic-0 and Q_p lifts, including Heegner points used as more than
  their F_q-reductions: `LEAD-TRF-cm-canonical-lift-heights`,
  `LEAD-ICP-char0-lifting-xedni-smoothness`, `LEAD-TRF-anomalous-padic-lift`.
* GHS-weak members over composite extension fields:
  `LEAD-TRF-ghs-binary-composite`, `LEAD-STR-isogeny-walk-weak-neighbour`.

## Next action

1. ~~Independent review of THEORY.md~~: done 2026-12-03
   (`review_20261203/REVIEW.md`); fixes F1–F12 applied.
2. ~~Mint pcc claims~~: Lemma S `PCC-20261203-ad4c13`, Lemma C
   `PCC-20261203-1a7838` (both `theorem`, standing **unverified**: no Lean
   proof; attestations only, unsigned). They pin THEORY.md, so any later edit
   to THEORY.md needs new claims.
3. Atlas: mark `LEAD-STR-class-group-ecdlp-bridge` NARROWED
   (closed_obstructed for the generic scope only) and link the open items
   above by id. Any future CM/class-group idea must name its
   representation-dependent step, or it is closed by Lemma S.
4. Optional: compile an unordered-pair version of `tagged_revealed_card_le`
   (THEORY.md §9) on top of `ecdlp_foundations_20261109/lean/Generic.lean`;
   the ordered-pair version certifies only (M+2)(M+1)/r + 1/r. It needs a
   lake toolchain; none is present here.

## Sources checked

* `workspace:docs/ic-thesaurus/structure-generic.md`: the "CM / class-group
  bridges" entry and row 9 of "Open leads".
* `crypto:RESEARCH_ISOGENY_FIBERS_ECDLP.md` §15.1–15.4 (Thm 15.1, the
  complete map).
* `crypto:research/lead_sweep_20261110/LEAD-STR-class-group-ecdlp-bridge/RESULT.md`,
  a toy relabelling run. Its own limits section says it does not prove the
  lemma.
* `crypto:research/lead_sweep_20261110/leads.json` and
  `research/prime_ic_lead_heatmap_20261114/{leads.json,ATLAS_DELTA.md,checks/redteam.md}`.
  These record the lemma as "not written". The redteam record calls the lead
  "refuted (End(G)=Z/N GGM-simulable)" without a proof.
* `crypto:research/ecdlp_subexp_ideas_20261110/README.md` around line 150:
  "a principal ideal acts as the integer a + b". That is Fact 2 here.
* `crypto:research/non_semaev_decomposition_20261113/README.md` §4 (Lemma T,
  consistent with this note).
* `crypto:research/ecdlp_foundations_20261109/lean/Generic.lean`
  (`revealed_card_le`, reused for the Lean plan).
* grep over `research/` and `docs/` for `CLGP-63f471` and
  `class-group-ecdlp-bridge`. No prior written lemma was found. That is the
  basis for "not done before here"; it is not a claim of literature novelty.
  Ray class groups and Shimura reciprocity on X_1 CM points are textbook, and
  Lemma C is a restatement in this setting.
* research-kb: **unavailable**. No MCP tool was loaded in this session, and
  `scripts/research-kb status` reports "no executable found". The KB review
  is a gap; the atlas and repository paths above were used instead. The
  2026-12-03 review also had no research-kb.
* Read in the 2026-12-03 review: Arpin, Castryck, Komada Eriksen, Lorenzon,
  Vercauteren, arXiv 2407.14450 = ePrint 2024/1172 (Thm 3.1, Thm 3.2,
  Prop. 1); Galbraith–Perrin–Voloch, ePrint 2023/1726 (via ACELV);
  Castryck–Houben–Merz–Mula–van Buuren–Vercauteren, ePrint 2023/549
  (abstract only; PDF blocked); Castryck–Sotáková–Vercauteren, ePrint
  2020/151.
* External references cited from memory and not re-read: Shoup
  (EUROCRYPT 1997); Jao–Miller–Venkatesan (J. Number Theory 2009); Cox,
  *Primes of the form x²+ny²*; Silverman AEC III.4.11; Boneh–Boyen (2004).

## Files

`THEORY.md` (lemma, proofs, self-critique), `check_transport.py`,
`SEEDS.json`, `INPUT_HASHES.txt`, `raw_transport.jsonl`, `replay_R3.jsonl`,
`run.stderr` (timing only), `review_20261203/` (REVIEW.md, the Rust check
of Lemma C and its output).
