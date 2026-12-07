# Lead #3: R6.8 transport oracle, re-priced census and corrected simulation lemma

Date: 2026-12-02. Lead: `docs/ic-thesaurus/structure-generic.md` (workspace),
"Isogeny transport of relations or preprocessing", open-leads row 3.
Scope: toy public curves only (the four R6.8 census curves, p ≈ 2^18 to 2^20).
The run was local and took under 3 minutes in total.
Every number below is **[pcc:unverified]**.

## Verdict: NARROWED

- **(a) The sub-1 m = 2 cells were mispriced. The Aut fold is not what
  caused it.** The union/plain values of 0.305–0.436 come from two things. The
  union base is 2 to 3 times larger, and the §15.2 m = 2 model has cost ∝
  1/|F|. Also, the pulled-back half lies in the image subgroup ℓE(F_p).
  Neither needs an oracle. A no-oracle base built the same way (the plain base,
  plus a block of the same size with the same image condition) costs the same
  as the union. The union/analogue ratio is **0.992–1.023 at m = 2 and
  0.987–1.009 at m = 3, in all 8 cells**. That is inside the A/A band of
  0.971–1.024. Against the Aut-folded (ζ-closed) plain base, the ratio reaches
  ≥ 1 in all 6 j = 0 cells, but only when that base has the union's size
  (1.88–2.45). At the original plain size it reaches ≥ 1 in only 3 of 6 cells
  (0.908–1.217). The Aut-fold explanation cannot apply to the two 6r cells
  (0.305, 0.327): that curve has j = 453488 and Aut(E) = {±1}, so the
  original plain arm was already fully folded.
- **(b) Corrected lemma.** The exact simulation is stated and proved below
  for fixed arity, with the identity retained, every lift enumerated and Ψ
  non-adaptive. It agrees with brute force on 300/300 targets in all 20
  (curve, base, ℓ, m) rows. Using only one arbitrary lift loses decompositions
  in every row where k = |ker ψ̂(F_p)| > 1. The constant bound, now |Ψ|+1, is
  proved for pure relations. **It still fails for mixed relations.** The
  simulator needs Σ_{a=1}^{m−1} C(|F₀|+a−1, a)·k single-curve oracle calls per
  target. That is ≈ |F₀| at m = 2 and ≈ |F₀|²/2 at m = 3: polynomial in
  |F₀|, not constant. A constant bound would need a cost bound for a *joint*
  mixed decomposition oracle, and nobody has measured one. Mixed-only relation
  targets range from 0.003% to 70% of the union's targets in these cells. The
  low end is a saturated m = 3 cell; at m = 2 the share is 19–51%.
- The lead's only sub-1 number is gone. The remaining open item is a theory
  statement about the joint mixed oracle. That is why the verdict is NARROWED
  and not KILLED. The atlas's `closed_obstructed` should cite this corrected
  lemma, not the withdrawn proof.

## Question

1. R6.8 reported union cost / plain cost of 0.305–0.436 at m = 2. If the plain
   comparator on the j = 0 (h = 3) curves gets the automorphism fold, does the
   ratio rise to ≥ 1?
2. Can the exact-simulation lemma behind Prop. 5′ be stated correctly, charging
   lifting, filtering and path evaluation? If not, where exactly does it fail?

## Method

- `reprice_census.py` re-implements the R6.8 census
  (`examples/r6_8_transport_oracle.rs`) independently. It maps every point to
  its discrete log in the cyclic group E(F_p) ≅ Z/N (Pohlig–Hellman with BSGS)
  and enumerates the m-sumsets as exact boolean sumsets in Z/N. It re-derives
  the isogenies with Vélu's formulas from the recorded kernels. It checks that
  each codomain equals the recorded one, and it normalises the dual so that
  ψ̂∘ψ = [ℓ] exactly (tested on 100 random points). Cost model: R6.8/§15.2,
  `U·(r/D_m)·L_m`, with L_2 = 1 and L_3 = |F|.
- Arms (s = 72 or 144 signed points):
  - Replay arms: plain, neighbour, pullback, filtered_ℓE, union.
  - `plain_matchF`: plain at |F_union|.
  - `filteredG_matchF`: inside G (cofactor class 0) at |F_union|.
  - `noorc_union_analogue`: plain plus, for each neighbour, a disjoint no-oracle
    block of |ψ̂(F′)| points. The block is filtered to ℓE when ψ̂(F′) ⊂ ℓE, and
    unfiltered otherwise.
  - j = 0 only: ζ-closed bases (ζ(x, y) = (ωx, −y), order 6, columns folded by
    μ₆) at |F_plain|, at |F_union| and at U_union, with and without the G
    filter. Also `aut_union`, the ζ-closure of the union, against ζ-closed
    comparators of the same size.
- Controls:
  - Positive control (instrument): exact replay of every recorded (arm, m)
    D_m, U and |F| in all 8 census files. Result: 100% match.
  - Direct point-addition D₂ for plain and union equals the log-census value.
  - Positive control (detector sees a known effect): the Prop. 15.2
    predictions. The ζ-fold at equal |F| should cost 1/3, and inside-G should
    cost 1/i.
  - A/A null: the same no-oracle construction from a disjoint x-window
    (x ≥ 5000).
- `lemma_check.py` checks the lemma in part (b). In log coordinates ψ̂ is
  multiplication by d, and k = gcd(d, N). For 300 frozen targets it compares
  three counts: the brute-force count of labelled m-multisets of F₀ ⊔ ψ̂(F′),
  the full-fibre simulator, and the withdrawn one-arbitrary-lift simulator. It
  also counts simulator oracle calls and pure versus mixed-only relation
  targets.
- Seeds are in `seeds.json` and were frozen before any ratio was computed. The
  census is deterministic. Seed 7 is used only for check points; seed 20261202
  draws the lemma targets. Running `sh run.sh` twice gave identical SHA-256
  values for every `reprice_*.json` (determinism replay). This is an exact
  re-implementation in Python, not the native Rust example. The native example
  could not be extended without editing outside this directory. Agreement is
  shown by the bitwise-equal replay of all recorded counts.

## Results

### Controls

| control | m = 2 | m = 3 | expected |
|---|---|---|---|
| replay of all recorded (arm, m) counts, 8 files | all match | all match | exact |
| A/A, plain at matched size, shifted x-window | 0.971–1.024 | 0.982–1.006 | ≈ 1 |
| A/A, inside-G at matched size, shifted | 0.984–1.006 | 0.992–1.010 | ≈ 1 |
| inside-G / plain, matched size, j = 0 (i = 3) | 0.334–0.408 | 0.53–1.01 (saturated) | 1/3 |
| inside-G / plain, matched size, 6r (i = 6) | 0.179, 0.206 | 0.80, 1.00 (saturated) | 1/6 |
| ζ-closed / plain, same size (j = 0) | 0.326–0.358 | 0.328–0.345 | 1/3 |

At m = 3 with |F| ≥ 288, D₃ covers almost all of G (saturation), so ratios
there tend to 1 for every arm and carry little information.

### (a) Union cost over comparator cost, m = 2 (the cells in question)

| cell | vs plain (R6.8) | vs plain, matched size | **vs no-oracle analogue** | vs inside-G, matched | vs ζ-plain, plain size | **vs ζ-plain, matched size** | vs ζ-plain, matched U | ζ-union vs ζ-plain, matched | ζ-union vs ζ-inside-G, matched |
|---|---|---|---|---|---|---|---|---|---|
| j0 p18 s72 | 0.436 | 0.818 | **1.001** | 2.252 | 1.217 | **2.388** | 6.017 | 0.857 | 1.680 |
| j0 p19 s72 | 0.316 | 0.613 | **1.003** | 1.835 | 0.908 | **1.880** | 5.089 | 0.649 | 1.664 |
| j0 p20 s72 | 0.314 | 0.630 | **0.992** | 1.867 | 0.963 | **1.880** | 5.475 | 0.645 | 1.750 |
| j0 p18 s144 | 0.416 | 0.755 | **1.003** | 1.849 | 1.214 | **2.454** | 3.342 | 0.921 | 1.066 |
| j0 p19 s144 | 0.346 | 0.675 | **0.999** | 1.896 | 1.062 | **2.033** | 4.463 | 0.781 | 1.323 |
| j0 p20 s144 | 0.327 | 0.649 | **0.994** | 1.854 | 0.976 | **1.963** | 4.920 | 0.710 | 1.483 |
| 6r p20 s72 | 0.305 | 0.900 | **1.023** | 5.035 | n/a (Aut = ±1) | n/a | n/a | n/a | n/a |
| 6r p20 s144 | 0.327 | 0.922 | **1.017** | 4.473 | n/a | n/a | n/a | n/a | n/a |

Reading:

- The 0.31–0.44 values are mostly a size effect. Matching |F| alone takes them
  to 0.61–0.92.
- The remaining gap is the image condition. A no-oracle base with the same
  composition reproduces the union to within the A/A band in every cell.
- When the union is ζ-folded too, it still beats a ζ-folded *unfiltered* base
  (0.65–0.92). Against a ζ-folded inside-G base of the same size it loses
  (1.07–1.75). The best no-oracle base (ζ-closed, inside G, matched U) beats
  the union by 3.9–14.9×.

m = 3 is in `raw/summary_tables.md`. Union/analogue there is 0.987–1.009.

### (b) Lemma check (300 frozen targets per row)

| cell, ℓ, k | m | simulator = brute | one lift = brute | decompositions lost by one lift | mixed oracle calls / target | D_union in G | D_pure in G | mixed-only |
|---|---|---|---|---|---|---|---|---|
| j0 p18 s72, 3, 3 | 2 | 300 | 291 | 9 | 72.7 | 4266 | 3442 | 824 |
| j0 p18 s72, 3, 3 | 3 | 300 | 79 | 504 | 2694.6 | 61004 | 47092 | 13912 |
| j0 p18 s144, 3, 3 | 3 | 300 | 0 | 3656 | 10578.6 | 64950 | 64948 | 2 |
| j0 p20 s72, 3, 3 | 3 | 300 | 211 | 105 | 2697.3 | 154764 | 72032 | 82732 |
| 6r p20 s72, 2, 2 | 3 | 300 | 242 | 62 | 2701.3 | 70934 | 28398 | 42536 |
| 6r p20 s72, 3, 1 | 3 | 300 | 300 | 0 | 2700.0 | 66422 | 19604 | 46818 |

All 20 rows are in `raw/lemma_*.json`. In every row the simulator equals brute
force on 300/300 targets, and the one-lift simulator is exact exactly when
k = 1. Here D is the union base with one neighbour. For j = 0 it can differ
slightly from the census union, because ψ̂ in `lemma_check.py` is fixed only up
to Aut(E). The counts are still exact for that base.

## Part (b): the corrected statement

Notation:

- E, E′ are curves over F_p, and ψ̂ : E′(F_p) → E(F_p) is a homomorphism.
- K = ker ψ̂ ∩ E′(F_p), and k = |K| (1 or ℓ).
- F₀ ⊂ E(F_p) and F′ ⊂ E′(F_p) are finite *labelled* sets. O is allowed.
- B = F₀ ⊔ ψ̂(F′) is the labelled disjoint union. Its labels are kept, so
  merging under ψ̂ is not hidden.
- Multi_j(X) is the set of j-multisets of labels.
- Fixed arity m. The relation is R = Σ (m summands), and O counts as a summand.

**Lemma A (exact lifting).** For every R ∈ E(F_p), the following map is a
bijection:

(a, M₀, M′) ↦ M₀ ⊔ M′,

from

{ 0 ≤ a ≤ m, M₀ ∈ Multi_a(F₀), M′ ∈ Multi_{m−a}(F′), ΣM′ ∈ ψ̂⁻¹(R − ΣM₀) }

onto the labelled m-decompositions of R over B. For each M₀, the fibre
ψ̂⁻¹(R − ΣM₀) ∩ E′(F_p) is either empty or a coset of K, so it has 0 or k
elements.

*Proof.* Take a labelled decomposition of R over B and split it by label
origin into M₀ and M′. Since ψ̂ is a homomorphism,
Σψ̂(M′) = ψ̂(ΣM′) = R − ΣM₀. Conversely, every triple in the set gives a
labelled decomposition. The two maps are mutually inverse. The fibre of a
homomorphism is empty or a coset of its kernel. ∎

This fixes the two withdrawn steps:

- **5(b)/5(d).** Nothing is removed from B, and O stays a label. The C₅
  witness S = {O, P} keeps P = O + P.
- **Arbitrary preimage.** The simulator must range over *all* k elements of
  the fibre. Fixing one lift gives exactly the C₅ × C₂ loss. That loss is
  measured above on the real curves, with up to 3656 lost decompositions over
  300 targets.

**Lemma B (charged simulator).** Assume the path set Ψ is fixed before the
challenge. With single-curve oracles Dec_j(F₀, ·) on E and Dec_j(F′, ·) on E′,
all m-decompositions over B are produced at cost

T_sim(R) ≤ T_build + Σ_{a=0}^{m} C(|F₀|+a−1, a)·[a·T_add + T_lift + k·T_Dec_{m−a}(F′)] + T_pull·(#relations).

The terms are:

- T_build = |F′|·Λ·O(ℓ) field operations, for evaluating a path of Λ steps of
  degree ℓ (Vélu) on the transported base. This is a one-off cost per Ψ.
- T_lift is the cost of finding a fibre: roots of the degree-ℓ equation
  X_ψ̂(x′) = x_T, which takes O(ℓ² log p) field operations, plus k
  translates by K. It drops to one evaluation of ψ when ℓ ∤ #E(F_p), because
  then [ℓ] can be inverted on the group.
- T_pull is the cost of pulling a found relation back, at most Λ·O(ℓ).
- Filtering (keeping relations in G) costs one scalar multiplication per
  output relation. It is already included in the census D_m.

*Proof.* Enumerate (a, M₀) as in Lemma A, lift, and call the E′ oracle on each
lift. The cost is the sum of these steps. ∎

**Proposition C (pure relations, constant |Ψ|+1).** Let Ψ have s maps, and
restrict the union attacker to relations that come entirely from one base
(a ∈ {0, m} for every map). Then in the R6.8 cost model
cost_pure ≥ min_i cost_i / (s+1).

*Proof.* D_pure ≤ Σ_i D_i ≤ (s+1)·max_i D_i. The union's columns contain every
base's columns, so U_union ≥ U_i, and L_m(union) ≥ L_m(i). Write i* for the
index with the largest D_i. Then
cost_pure = U_union·L·r/D_pure ≥ U_{i*}·L_{i*}·r/((s+1)·D_{i*}) ≥ min_i cost_i/(s+1). ∎

In simulator terms, pure relations need 1 + k oracle calls per target (k ≤ ℓ),
plus T_lift.

**Where it still fails.**

1. **Mixed relations, 1 ≤ a ≤ m−1.** Lemma B charges
   Σ_{a=1}^{m−1} C(|F₀|+a−1, a)·k oracle calls. The measured counts are
   71–145 calls per target at m = 2 and 2,695–10,587 at m = 3. That grows
   polynomially in |F₀|, so no constant-|Ψ| simulation follows call by call.
   A constant bound would need a theorem bounding the joint oracle
   Dec_m(F₀ ⊔ ψ̂(F′), R), solved as one system, by a constant times
   Dec_m(F₀, R). The joint system substitutes the degree-ℓ rational x-map of ψ̂
   into the summation polynomial, which raises the degree in each transported
   variable by a factor of ℓ (a Bézout factor of ℓ^{m−a}). Whether its solving
   degree stays within a constant has not been measured. Under the lab rules
   it must be measured with MutantXL closure (SolverEngine::Closure). This
   note does not claim it either way.
2. **Adaptive paths.** Lemma B assumes Ψ is fixed before the challenge. For
   paths chosen from challenge-dependent observations, the bound applies only
   to each realised path set. Nothing here controls the attacker's choice
   among path sets.
3. **Family-wide constants.** Λ, ℓ, k and |F′|/|F₀| must be bounded across
   the family before the bound becomes an asymptotic statement.

The census in (a) shows the mixed relations are numerous. At m = 2, 19–51% of union
targets are mixed-only. Even so, the union's total yield equals the yield of a
no-oracle base with the same composition (within A/A). So at these sizes,
mixed relations give no advantage over ordinary relations of a larger
no-oracle base. They give a lot only against the undersized, unfiltered plain
comparator.

## Next action

1. Fix the comparator for every transport or union study. Use the no-oracle
   base with the same size and image condition (`noorc_union_analogue`), and
   on j = 0 curves also its ζ-closed form. Never compare against plain at
   |F_plain|. Record that in the R6.8 RESULTS and in the atlas entry
   (parent session).
2. Replace the atlas `closed_obstructed` justification with Lemma A, Lemma B
   and Prop. C, and leave the mixed-oracle clause open in
   `problems/transport-oracle-exact-simulation-gap.md`. This ticks
   unblock-items 1 and 2 and narrows items 3 and 4.
3. Run this only if someone wants the mixed clause closed. Measure the MutantXL
   closure degree of the joint mixed system S_{m+1}(x₁..x_a, X_ψ̂(y₁)..X_ψ̂(y_{m−a}), x_R)
   against S_{m+1}(x₁..x_m, x_R) at m = 3 and 4 on the same toy curves, with
   frozen seeds. It is small, but it needs `research/dreg_closure_*`.
   That was not run here.

## Sources checked

- `docs/ic-thesaurus/structure-generic.md` (workspace): lead entry, open-leads
  row 3, contradiction 1, proposal 1.
- `RESEARCH_ISOGENY_FIBERS_ECDLP.md`: §19.12 (R6.8) and §15.2 (Prop. 15.2,
  affine saturation law, with the ζ-closed and inside-G cost factors used as
  the positive-control predictions).
- `research/isogeny_fibers_20261010/round6/r6_8_transport_oracle/RESULTS.md`
  and the eight `census_*.json` files (replayed),
  `examples/r6_8_transport_oracle.rs` (re-implemented), and
  `problems/transport-oracle-exact-simulation-gap.md`.
- I searched the repository for an earlier re-pricing or matched-comparator
  study of the R6.8 cells. I grepped `research/`, `docs/`, `problems/` and
  `leads.log` for `r6_8_transport_oracle`,
  `transport-oracle-exact-simulation`, `transport`, `Aut fold` and `μ6`. The
  only hits were the R6.8 files above. `leads.log` has no transport entry.
- The research-kb MCP (`search_knowledge`) was not available in this
  subagent session, so no KB receipt was taken. The negative "no earlier
  re-pricing" claim covers only the repository grep above.
- Prior work: Faugère–Huot–Joux–Renault–Vitse, EUROCRYPT 2014, §3.2 (cited in
  §15.2 and §19.14) covers the image and kernel accounting that explains the
  sub-1 cells. This note adds nothing to that law.

## Files

- `reprice_census.py`: census re-implementation and re-priced arms.
- `lemma_check.py`: Lemma A and B finite check.
- `summarize.py`: builds the tables.
- `run.sh`: runs everything from this directory, in about 80 s.
- `seeds.json`: the frozen seed manifest.
- `raw/reprice_*.json`, `raw/lemma_*.json`, `raw/summary.json`,
  `raw/summary_tables.md`, `raw/SHA256SUMS`: raw outputs.

Environment: Python 3.13.18, numpy 2.5.3. Script SHA-256 values are in
`raw/SHA256SUMS` for the outputs only. Hash the scripts with `sha256sum *.py run.sh`.
